#pragma once

#include "nfnext/generic_matcher.hpp"
#include "nfnext/generic_state.hpp"
#include "nfnext/nfir.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <vector>

namespace nfnext {

// O(1)-per-event incremental candidate and simple-bond match index driven by
// GenericGraphState dirty-slot tracking. Preserves exact match sets and counts
// while avoiding O(N) full-state rescans on every SSA event.
class IncrementalRuleIndex {
public:
    static constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();
    static constexpr TypeId kNoType = std::numeric_limits<TypeId>::max();

    struct NodeSpec {
        std::uint16_t total_sites{0};
        std::vector<std::uint16_t> mentioned;
        std::vector<std::vector<std::size_t>> constraints_by_site;
        std::vector<std::vector<std::uint16_t>> same_name_sites;
    };

    // Flat intrusive slot-keyed pool supporting multiple entries per slot
    // (duplicate-site molecules) with O(1) swap-remove and zero per-slot allocs.
    struct IntrusiveSlotPool {
        std::vector<ParticleId> particles;
        std::vector<std::uint16_t> concrete_sites;
        std::vector<std::uint16_t> flat_site_maps;
        std::uint16_t site_map_stride{0};
        std::uint16_t single_mentioned_site{0xFFFFu};

        std::vector<std::uint32_t> slot_head;
        std::vector<std::uint32_t> entry_slot;
        std::vector<std::uint32_t> entry_prev;
        std::vector<std::uint32_t> entry_next;

        std::size_t size() const noexcept { return particles.size(); }
        bool empty() const noexcept { return particles.empty(); }
        bool hasFlatSiteMaps() const noexcept { return site_map_stride != 0 && !flat_site_maps.empty(); }

        void ensureSlotCapacity(std::size_t cap) {
            if (slot_head.size() < cap) slot_head.resize(cap, kNone);
        }

        void removeEntryAt(std::uint32_t idx) {
            const std::uint32_t s_idx = entry_slot[idx];
            const std::uint32_t p_idx = entry_prev[idx];
            const std::uint32_t n_idx = entry_next[idx];
            if (p_idx != kNone) entry_next[p_idx] = n_idx;
            else slot_head[s_idx] = n_idx;
            if (n_idx != kNone) entry_prev[n_idx] = p_idx;

            const std::uint32_t last = static_cast<std::uint32_t>(particles.size() - 1);
            if (idx != last) {
                particles[idx] = particles[last];
                if (single_mentioned_site != 0xFFFFu) {
                    concrete_sites[idx] = concrete_sites[last];
                } else if (site_map_stride != 0) {
                    std::copy_n(
                        flat_site_maps.data() + static_cast<std::size_t>(last) * site_map_stride,
                        site_map_stride,
                        flat_site_maps.data() + static_cast<std::size_t>(idx) * site_map_stride);
                }
                const std::uint32_t s_last = entry_slot[last];
                const std::uint32_t p_last = entry_prev[last];
                const std::uint32_t n_last = entry_next[last];
                entry_slot[idx] = s_last;
                entry_prev[idx] = p_last;
                entry_next[idx] = n_last;
                if (p_last != kNone) entry_next[p_last] = idx;
                else slot_head[s_last] = idx;
                if (n_last != kNone) entry_prev[n_last] = idx;
            }
            particles.pop_back();
            if (single_mentioned_site != 0xFFFFu) concrete_sites.pop_back();
            else if (site_map_stride != 0) flat_site_maps.resize(particles.size() * site_map_stride);
            entry_slot.pop_back();
            entry_prev.pop_back();
            entry_next.pop_back();
        }

        void removeAllForSlot(std::uint32_t slot) {
            if (slot >= slot_head.size()) return;
            while (slot_head[slot] != kNone) {
                removeEntryAt(slot_head[slot]);
            }
        }

        void addParticleOnly(std::uint32_t slot, ParticleId p) {
            ensureSlotCapacity(static_cast<std::size_t>(slot) + 1);
            const std::uint32_t idx = static_cast<std::uint32_t>(particles.size());
            particles.push_back(p);
            const std::uint32_t oldHead = slot_head[slot];
            entry_slot.push_back(slot);
            entry_prev.push_back(kNone);
            entry_next.push_back(oldHead);
            if (oldHead != kNone) entry_prev[oldHead] = idx;
            slot_head[slot] = idx;
        }

        void addConcreteSite(std::uint32_t slot, ParticleId p, std::uint16_t concSite) {
            addParticleOnly(slot, p);
            concrete_sites.push_back(concSite);
        }

        void addSiteMap(std::uint32_t slot, ParticleId p, const std::uint16_t* smap, std::size_t len) {
            addParticleOnly(slot, p);
            flat_site_maps.insert(flat_site_maps.end(), smap, smap + len);
        }
    };

    struct SingleNodeList {
        PatternIR::Node node;
        bool dup_sites{false};
        bool has_rel_filter{false};
        bool single_site_relevant{true};
        std::vector<std::uint16_t> relevant_sites;
        NodeSpec spec;

        // Non-dup-site fast path (<=1 entry per slot, O(1) direct pos array).
        std::vector<ParticleId> fast_particles;
        std::vector<std::uint32_t> fast_pos;
        std::vector<ParticleId> fast_bound;
        std::vector<std::uint32_t> fast_bound_pos;

        // Dup-site path (0..k entries per slot).
        IntrusiveSlotPool dup_pool;
        IntrusiveSlotPool dup_bound;

        const std::vector<ParticleId>& particles() const noexcept {
            return dup_sites ? dup_pool.particles : fast_particles;
        }
        const std::vector<ParticleId>& boundParticles() const noexcept {
            return dup_sites ? dup_bound.particles : fast_bound;
        }
        std::size_t size() const noexcept { return particles().size(); }
        bool empty() const noexcept { return particles().empty(); }
        bool isDupSites() const noexcept { return dup_sites; }
        bool hasSiteMaps() const noexcept {
            return dup_sites && (dup_pool.hasFlatSiteMaps() || dup_pool.single_mentioned_site != 0xFFFFu);
        }

        void appendSiteMapAt(std::size_t idx, const MoleculeTypeIR& mt,
                             std::vector<std::uint16_t>& out) const {
            if (dup_sites && dup_pool.hasFlatSiteMaps()) {
                const std::size_t stride = dup_pool.site_map_stride;
                const std::size_t off = idx * stride;
                out.assign(
                    dup_pool.flat_site_maps.begin() + static_cast<std::ptrdiff_t>(off),
                    dup_pool.flat_site_maps.begin() + static_cast<std::ptrdiff_t>(off + stride));
            } else {
                out.resize(mt.sites.size());
                std::iota(out.begin(), out.end(), static_cast<std::uint16_t>(0));
                if (dup_sites && dup_pool.single_mentioned_site != 0xFFFFu) {
                    out[dup_pool.single_mentioned_site] = dup_pool.concrete_sites[idx];
                }
            }
        }
    };

    struct SimpleBondHit {
        ParticleId pA;
        ParticleId pB;
        std::uint16_t sA{0};
        std::uint16_t sB{0};
    };

    struct SimpleBondList {
        PatternIR::Node nodeA;
        PatternIR::Node nodeB;
        std::uint16_t aPatSite{0};
        std::uint16_t bPatSite{0};
        bool dupA{false};
        bool dupB{false};
        NodeSpec specA;
        NodeSpec specB;
        std::vector<std::uint16_t> aSites;
        std::vector<std::uint16_t> bSites;
        std::vector<std::uint8_t> aSiteMask;
        std::vector<std::uint8_t> bSiteMask;
        bool hasCompA{false};
        CompartmentId reqCompA{0};
        bool hasCompB{false};
        CompartmentId reqCompB{0};
        std::uint16_t typeASitesCount{0};
        std::uint16_t typeBSitesCount{0};

        std::vector<SimpleBondHit> hits;
        std::vector<std::uint32_t> pos_by_hb; // indexed by slotA * stride + sA

        std::size_t size() const noexcept { return hits.size(); }
        bool empty() const noexcept { return hits.empty(); }

        Embedding buildEmbeddingAt(std::size_t pick) const {
            const auto& h = hits[pick];
            std::vector<ParticleId> parts{h.pA, h.pB};
            std::vector<TypeId> types{nodeA.molecule_type, nodeB.molecule_type};
            if (dupA || dupB) {
                std::vector<std::vector<std::uint16_t>> smaps(2);
                smaps[0].resize(typeASitesCount);
                std::iota(smaps[0].begin(), smaps[0].end(), static_cast<std::uint16_t>(0));
                smaps[1].resize(typeBSitesCount);
                std::iota(smaps[1].begin(), smaps[1].end(), static_cast<std::uint16_t>(0));
                if (dupA) smaps[0][aPatSite] = h.sA;
                if (dupB) smaps[1][bPatSite] = h.sB;
                return Embedding(std::move(parts), std::move(types), std::move(smaps));
            }
            return Embedding(std::move(parts), std::move(types));
        }
    };

    explicit IncrementalRuleIndex(const ModelIR& model) : model_(&model) {
        TypeId max_id = 0;
        for (const auto& mt : model.molecule_types) max_id = std::max(max_id, mt.id);
        const std::size_t nTypes = static_cast<std::size_t>(max_id) + 1;
        types_by_id_.assign(nTypes, nullptr);
        type_has_dup_.assign(nTypes, 0);
        single_by_type_.resize(nTypes);
        bond_a_by_type_.resize(nTypes);
        bond_b_by_type_.resize(nTypes);
        for (const auto& mt : model.molecule_types) {
            types_by_id_[mt.id] = &mt;
            bool dup = false;
            for (std::size_t i = 0; i < mt.sites.size() && !dup; ++i) {
                for (std::size_t j = i + 1; j < mt.sites.size(); ++j) {
                    if (mt.sites[i].name == mt.sites[j].name) { dup = true; break; }
                }
            }
            type_has_dup_[mt.id] = dup ? 1 : 0;
        }
    }

    // Register (or deduplicate) a single-node pattern list. Returns list ID or kNone if unsupported.
    std::uint32_t registerSingleNode(const PatternIR& pattern,
                                     std::size_t nodeIdx,
                                     const std::vector<std::uint16_t>* relevantSites) {
        if (nodeIdx >= pattern.nodes.size()) return kNone;
        const auto& node = pattern.nodes[nodeIdx];
        if (node.molecule_type >= types_by_id_.size() || !types_by_id_[node.molecule_type]) {
            return kNone;
        }
        const auto& mt = *types_by_id_[node.molecule_type];
        const bool dup = type_has_dup_[node.molecule_type] != 0;

        // Deduplicate against already registered lists of the same molecule type.
        for (const std::uint32_t existingId : single_by_type_[node.molecule_type]) {
            const auto& existing = single_lists_[existingId];
            if (sameSingleNodeKey(existing, node, dup, relevantSites)) {
                return existingId;
            }
        }

        const std::uint32_t id = static_cast<std::uint32_t>(single_lists_.size());
        single_lists_.emplace_back();
        auto& lst = single_lists_.back();
        lst.node = node;
        lst.dup_sites = dup;
        if (relevantSites != nullptr) {
            lst.has_rel_filter = true;
            lst.relevant_sites = *relevantSites;
        }
        if (dup) {
            lst.spec = buildNodeSpec(pattern, nodeIdx, mt);
            if (lst.spec.mentioned.size() == 1) {
                const std::uint16_t ps = lst.spec.mentioned[0];
                lst.dup_pool.single_mentioned_site = ps;
                lst.single_site_relevant = !lst.has_rel_filter ||
                    std::find(lst.relevant_sites.begin(), lst.relevant_sites.end(), ps) !=
                        lst.relevant_sites.end();
            } else {
                lst.dup_pool.site_map_stride = lst.spec.total_sites;
            }
        }
        single_by_type_[node.molecule_type].push_back(id);
        return id;
    }

    // Register a simple 2-node 1-bond pattern. Returns bond list ID or kNone if ineligible.
    std::uint32_t registerSimpleBond(const PatternIR& pattern) {
        if (pattern.nodes.size() != 2 || pattern.bonds.size() != 1 ||
            !pattern.aliases.empty() || !pattern.connected_to.empty() ||
            !pattern.species_compartments.empty() || !pattern.interchangeable.empty()) {
            return kNone;
        }
        for (const auto& mc : pattern.molecularity) {
            if (mc.kind != MolecularityKind::SameComplex) return kNone;
        }
        const auto& bond = pattern.bonds.front();
        if (bond.first == bond.second) return kNone;

        const TypeId t0 = pattern.nodes[0].molecule_type;
        const TypeId t1 = pattern.nodes[1].molecule_type;
        if (t0 >= types_by_id_.size() || !types_by_id_[t0] ||
            t1 >= types_by_id_.size() || !types_by_id_[t1]) {
            return kNone;
        }
        const auto& mt0 = *types_by_id_[t0];
        const auto& mt1 = *types_by_id_[t1];
        const bool dup0 = type_has_dup_[t0] != 0;
        const bool dup1 = type_has_dup_[t1] != 0;
        NodeSpec spec0, spec1;
        if (dup0) {
            spec0 = buildNodeSpec(pattern, 0, mt0);
            if (spec0.mentioned.size() > 1) return kNone;
        }
        if (dup1) {
            spec1 = buildNodeSpec(pattern, 1, mt1);
            if (spec1.mentioned.size() > 1) return kNone;
        }

        const std::uint32_t id = static_cast<std::uint32_t>(bond_lists_.size());
        bond_lists_.emplace_back();
        auto& bl = bond_lists_.back();
        bl.nodeA = pattern.nodes[0];
        bl.nodeB = pattern.nodes[1];
        bl.aPatSite = static_cast<std::uint16_t>(bond.first == 0 ? bond.first_site : bond.second_site);
        bl.bPatSite = static_cast<std::uint16_t>(bond.first == 0 ? bond.second_site : bond.first_site);
        bl.dupA = dup0;
        bl.dupB = dup1;
        bl.specA = std::move(spec0);
        bl.specB = std::move(spec1);
        bl.typeASitesCount = static_cast<std::uint16_t>(mt0.sites.size());
        bl.typeBSitesCount = static_cast<std::uint16_t>(mt1.sites.size());
        bl.hasCompA = bl.nodeA.compartment.has_value();
        bl.reqCompA = bl.hasCompA ? *bl.nodeA.compartment : 0;
        bl.hasCompB = bl.nodeB.compartment.has_value();
        bl.reqCompB = bl.hasCompB ? *bl.nodeB.compartment : 0;

        bl.aSiteMask.assign(mt0.sites.size(), 0);
        if (dup0) {
            bl.aSites = bl.specA.same_name_sites[bl.aPatSite];
        } else {
            bl.aSites = {bl.aPatSite};
        }
        for (const auto s : bl.aSites) bl.aSiteMask[s] = 1;

        bl.bSiteMask.assign(mt1.sites.size(), 0);
        if (dup1) {
            bl.bSites = bl.specB.same_name_sites[bl.bPatSite];
        } else {
            bl.bSites = {bl.bPatSite};
        }
        for (const auto s : bl.bSites) bl.bSiteMask[s] = 1;

        bond_a_by_type_[t0].push_back(id);
        bond_b_by_type_[t1].push_back(id);
        return id;
    }

    // Build initial index from full state and activate dirty-slot tracking on state.
    void initialize(GenericGraphState& state) {
        stride_ = state.stride();
        const std::size_t cap = state.capacity();
        slot_type_.assign(cap, kNoType);
        for (std::uint32_t slot = 0; slot < static_cast<std::uint32_t>(cap); ++slot) {
            if (!state.slotAlive(slot)) continue;
            const TypeId t = state.typeAtSlot(slot);
            slot_type_[slot] = t;
            if (t < single_by_type_.size()) {
                for (const auto listId : single_by_type_[t]) {
                    syncSingleSlot(single_lists_[listId], slot, state, true);
                }
            }
            if (t < bond_a_by_type_.size() && state.anySiteBoundAtSlot(slot)) {
                for (const auto blId : bond_a_by_type_[t]) {
                    auto& bl = bond_lists_[blId];
                    for (const auto sA : bl.aSites) {
                        syncHalfBond(bl, slot, sA, state);
                    }
                }
            }
        }
        state.enableDirtyTracking(true);
        initialized_ = true;
    }

    // Incrementally update all affected lists for dirty slots recorded since last sync.
    void sync(GenericGraphState& state) {
        if (!initialized_) return;
        const auto& dirty = state.dirtySlots();
        if (dirty.empty()) return;

        const std::size_t cap = state.capacity();
        if (slot_type_.size() < cap) slot_type_.resize(cap, kNoType);

        for (const std::uint32_t slot : dirty) {
            const TypeId oldType = slot_type_[slot];
            const bool alive = state.slotAlive(slot);
            const TypeId newType = alive ? state.typeAtSlot(slot) : kNoType;

            // 1. Update SingleNodeLists.
            if (oldType != kNoType && oldType != newType && oldType < single_by_type_.size()) {
                for (const auto listId : single_by_type_[oldType]) {
                    removeSingleSlot(single_lists_[listId], slot);
                }
            }
            if (newType != kNoType && newType < single_by_type_.size()) {
                for (const auto listId : single_by_type_[newType]) {
                    syncSingleSlot(single_lists_[listId], slot, state, true);
                }
            }

            // 2. Update SimpleBondLists.
            if (oldType != kNoType && oldType != newType && oldType < bond_a_by_type_.size()) {
                for (const auto blId : bond_a_by_type_[oldType]) {
                    auto& bl = bond_lists_[blId];
                    for (const auto sA : bl.aSites) {
                        removeHalfBond(bl, slot, sA);
                    }
                }
            }
            if (newType != kNoType) {
                if (newType < bond_a_by_type_.size()) {
                    for (const auto blId : bond_a_by_type_[newType]) {
                        auto& bl = bond_lists_[blId];
                        for (const auto sA : bl.aSites) {
                            syncHalfBond(bl, slot, sA, state);
                        }
                    }
                }
                if (state.anySiteBoundAtSlot(slot) && newType < bond_b_by_type_.size()) {
                    const std::size_t baseB = state.slotBase(slot);
                    for (const auto blId : bond_b_by_type_[newType]) {
                        auto& bl = bond_lists_[blId];
                        for (const auto sB : bl.bSites) {
                            const auto bi = state.bondAtOffset(baseB + sB);
                            if (!bi.particle.valid() || bi.particle.index == slot) continue;
                            if (!state.alive(bi.particle)) continue;
                            const std::uint32_t slotA = bi.particle.index;
                            if (state.typeAtSlot(slotA) != bl.nodeA.molecule_type) continue;
                            if (bi.site < bl.aSiteMask.size() && bl.aSiteMask[bi.site]) {
                                syncHalfBond(bl, slotA, bi.site, state);
                            }
                        }
                    }
                }
            }
            slot_type_[slot] = newType;
        }
        state.clearDirtySlots();
    }

    const SingleNodeList& singleList(std::uint32_t id) const noexcept { return single_lists_[id]; }
    const SimpleBondList& bondList(std::uint32_t id) const noexcept { return bond_lists_[id]; }
    std::size_t singleListCount() const noexcept { return single_lists_.size(); }
    std::size_t bondListCount() const noexcept { return bond_lists_.size(); }

private:
    static bool containsState(const std::vector<std::int32_t>& states, std::int32_t val) noexcept {
        return std::find(states.begin(), states.end(), val) != states.end();
    }

    static bool siteConstraintMatchesAtOffset(const PatternIR::SiteConstraint& c,
                                              std::size_t base,
                                              std::uint16_t site,
                                              const GenericGraphState& state) noexcept {
        const std::size_t off = base + site;
        switch (c.kind) {
            case PatternIR::SiteConstraintKind::State:
                return state.siteStateAtOffset(off) == c.state;
            case PatternIR::SiteConstraintKind::StateSet:
                return containsState(c.states, state.siteStateAtOffset(off));
            case PatternIR::SiteConstraintKind::Free:
                return !state.boundAtOffset(off);
            case PatternIR::SiteConstraintKind::Bound:
                return state.boundAtOffset(off);
        }
        return false;
    }

    static bool nodeMatchesSlotKnownType(const PatternIR::Node& node,
                                         std::uint32_t slot,
                                         const GenericGraphState& state) noexcept {
        if (node.compartment.has_value() && state.compartmentAtSlot(slot) != *node.compartment) {
            return false;
        }
        if (node.constraints.empty()) return true;
        const std::size_t base = state.slotBase(slot);
        for (const auto& c : node.constraints) {
            if (!siteConstraintMatchesAtOffset(c, base, static_cast<std::uint16_t>(c.site), state)) {
                return false;
            }
        }
        return true;
    }

    static bool concreteSiteSatisfiesAtOffset(const PatternIR::Node& node,
                                              const NodeSpec& spec,
                                              std::uint16_t patSite,
                                              std::uint16_t concSite,
                                              std::size_t base,
                                              const GenericGraphState& state) noexcept {
        for (const auto ci : spec.constraints_by_site[patSite]) {
            if (!siteConstraintMatchesAtOffset(node.constraints[ci], base, concSite, state)) {
                return false;
            }
        }
        return true;
    }

    static NodeSpec buildNodeSpec(const PatternIR& pattern,
                                  std::size_t nodeIdx,
                                  const MoleculeTypeIR& type) {
        NodeSpec spec;
        spec.total_sites = static_cast<std::uint16_t>(type.sites.size());
        const auto& node = pattern.nodes[nodeIdx];
        for (const auto& c : node.constraints) {
            spec.mentioned.push_back(static_cast<std::uint16_t>(c.site));
        }
        for (const auto s : node.mentioned_sites) {
            spec.mentioned.push_back(static_cast<std::uint16_t>(s));
        }
        for (const auto& b : pattern.bonds) {
            if (b.first == nodeIdx) spec.mentioned.push_back(static_cast<std::uint16_t>(b.first_site));
            if (b.second == nodeIdx) spec.mentioned.push_back(static_cast<std::uint16_t>(b.second_site));
        }
        std::sort(spec.mentioned.begin(), spec.mentioned.end());
        spec.mentioned.erase(std::unique(spec.mentioned.begin(), spec.mentioned.end()), spec.mentioned.end());
        spec.constraints_by_site.resize(spec.total_sites);
        for (std::size_t ci = 0; ci < node.constraints.size(); ++ci) {
            spec.constraints_by_site[node.constraints[ci].site].push_back(ci);
        }
        spec.same_name_sites.resize(spec.total_sites);
        for (std::uint16_t ps = 0; ps < spec.total_sites; ++ps) {
            const auto& name = type.sites[ps].name;
            for (std::uint16_t cs = 0; cs < spec.total_sites; ++cs) {
                if (type.sites[cs].name == name) spec.same_name_sites[ps].push_back(cs);
            }
        }
        return spec;
    }

    static bool sameNodeDef(const PatternIR::Node& a, const PatternIR::Node& b) {
        if (a.molecule_type != b.molecule_type || a.compartment != b.compartment ||
            a.constraints.size() != b.constraints.size() ||
            a.mentioned_sites != b.mentioned_sites) {
            return false;
        }
        for (std::size_t i = 0; i < a.constraints.size(); ++i) {
            const auto& ca = a.constraints[i];
            const auto& cb = b.constraints[i];
            if (ca.kind != cb.kind || ca.site != cb.site || ca.state != cb.state ||
                ca.states != cb.states) {
                return false;
            }
        }
        return true;
    }

    static bool sameSingleNodeKey(const SingleNodeList& existing,
                                  const PatternIR::Node& node,
                                  bool dup,
                                  const std::vector<std::uint16_t>* relSites) {
        if (existing.dup_sites != dup) return false;
        if (!sameNodeDef(existing.node, node)) return false;
        if (dup) {
            const bool wantRel = (relSites != nullptr);
            if (existing.has_rel_filter != wantRel) return false;
            if (wantRel && existing.relevant_sites != *relSites) return false;
        }
        return true;
    }

    static void removeFastVec(std::vector<ParticleId>& vec,
                              std::vector<std::uint32_t>& posBySlot,
                              std::uint32_t slot) noexcept {
        if (slot >= posBySlot.size()) return;
        const std::uint32_t pos = posBySlot[slot];
        if (pos == kNone) return;
        const std::uint32_t last = static_cast<std::uint32_t>(vec.size() - 1);
        if (pos != last) {
            const ParticleId moved = vec[last];
            vec[pos] = moved;
            posBySlot[moved.index] = pos;
        }
        vec.pop_back();
        posBySlot[slot] = kNone;
    }

    static void upsertFastVec(std::vector<ParticleId>& vec,
                              std::vector<std::uint32_t>& posBySlot,
                              std::uint32_t slot,
                              ParticleId p) {
        if (slot >= posBySlot.size()) posBySlot.resize(static_cast<std::size_t>(slot) + 1, kNone);
        const std::uint32_t pos = posBySlot[slot];
        if (pos == kNone) {
            posBySlot[slot] = static_cast<std::uint32_t>(vec.size());
            vec.push_back(p);
        } else {
            vec[pos] = p;
        }
    }

    void removeSingleSlot(SingleNodeList& lst, std::uint32_t slot) {
        if (!lst.dup_sites) {
            removeFastVec(lst.fast_particles, lst.fast_pos, slot);
            removeFastVec(lst.fast_bound, lst.fast_bound_pos, slot);
        } else {
            lst.dup_pool.removeAllForSlot(slot);
            lst.dup_bound.removeAllForSlot(slot);
        }
    }

    template <class Callback>
    void enumerateDupSiteMaps(const PatternIR::Node& node,
                              const NodeSpec& spec,
                              std::uint32_t slot,
                              const GenericGraphState& state,
                              Callback&& onMap) const {
        if (node.compartment.has_value() && state.compartmentAtSlot(slot) != *node.compartment) {
            return;
        }
        const std::size_t base = state.slotBase(slot);
        const std::size_t totalSites = spec.total_sites;
        std::array<std::uint16_t, 16> smapStack{};
        std::array<std::uint8_t, 16> usedStack{};
        std::vector<std::uint16_t> smapHeap;
        std::vector<std::uint8_t> usedHeap;
        std::uint16_t* smap = smapStack.data();
        std::uint8_t* used = usedStack.data();
        if (totalSites > smapStack.size()) {
            smapHeap.resize(totalSites, 0);
            usedHeap.resize(totalSites, 0);
            smap = smapHeap.data();
            used = usedHeap.data();
        }
        for (std::size_t s = 0; s < totalSites; ++s) smap[s] = static_cast<std::uint16_t>(s);
        if (spec.mentioned.empty()) {
            onMap(smap, totalSites);
            return;
        }
        struct Rec {
            const PatternIR::Node& node;
            const NodeSpec& spec;
            std::size_t base;
            const GenericGraphState& state;
            std::uint16_t* smap;
            std::uint8_t* used;
            std::size_t totalSites;
            Callback& onMap;
            void run(std::size_t idx) const {
                if (idx == spec.mentioned.size()) {
                    onMap(smap, totalSites);
                    return;
                }
                const std::uint16_t ps = spec.mentioned[idx];
                for (const std::uint16_t cs : spec.same_name_sites[ps]) {
                    if (used[cs]) continue;
                    if (!concreteSiteSatisfiesAtOffset(node, spec, ps, cs, base, state)) continue;
                    smap[ps] = cs;
                    used[cs] = 1;
                    run(idx + 1);
                    used[cs] = 0;
                }
            }
        };
        Rec{node, spec, base, state, smap, used, totalSites, onMap}.run(0);
    }

    void syncSingleSlot(SingleNodeList& lst, std::uint32_t slot,
                        const GenericGraphState& state, bool knownAliveAndType) {
        const bool aliveAndType = knownAliveAndType ||
            (state.slotAlive(slot) && state.typeAtSlot(slot) == lst.node.molecule_type);
        if (!aliveAndType) {
            removeSingleSlot(lst, slot);
            return;
        }
        const ParticleId p = state.particleAtSlot(slot);
        const bool isBound = state.anySiteBoundAtSlot(slot);
        if (!lst.dup_sites) {
            if (nodeMatchesSlotKnownType(lst.node, slot, state)) {
                upsertFastVec(lst.fast_particles, lst.fast_pos, slot, p);
                if (isBound) upsertFastVec(lst.fast_bound, lst.fast_bound_pos, slot, p);
                else removeFastVec(lst.fast_bound, lst.fast_bound_pos, slot);
            } else {
                removeFastVec(lst.fast_particles, lst.fast_pos, slot);
                removeFastVec(lst.fast_bound, lst.fast_bound_pos, slot);
            }
            return;
        }

        // Duplicate-site single-node update.
        lst.dup_pool.removeAllForSlot(slot);
        lst.dup_bound.removeAllForSlot(slot);
        if (lst.spec.mentioned.size() == 1) {
            if (lst.node.compartment.has_value() &&
                state.compartmentAtSlot(slot) != *lst.node.compartment) {
                return;
            }
            const std::uint16_t ps = lst.spec.mentioned[0];
            const std::size_t base = state.slotBase(slot);
            for (const std::uint16_t cs : lst.spec.same_name_sites[ps]) {
                if (concreteSiteSatisfiesAtOffset(lst.node, lst.spec, ps, cs, base, state)) {
                    lst.dup_pool.addConcreteSite(slot, p, cs);
                    if (isBound) lst.dup_bound.addParticleOnly(slot, p);
                    if (!lst.single_site_relevant) break;
                }
            }
            return;
        }
        if (lst.has_rel_filter && lst.relevant_sites.empty()) {
            bool found = false;
            enumerateDupSiteMaps(lst.node, lst.spec, slot, state,
                                 [&](const std::uint16_t* smap, std::size_t len) {
                                     if (found) return;
                                     found = true;
                                     lst.dup_pool.addSiteMap(slot, p, smap, len);
                                     if (isBound) lst.dup_bound.addParticleOnly(slot, p);
                                 });
        } else if (lst.has_rel_filter) {
            const std::size_t relLen = lst.relevant_sites.size();
            std::array<std::uint16_t, 16> keyStack{};
            std::vector<std::uint16_t> keyHeap;
            std::uint16_t* key = keyStack.data();
            if (relLen > keyStack.size()) {
                keyHeap.resize(relLen);
                key = keyHeap.data();
            }
            seen_rel_scratch_.clear();
            enumerateDupSiteMaps(lst.node, lst.spec, slot, state,
                                 [&](const std::uint16_t* smap, std::size_t len) {
                                     for (std::size_t ri = 0; ri < relLen; ++ri) {
                                         const auto rs = lst.relevant_sites[ri];
                                         key[ri] = rs < len ? smap[rs] : rs;
                                     }
                                     bool dup = false;
                                     for (std::size_t off = 0; off < seen_rel_scratch_.size(); off += relLen) {
                                         bool eq = true;
                                         for (std::size_t ri = 0; ri < relLen; ++ri) {
                                             if (seen_rel_scratch_[off + ri] != key[ri]) { eq = false; break; }
                                         }
                                         if (eq) { dup = true; break; }
                                     }
                                     if (!dup) {
                                         seen_rel_scratch_.insert(seen_rel_scratch_.end(), key, key + relLen);
                                         lst.dup_pool.addSiteMap(slot, p, smap, len);
                                         if (isBound) lst.dup_bound.addParticleOnly(slot, p);
                                     }
                                 });
        } else {
            enumerateDupSiteMaps(lst.node, lst.spec, slot, state,
                                 [&](const std::uint16_t* smap, std::size_t len) {
                                     lst.dup_pool.addSiteMap(slot, p, smap, len);
                                     if (isBound) lst.dup_bound.addParticleOnly(slot, p);
                                 });
        }
    }

    void removeHalfBond(SimpleBondList& bl, std::uint32_t slotA, std::uint16_t sA) noexcept {
        const std::size_t hb = static_cast<std::size_t>(slotA) * stride_ + sA;
        if (hb >= bl.pos_by_hb.size()) return;
        const std::uint32_t pos = bl.pos_by_hb[hb];
        if (pos == kNone) return;
        const std::uint32_t last = static_cast<std::uint32_t>(bl.hits.size() - 1);
        if (pos != last) {
            const auto moved = bl.hits[last];
            bl.hits[pos] = moved;
            const std::size_t movedHb = static_cast<std::size_t>(moved.pA.index) * stride_ + moved.sA;
            bl.pos_by_hb[movedHb] = pos;
        }
        bl.hits.pop_back();
        bl.pos_by_hb[hb] = kNone;
    }

    void syncHalfBond(SimpleBondList& bl, std::uint32_t slotA, std::uint16_t sA,
                      const GenericGraphState& state) {
        bool valid = false;
        SimpleBondHit hit{};
        if (state.slotAlive(slotA) &&
            state.typeAtSlot(slotA) == bl.nodeA.molecule_type &&
            state.anySiteBoundAtSlot(slotA) &&
            (!bl.hasCompA || state.compartmentAtSlot(slotA) == bl.reqCompA) &&
            (bl.dupA || nodeMatchesSlotKnownType(bl.nodeA, slotA, state))) {
            const std::size_t baseA = state.slotBase(slotA);
            const auto bi = state.bondAtOffset(baseA + sA);
            if (bi.particle.valid() && bi.particle.index != slotA &&
                state.alive(bi.particle) &&
                state.typeAtSlot(bi.particle.index) == bl.nodeB.molecule_type &&
                (!bl.hasCompB || state.compartmentAtSlot(bi.particle.index) == bl.reqCompB) &&
                bi.site < bl.bSiteMask.size() && bl.bSiteMask[bi.site] &&
                (!bl.dupA || concreteSiteSatisfiesAtOffset(bl.nodeA, bl.specA, bl.aPatSite, sA, baseA, state))) {
                const std::uint32_t slotB = bi.particle.index;
                const bool bOk = bl.dupB
                    ? concreteSiteSatisfiesAtOffset(bl.nodeB, bl.specB, bl.bPatSite, bi.site,
                                                    state.slotBase(slotB), state)
                    : nodeMatchesSlotKnownType(bl.nodeB, slotB, state);
                if (bOk) {
                    valid = true;
                    hit = SimpleBondHit{state.particleAtSlot(slotA), bi.particle, sA, bi.site};
                }
            }
        }
        if (!valid) {
            removeHalfBond(bl, slotA, sA);
            return;
        }
        const std::size_t hb = static_cast<std::size_t>(slotA) * stride_ + sA;
        if (hb >= bl.pos_by_hb.size()) bl.pos_by_hb.resize(hb + 1, kNone);
        const std::uint32_t pos = bl.pos_by_hb[hb];
        if (pos == kNone) {
            bl.pos_by_hb[hb] = static_cast<std::uint32_t>(bl.hits.size());
            bl.hits.push_back(hit);
        } else {
            bl.hits[pos] = hit;
        }
    }

    const ModelIR* model_;
    std::uint16_t stride_{1};
    bool initialized_{false};
    std::vector<const MoleculeTypeIR*> types_by_id_;
    std::vector<std::uint8_t> type_has_dup_;
    std::vector<TypeId> slot_type_;

    std::vector<SingleNodeList> single_lists_;
    std::vector<SimpleBondList> bond_lists_;
    std::vector<std::vector<std::uint32_t>> single_by_type_;
    std::vector<std::vector<std::uint32_t>> bond_a_by_type_;
    std::vector<std::vector<std::uint32_t>> bond_b_by_type_;
    mutable std::vector<std::uint16_t> seen_rel_scratch_;
};

} // namespace nfnext
