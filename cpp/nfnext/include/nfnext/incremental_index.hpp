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
#include <unordered_map>
#include <unordered_set>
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

    struct RelKeyHash {
        std::size_t operator()(const std::vector<std::uint32_t>& v) const noexcept {
            std::size_t h = v.size();
            for (const auto x : v) {
                h ^= static_cast<std::size_t>(x) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            }
            return h;
        }
    };

    // Incremental match index for arbitrary connected patterns (k >= 2 nodes).
    // Uses per-slot intrusive occurrence lists for O(k) invalidation on dirty slots
    // and radius-D local BFS + type-count prefiltering for O(local complex) rediscovery.
    struct ConnectedPatternList {
        static constexpr std::size_t kMaxFastNodes = 16;
        static constexpr std::size_t kMaxFastSites = 16;

        struct BackEdge {
            std::uint16_t my_site{0};
            std::uint8_t other_depth{0};
            std::uint16_t other_site{0};
        };

        PatternIR pattern;
        std::size_t k{0};
        std::size_t diameter{1};
        std::vector<std::pair<TypeId, std::uint16_t>> required_type_counts;
        std::vector<std::uint8_t> has_type_mask;

        // Precompiled spanning-tree DFS plan for zero-alloc local matching.
        bool use_fast_tree{false};
        bool any_dup_node{false};
        std::vector<std::uint8_t> order;          // depth -> pattern node index
        std::vector<std::uint8_t> pos_in_order;   // pattern node index -> depth
        std::vector<std::uint8_t> parent_depth;   // depth -> parent depth (depth >= 1)
        std::vector<std::uint16_t> parent_site;   // depth -> pattern site on parent
        std::vector<std::uint16_t> child_site;    // depth -> pattern site on child
        std::vector<std::vector<BackEdge>> back_edges; // depth -> extra bonds to <= depth
        std::vector<std::uint8_t> node_dup;       // indexed by pattern node index
        std::vector<std::uint16_t> node_total_sites; // indexed by pattern node index
        std::vector<NodeSpec> node_specs;         // indexed by pattern node index (populated if node_dup)
        std::vector<std::array<std::uint16_t, kMaxFastSites>> same_name_masks; // [nodeIdx][patSite] bitmask

        bool has_rel_dedup{false};
        bool has_context_node{false};
        std::vector<bool> rel_nodes;
        std::vector<std::vector<std::uint16_t>> rel_sites;

        std::vector<Embedding> embeddings;
        std::vector<std::uint32_t> anchor_slots;

        // Per-slot intrusive linked list of occurrences: occ = entryIdx * k + nodeIdx.
        std::vector<std::uint32_t> slot_head;
        std::vector<std::uint32_t> occ_slot;
        std::vector<std::uint32_t> occ_prev;
        std::vector<std::uint32_t> occ_next;

        // Only populated when has_context_node == true.
        std::unordered_map<std::vector<std::uint32_t>, std::uint32_t, RelKeyHash> rel_key_to_entry;
        std::vector<std::vector<std::uint32_t>> entry_rel_keys;

        std::size_t size() const noexcept { return embeddings.size(); }
        bool empty() const noexcept { return embeddings.empty(); }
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
        connected_by_type_.resize(nTypes);
        conn_type_counts_.assign(nTypes, 0);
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

    // Register (or deduplicate) an incremental connected pattern list (k >= 2 nodes).
    // Returns connected list ID or kNone if pattern is disconnected or unsupported.
    std::uint32_t registerConnectedPattern(
        const PatternIR& pattern,
        const std::vector<bool>* relNodes = nullptr,
        const std::vector<std::vector<std::uint16_t>>* relSites = nullptr) {
        const std::size_t k = pattern.nodes.size();
        if (k < 2 || pattern.bonds.empty() || !pattern.aliases.empty() ||
            !pattern.connected_to.empty() || !pattern.species_compartments.empty() ||
            !pattern.interchangeable.empty()) {
            return kNone;
        }
        for (const auto& mc : pattern.molecularity) {
            if (mc.kind != MolecularityKind::SameComplex) return kNone;
        }
        bool anyDupType = false;
        for (const auto& n : pattern.nodes) {
            if (n.molecule_type >= types_by_id_.size() || !types_by_id_[n.molecule_type]) {
                return kNone;
            }
            if (type_has_dup_[n.molecule_type] != 0) anyDupType = true;
        }
        // Build adjacency list and verify pattern is a single connected component; compute diameter.
        std::vector<std::vector<std::size_t>> adj(k);
        for (const auto& b : pattern.bonds) {
            if (b.first >= k || b.second >= k) return kNone;
            if (b.first != b.second) {
                adj[b.first].push_back(b.second);
                adj[b.second].push_back(b.first);
            }
        }
        std::size_t diameter = 1;
        std::vector<std::size_t> dist(k);
        std::vector<std::size_t> q;
        q.reserve(k);
        for (std::size_t src = 0; src < k; ++src) {
            std::fill(dist.begin(), dist.end(), std::numeric_limits<std::size_t>::max());
            q.clear();
            dist[src] = 0;
            q.push_back(src);
            for (std::size_t h = 0; h < q.size(); ++h) {
                const std::size_t u = q[h];
                if (dist[u] > diameter) diameter = dist[u];
                for (const std::size_t v : adj[u]) {
                    if (dist[v] == std::numeric_limits<std::size_t>::max()) {
                        dist[v] = dist[u] + 1;
                        q.push_back(v);
                    }
                }
            }
            if (q.size() != k) return kNone; // disconnected
        }

        bool hasRelDedup = false;
        bool hasContextNode = false;
        std::vector<bool> rn;
        std::vector<std::vector<std::uint16_t>> rs;
        if (relNodes != nullptr && relSites != nullptr) {
            for (std::size_t u = 0; u < k; ++u) {
                if (u < relNodes->size() && !(*relNodes)[u]) {
                    hasContextNode = true;
                    break;
                }
            }
            if (hasContextNode) {
                bool anyRel = false;
                for (std::size_t u = 0; u < k; ++u) {
                    if (u >= relNodes->size() || (*relNodes)[u]) { anyRel = true; break; }
                }
                if (!anyRel) return kNone;
                hasRelDedup = true;
                rn = *relNodes;
                rs = *relSites;
            } else if (anyDupType) {
                hasRelDedup = true;
                rn = *relNodes;
                rs = *relSites;
            }
        }

        // Deduplicate against already registered ConnectedPatternLists.
        for (std::uint32_t existingId = 0; existingId < static_cast<std::uint32_t>(connected_lists_.size()); ++existingId) {
            const auto& ex = connected_lists_[existingId];
            if (sameConnectedKey(ex, pattern, hasRelDedup, hasContextNode, rn, rs)) {
                return existingId;
            }
        }

        const std::uint32_t id = static_cast<std::uint32_t>(connected_lists_.size());
        connected_lists_.emplace_back();
        auto& cl = connected_lists_.back();
        cl.pattern = pattern;
        cl.k = k;
        cl.diameter = diameter;
        cl.has_rel_dedup = hasRelDedup;
        cl.has_context_node = hasContextNode;
        cl.rel_nodes = std::move(rn);
        cl.rel_sites = std::move(rs);
        cl.has_type_mask.assign(types_by_id_.size(), 0);
        for (const auto& n : pattern.nodes) {
            cl.has_type_mask[n.molecule_type] = 1;
            bool foundT = false;
            for (auto& [tid, cnt] : cl.required_type_counts) {
                if (tid == n.molecule_type) { ++cnt; foundT = true; break; }
            }
            if (!foundT) cl.required_type_counts.emplace_back(n.molecule_type, std::uint16_t{1});
        }
        for (const auto& [tid, _] : cl.required_type_counts) {
            connected_by_type_[tid].push_back(id);
        }

        // Precompile zero-alloc spanning-tree matching plan when bounds fit stack arrays.
        bool fastOk = (k <= ConnectedPatternList::kMaxFastNodes);
        cl.any_dup_node = anyDupType;
        cl.node_dup.resize(k, 0);
        cl.node_total_sites.resize(k, 0);
        cl.node_specs.resize(k);
        cl.same_name_masks.resize(k);
        for (std::size_t u = 0; u < k; ++u) {
            const TypeId t = pattern.nodes[u].molecule_type;
            const auto& mt = *types_by_id_[t];
            cl.node_total_sites[u] = static_cast<std::uint16_t>(mt.sites.size());
            if (mt.sites.size() > ConnectedPatternList::kMaxFastSites) fastOk = false;
            cl.node_dup[u] = type_has_dup_[t];
            cl.same_name_masks[u].fill(0);
            if (cl.node_dup[u] != 0) {
                cl.node_specs[u] = buildNodeSpec(pattern, u, mt);
                if (mt.sites.size() <= ConnectedPatternList::kMaxFastSites) {
                    for (std::size_t ps = 0; ps < mt.sites.size(); ++ps) {
                        std::uint16_t mask = 0;
                        for (const auto cs : cl.node_specs[u].same_name_sites[ps]) {
                            mask |= static_cast<std::uint16_t>(1u << cs);
                        }
                        cl.same_name_masks[u][ps] = mask;
                    }
                }
            }
        }
        if (fastOk) {
            // Choose root node: prefer non-dup node with highest constraints + bond degree.
            std::size_t root = 0;
            int bestScore = -1;
            for (std::size_t u = 0; u < k; ++u) {
                const int score = (cl.node_dup[u] == 0 ? 1000 : 0) +
                    static_cast<int>(pattern.nodes[u].constraints.size()) * 10 +
                    static_cast<int>(adj[u].size()) * 2;
                if (score > bestScore) { bestScore = score; root = u; }
            }
            cl.order.clear();
            cl.order.reserve(k);
            cl.pos_in_order.assign(k, 0xFFu);
            cl.parent_depth.assign(k, 0);
            cl.parent_site.assign(k, 0);
            cl.child_site.assign(k, 0);
            cl.back_edges.assign(k, {});
            std::vector<std::uint8_t> bondUsed(pattern.bonds.size(), 0);
            cl.pos_in_order[root] = 0;
            cl.order.push_back(static_cast<std::uint8_t>(root));
            for (std::size_t h = 0; h < cl.order.size(); ++h) {
                const std::size_t u = cl.order[h];
                for (std::size_t bi = 0; bi < pattern.bonds.size(); ++bi) {
                    if (bondUsed[bi]) continue;
                    const auto& b = pattern.bonds[bi];
                    if (b.first == b.second) continue;
                    std::size_t v = k;
                    std::uint16_t uSite = 0, vSite = 0;
                    if (b.first == u) { v = b.second; uSite = static_cast<std::uint16_t>(b.first_site); vSite = static_cast<std::uint16_t>(b.second_site); }
                    else if (b.second == u) { v = b.first; uSite = static_cast<std::uint16_t>(b.second_site); vSite = static_cast<std::uint16_t>(b.first_site); }
                    else continue;
                    if (cl.pos_in_order[v] == 0xFFu) {
                        const std::uint8_t d = static_cast<std::uint8_t>(cl.order.size());
                        cl.pos_in_order[v] = d;
                        cl.order.push_back(static_cast<std::uint8_t>(v));
                        cl.parent_depth[d] = static_cast<std::uint8_t>(h);
                        cl.parent_site[d] = uSite;
                        cl.child_site[d] = vSite;
                        bondUsed[bi] = 1;
                    }
                }
            }
            for (std::size_t bi = 0; bi < pattern.bonds.size(); ++bi) {
                if (bondUsed[bi]) continue;
                const auto& b = pattern.bonds[bi];
                const std::uint8_t d1 = cl.pos_in_order[b.first];
                const std::uint8_t d2 = cl.pos_in_order[b.second];
                if (d1 >= d2) {
                    cl.back_edges[d1].push_back({static_cast<std::uint16_t>(b.first_site), d2, static_cast<std::uint16_t>(b.second_site)});
                } else {
                    cl.back_edges[d2].push_back({static_cast<std::uint16_t>(b.second_site), d1, static_cast<std::uint16_t>(b.first_site)});
                }
            }
            cl.use_fast_tree = (cl.order.size() == k);
        }
        return id;
    }

    // Lookup an already-registered connected pattern without registering a new one.
    std::uint32_t findConnectedPattern(const PatternIR& pattern) const {
        const std::vector<bool> emptyRn;
        const std::vector<std::vector<std::uint16_t>> emptyRs;
        for (std::uint32_t id = 0; id < static_cast<std::uint32_t>(connected_lists_.size()); ++id) {
            if (sameConnectedKey(connected_lists_[id], pattern, false, false, emptyRn, emptyRs)) {
                return id;
            }
        }
        return kNone;
    }

    // Build initial index from full state and activate dirty-slot tracking on state.
    void initialize(GenericGraphState& state, const GenericMatcher* matcher = nullptr) {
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
        if (!connected_lists_.empty() && matcher != nullptr) {
            for (auto& cl : connected_lists_) {
                auto initMatches = matcher->enumerate(cl.pattern, state);
                if (initMatches.empty()) continue;
                if (cl.has_context_node) {
                    std::vector<std::uint32_t> rKey;
                    for (auto& emb : initMatches) {
                        buildRelKey(cl, emb, rKey);
                        if (cl.rel_key_to_entry.find(rKey) == cl.rel_key_to_entry.end()) {
                            insertConnectedEntry(cl, std::move(emb), &rKey);
                        }
                    }
                } else if (cl.has_rel_dedup) {
                    seen_local_rel_keys_.clear();
                    std::vector<std::uint32_t> rKey;
                    for (auto& emb : initMatches) {
                        buildRelKey(cl, emb, rKey);
                        if (seen_local_rel_keys_.insert(rKey).second) {
                            insertConnectedEntry(cl, std::move(emb), nullptr);
                        }
                    }
                } else {
                    for (auto& emb : initMatches) {
                        insertConnectedEntry(cl, std::move(emb), nullptr);
                    }
                }
            }
        }
        state.enableDirtyTracking(true);
        initialized_ = true;
    }

    // Incrementally update all affected lists for dirty slots recorded since last sync.
    void sync(GenericGraphState& state, const GenericMatcher* matcher = nullptr) {
        if (!initialized_) return;
        const auto& dirty = state.dirtySlots();
        if (dirty.empty()) return;

        const std::size_t cap = state.capacity();
        if (slot_type_.size() < cap) slot_type_.resize(cap, kNoType);

        const bool hasConn = !connected_lists_.empty() && matcher != nullptr;
        std::uint32_t dirtyEpoch = 0;
        if (hasConn) {
            if (dirty_slot_stamp_.size() < cap) dirty_slot_stamp_.resize(cap, 0);
            if (++dirty_slot_epoch_ == 0) {
                std::fill(dirty_slot_stamp_.begin(), dirty_slot_stamp_.end(), 0);
                dirty_slot_epoch_ = 1;
            }
            dirtyEpoch = dirty_slot_epoch_;
            if (conn_list_stamp_.size() < connected_lists_.size()) {
                conn_list_stamp_.resize(connected_lists_.size(), 0);
            }
            if (++conn_list_epoch_ == 0) {
                std::fill(conn_list_stamp_.begin(), conn_list_stamp_.end(), 0);
                conn_list_epoch_ = 1;
            }
            touched_conn_lists_.clear();
        }

        for (const std::uint32_t slot : dirty) {
            const TypeId oldType = slot_type_[slot];
            const bool alive = state.slotAlive(slot);
            const TypeId newType = alive ? state.typeAtSlot(slot) : kNoType;

            if (hasConn) {
                dirty_slot_stamp_[slot] = dirtyEpoch;
                if (oldType != kNoType && oldType < connected_by_type_.size()) {
                    for (const auto clId : connected_by_type_[oldType]) {
                        if (conn_list_stamp_[clId] != conn_list_epoch_) {
                            conn_list_stamp_[clId] = conn_list_epoch_;
                            touched_conn_lists_.push_back(clId);
                        }
                    }
                }
                if (newType != kNoType && newType != oldType && newType < connected_by_type_.size()) {
                    for (const auto clId : connected_by_type_[newType]) {
                        if (conn_list_stamp_[clId] != conn_list_epoch_) {
                            conn_list_stamp_[clId] = conn_list_epoch_;
                            touched_conn_lists_.push_back(clId);
                        }
                    }
                }
            }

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

        // 3. Update touched ConnectedPatternLists.
        if (hasConn && !touched_conn_lists_.empty()) {
            for (const auto clId : touched_conn_lists_) {
                syncConnectedList(connected_lists_[clId], dirty, dirtyEpoch, state, *matcher);
            }
        }
        state.clearDirtySlots();
    }

    const SingleNodeList& singleList(std::uint32_t id) const noexcept { return single_lists_[id]; }
    const SimpleBondList& bondList(std::uint32_t id) const noexcept { return bond_lists_[id]; }
    const ConnectedPatternList& connectedList(std::uint32_t id) const noexcept { return connected_lists_[id]; }
    std::size_t singleListCount() const noexcept { return single_lists_.size(); }
    std::size_t bondListCount() const noexcept { return bond_lists_.size(); }
    std::size_t connectedListCount() const noexcept { return connected_lists_.size(); }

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

    static bool sameConnectedKey(const ConnectedPatternList& ex,
                                 const PatternIR& pat,
                                 bool hasRelDedup,
                                 bool hasContextNode,
                                 const std::vector<bool>& rn,
                                 const std::vector<std::vector<std::uint16_t>>& rs) {
        if (ex.has_rel_dedup != hasRelDedup || ex.has_context_node != hasContextNode) return false;
        if (ex.pattern.nodes.size() != pat.nodes.size() || ex.pattern.bonds.size() != pat.bonds.size()) {
            return false;
        }
        if (hasRelDedup && (ex.rel_nodes != rn || ex.rel_sites != rs)) return false;
        for (std::size_t i = 0; i < pat.nodes.size(); ++i) {
            if (!sameNodeDef(ex.pattern.nodes[i], pat.nodes[i])) return false;
        }
        for (std::size_t i = 0; i < pat.bonds.size(); ++i) {
            const auto& a = ex.pattern.bonds[i];
            const auto& b = pat.bonds[i];
            if (a.first != b.first || a.first_site != b.first_site ||
                a.second != b.second || a.second_site != b.second_site) {
                return false;
            }
        }
        return true;
    }

    static void buildRelKey(const ConnectedPatternList& cl,
                            const Embedding& m,
                            std::vector<std::uint32_t>& out) {
        out.clear();
        const auto& parts = m.particles();
        for (std::size_t u = 0; u < parts.size(); ++u) {
            if (u < cl.rel_nodes.size() && !cl.rel_nodes[u]) continue;
            out.push_back(parts[u].index);
        }
        out.push_back(0xFFFFFFFFu);
        if (m.hasSiteMaps()) {
            const auto& smaps = m.siteMaps();
            for (std::size_t u = 0; u < cl.rel_sites.size() && u < smaps.size(); ++u) {
                if (u < cl.rel_nodes.size() && !cl.rel_nodes[u]) continue;
                for (const auto rs : cl.rel_sites[u]) {
                    if (rs < smaps[u].size()) out.push_back(static_cast<std::uint32_t>(smaps[u][rs]));
                }
            }
        }
    }

    static void insertConnectedEntry(ConnectedPatternList& cl,
                                     Embedding&& emb,
                                     const std::vector<std::uint32_t>* relKey) {
        const std::uint32_t eIdx = static_cast<std::uint32_t>(cl.embeddings.size());
        const std::size_t k = cl.k;
        const std::uint32_t anchor = emb.particle(0).index;
        const std::size_t occBase = static_cast<std::size_t>(eIdx) * k;
        cl.occ_slot.resize(occBase + k);
        cl.occ_prev.resize(occBase + k);
        cl.occ_next.resize(occBase + k);
        for (std::size_t u = 0; u < k; ++u) {
            const std::uint32_t s = emb.particle(u).index;
            if (s >= cl.slot_head.size()) cl.slot_head.resize(static_cast<std::size_t>(s) + 1, kNone);
            const std::uint32_t occ = static_cast<std::uint32_t>(occBase + u);
            const std::uint32_t oldHead = cl.slot_head[s];
            cl.occ_slot[occ] = s;
            cl.occ_prev[occ] = kNone;
            cl.occ_next[occ] = oldHead;
            if (oldHead != kNone) cl.occ_prev[oldHead] = occ;
            cl.slot_head[s] = occ;
        }
        cl.embeddings.push_back(std::move(emb));
        cl.anchor_slots.push_back(anchor);
        if (cl.has_context_node && relKey != nullptr) {
            cl.entry_rel_keys.push_back(*relKey);
            cl.rel_key_to_entry.emplace(cl.entry_rel_keys.back(), eIdx);
        }
    }

    static void removeConnectedEntry(ConnectedPatternList& cl, std::uint32_t eIdx) {
        const std::size_t k = cl.k;
        const std::size_t occBase = static_cast<std::size_t>(eIdx) * k;
        // 1. Unlink all k occurrences of eIdx before touching `last`.
        for (std::size_t u = 0; u < k; ++u) {
            const std::uint32_t occ = static_cast<std::uint32_t>(occBase + u);
            const std::uint32_t s = cl.occ_slot[occ];
            const std::uint32_t p = cl.occ_prev[occ];
            const std::uint32_t n = cl.occ_next[occ];
            if (p != kNone) cl.occ_next[p] = n;
            else cl.slot_head[s] = n;
            if (n != kNone) cl.occ_prev[n] = p;
        }
        if (cl.has_context_node) {
            cl.rel_key_to_entry.erase(cl.entry_rel_keys[eIdx]);
        }
        // 2. Swap-remove `last` into `eIdx`.
        const std::uint32_t last = static_cast<std::uint32_t>(cl.embeddings.size() - 1);
        if (eIdx != last) {
            cl.embeddings[eIdx] = std::move(cl.embeddings[last]);
            cl.anchor_slots[eIdx] = cl.anchor_slots[last];
            if (cl.has_context_node) {
                cl.entry_rel_keys[eIdx] = std::move(cl.entry_rel_keys[last]);
                cl.rel_key_to_entry[cl.entry_rel_keys[eIdx]] = eIdx;
            }
            const std::size_t lastOccBase = static_cast<std::size_t>(last) * k;
            for (std::size_t u = 0; u < k; ++u) {
                const std::uint32_t oldOcc = static_cast<std::uint32_t>(lastOccBase + u);
                const std::uint32_t newOcc = static_cast<std::uint32_t>(occBase + u);
                const std::uint32_t s = cl.occ_slot[oldOcc];
                const std::uint32_t p = cl.occ_prev[oldOcc];
                const std::uint32_t n = cl.occ_next[oldOcc];
                cl.occ_slot[newOcc] = s;
                cl.occ_prev[newOcc] = p;
                cl.occ_next[newOcc] = n;
                if (p != kNone) cl.occ_next[p] = newOcc;
                else cl.slot_head[s] = newOcc;
                if (n != kNone) cl.occ_prev[n] = newOcc;
            }
        }
        cl.embeddings.pop_back();
        cl.anchor_slots.pop_back();
        if (cl.has_context_node) cl.entry_rel_keys.pop_back();
        cl.occ_slot.resize(cl.embeddings.size() * k);
        cl.occ_prev.resize(cl.embeddings.size() * k);
        cl.occ_next.resize(cl.embeddings.size() * k);
    }

    void syncConnectedList(ConnectedPatternList& cl,
                           const std::vector<std::uint32_t>& dirty,
                           std::uint32_t dirtyEpoch,
                           const GenericGraphState& state,
                           const GenericMatcher& matcher) {
        conn_seeds_.clear();
        // 1. Invalidate all embeddings touching any dirty slot.
        for (const std::uint32_t slot : dirty) {
            if (slot < cl.slot_head.size()) {
                while (cl.slot_head[slot] != kNone) {
                    const std::uint32_t occ = cl.slot_head[slot];
                    const std::uint32_t eIdx = occ / static_cast<std::uint32_t>(cl.k);
                    if (cl.has_context_node) {
                        const auto& emb = cl.embeddings[eIdx];
                        for (std::size_t u = 0; u < cl.k; ++u) {
                            if (u >= cl.rel_nodes.size() || cl.rel_nodes[u]) {
                                const std::uint32_t rSlot = emb.particle(u).index;
                                if (state.slotAlive(rSlot) && state.anySiteBoundAtSlot(rSlot)) {
                                    conn_seeds_.push_back(rSlot);
                                }
                            }
                        }
                    }
                    removeConnectedEntry(cl, eIdx);
                }
            }
            if (state.slotAlive(slot) && state.anySiteBoundAtSlot(slot)) {
                const TypeId t = state.typeAtSlot(slot);
                if (t < cl.has_type_mask.size() && cl.has_type_mask[t]) {
                    conn_seeds_.push_back(slot);
                }
            }
        }
        if (conn_seeds_.empty()) return;

        // 2. Bounded-radius BFS (radius = cl.diameter) + type-count prefilter.
        const std::size_t cap = state.capacity();
        if (conn_visit_stamp_.size() < cap) conn_visit_stamp_.resize(cap, 0);
        if (++conn_visit_epoch_ == 0) {
            std::fill(conn_visit_stamp_.begin(), conn_visit_stamp_.end(), 0);
            conn_visit_epoch_ = 1;
        }
        const std::uint32_t vEp = conn_visit_epoch_;
        conn_bfs_particles_.clear();
        conn_bfs_depths_.clear();
        for (const std::uint32_t s : conn_seeds_) {
            if (conn_visit_stamp_[s] == vEp) continue;
            conn_visit_stamp_[s] = vEp;
            conn_bfs_particles_.push_back(state.particleAtSlot(s));
            conn_bfs_depths_.push_back(0);
            const TypeId t = state.typeAtSlot(s);
            if (t < conn_type_counts_.size()) ++conn_type_counts_[t];
        }
        for (std::size_t head = 0; head < conn_bfs_particles_.size(); ++head) {
            const std::size_t d = conn_bfs_depths_[head];
            if (d >= cl.diameter) continue;
            const std::uint32_t curSlot = conn_bfs_particles_[head].index;
            const TypeId curType = state.typeAtSlot(curSlot);
            const std::size_t nSites = types_by_id_[curType]->sites.size();
            const std::size_t base = state.slotBase(curSlot);
            for (std::size_t s = 0; s < nSites; ++s) {
                const auto bi = state.bondAtOffset(base + s);
                if (!bi.particle.valid()) continue;
                const std::uint32_t nbSlot = bi.particle.index;
                if (conn_visit_stamp_[nbSlot] == vEp || !state.alive(bi.particle)) continue;
                conn_visit_stamp_[nbSlot] = vEp;
                conn_bfs_particles_.push_back(bi.particle);
                conn_bfs_depths_.push_back(d + 1);
                const TypeId nbType = state.typeAtSlot(nbSlot);
                if (nbType < conn_type_counts_.size()) ++conn_type_counts_[nbType];
            }
        }
        bool hasEnoughTypes = (conn_bfs_particles_.size() >= cl.k);
        if (hasEnoughTypes) {
            for (const auto& [reqT, reqCnt] : cl.required_type_counts) {
                if (conn_type_counts_[reqT] < reqCnt) {
                    hasEnoughTypes = false;
                    break;
                }
            }
        }
        for (const auto p : conn_bfs_particles_) {
            const TypeId t = state.typeAtSlot(p.index);
            if (t < conn_type_counts_.size()) conn_type_counts_[t] = 0;
        }
        if (!hasEnoughTypes) return;

        // 3. Local subgraph enumeration + exact insertion.
        if (cl.use_fast_tree) {
            matchConnectedFast(cl, dirtyEpoch, vEp, state);
            return;
        }
        auto found = matcher.enumerateInParticles(cl.pattern, state, conn_bfs_particles_);
        if (found.empty()) return;

        if (cl.has_context_node) {
            for (auto& emb : found) {
                buildRelKey(cl, emb, rel_key_scratch_);
                if (cl.rel_key_to_entry.find(rel_key_scratch_) == cl.rel_key_to_entry.end()) {
                    insertConnectedEntry(cl, std::move(emb), &rel_key_scratch_);
                }
            }
        } else if (cl.has_rel_dedup) {
            seen_local_rel_keys_.clear();
            for (auto& emb : found) {
                bool touchesDirty = false;
                for (const auto p : emb.particles()) {
                    if (p.index < dirty_slot_stamp_.size() && dirty_slot_stamp_[p.index] == dirtyEpoch) {
                        touchesDirty = true;
                        break;
                    }
                }
                if (!touchesDirty) continue;
                buildRelKey(cl, emb, rel_key_scratch_);
                if (seen_local_rel_keys_.insert(rel_key_scratch_).second) {
                    insertConnectedEntry(cl, std::move(emb), nullptr);
                }
            }
        } else {
            for (auto& emb : found) {
                bool touchesDirty = false;
                for (const auto p : emb.particles()) {
                    if (p.index < dirty_slot_stamp_.size() && dirty_slot_stamp_[p.index] == dirtyEpoch) {
                        touchesDirty = true;
                        break;
                    }
                }
                if (!touchesDirty) continue;
                insertConnectedEntry(cl, std::move(emb), nullptr);
            }
        }
    }

    // Zero-allocation precompiled spanning-tree matcher over conn_bfs_particles_.
    void matchConnectedFast(ConnectedPatternList& cl,
                            std::uint32_t dirtyEpoch,
                            std::uint32_t vEp,
                            const GenericGraphState& state) {
        const std::size_t k = cl.k;
        const std::size_t cap = state.capacity();
        if (conn_used_stamp_.size() < cap) conn_used_stamp_.resize(cap, 0);
        if (++conn_used_epoch_ == 0) {
            std::fill(conn_used_stamp_.begin(), conn_used_stamp_.end(), 0);
            conn_used_epoch_ = 1;
        }
        const std::uint32_t usedEp = conn_used_epoch_;
        if (cl.has_rel_dedup && !cl.has_context_node) seen_local_rel_keys_.clear();

        std::array<std::uint32_t, ConnectedPatternList::kMaxFastNodes> assignedSlots{};
        std::array<ParticleId, ConnectedPatternList::kMaxFastNodes> assignedPids{};
        std::array<std::array<std::uint16_t, ConnectedPatternList::kMaxFastSites>,
                   ConnectedPatternList::kMaxFastNodes> assignedSmaps{};

        auto emitMatch = [&]() {
            if (!cl.has_context_node) {
                bool touchesDirty = false;
                for (std::size_t d = 0; d < k; ++d) {
                    const std::uint32_t s = assignedSlots[d];
                    if (s < dirty_slot_stamp_.size() && dirty_slot_stamp_[s] == dirtyEpoch) {
                        touchesDirty = true;
                        break;
                    }
                }
                if (!touchesDirty) return;
            }
            if (cl.has_context_node || cl.has_rel_dedup) {
                rel_key_scratch_.clear();
                for (std::size_t u = 0; u < k; ++u) {
                    if (u < cl.rel_nodes.size() && !cl.rel_nodes[u]) continue;
                    rel_key_scratch_.push_back(assignedSlots[cl.pos_in_order[u]]);
                }
                rel_key_scratch_.push_back(0xFFFFFFFFu);
                if (cl.any_dup_node) {
                    for (std::size_t u = 0; u < cl.rel_sites.size() && u < k; ++u) {
                        if (u < cl.rel_nodes.size() && !cl.rel_nodes[u]) continue;
                        const std::uint8_t d = cl.pos_in_order[u];
                        const bool isDup = (cl.node_dup[u] != 0);
                        for (const auto rs : cl.rel_sites[u]) {
                            if (rs < cl.node_total_sites[u]) {
                                rel_key_scratch_.push_back(isDup ? assignedSmaps[d][rs] : rs);
                            }
                        }
                    }
                }
                if (cl.has_context_node) {
                    if (cl.rel_key_to_entry.find(rel_key_scratch_) != cl.rel_key_to_entry.end()) return;
                } else {
                    if (!seen_local_rel_keys_.insert(rel_key_scratch_).second) return;
                }
            }
            std::vector<ParticleId> parts(k);
            std::vector<TypeId> types(k);
            for (std::size_t u = 0; u < k; ++u) {
                parts[u] = assignedPids[cl.pos_in_order[u]];
                types[u] = cl.pattern.nodes[u].molecule_type;
            }
            if (cl.any_dup_node) {
                std::vector<std::vector<std::uint16_t>> smaps(k);
                for (std::size_t u = 0; u < k; ++u) {
                    const std::uint16_t ns = cl.node_total_sites[u];
                    smaps[u].resize(ns);
                    if (cl.node_dup[u] != 0) {
                        const std::uint8_t d = cl.pos_in_order[u];
                        std::copy_n(assignedSmaps[d].data(), ns, smaps[u].data());
                    } else {
                        std::iota(smaps[u].begin(), smaps[u].end(), static_cast<std::uint16_t>(0));
                    }
                }
                insertConnectedEntry(cl, Embedding(std::move(parts), std::move(types), std::move(smaps)),
                                     cl.has_context_node ? &rel_key_scratch_ : nullptr);
            } else {
                insertConnectedEntry(cl, Embedding(std::move(parts), std::move(types)),
                                     cl.has_context_node ? &rel_key_scratch_ : nullptr);
            }
        };

        auto checkBackEdges = [&](std::size_t depth, std::uint8_t u, std::size_t baseU) -> bool {
            const auto& bes = cl.back_edges[depth];
            if (bes.empty()) return true;
            const bool uDup = (cl.node_dup[u] != 0);
            for (const auto& be : bes) {
                const std::uint16_t csU = uDup ? assignedSmaps[depth][be.my_site] : be.my_site;
                const auto bi = state.bondAtOffset(baseU + csU);
                if (!bi.particle.valid() || bi.particle.index != assignedSlots[be.other_depth]) {
                    return false;
                }
                const std::uint8_t otherU = cl.order[be.other_depth];
                const std::uint16_t csOther = (cl.node_dup[otherU] != 0)
                    ? assignedSmaps[be.other_depth][be.other_site] : be.other_site;
                if (bi.site != csOther) return false;
            }
            return true;
        };

        struct DfsRunner {
            ConnectedPatternList& cl;
            const GenericGraphState& state;
            std::uint32_t vEp;
            std::uint32_t usedEp;
            std::vector<std::uint32_t>& visitStamp;
            std::vector<std::uint32_t>& usedStamp;
            std::array<std::uint32_t, ConnectedPatternList::kMaxFastNodes>& assignedSlots;
            std::array<ParticleId, ConnectedPatternList::kMaxFastNodes>& assignedPids;
            std::array<std::array<std::uint16_t, ConnectedPatternList::kMaxFastSites>,
                       ConnectedPatternList::kMaxFastNodes>& assignedSmaps;
            decltype(emitMatch)& emit;
            decltype(checkBackEdges)& checkBack;

            void assignDupSites(std::size_t depth, std::uint8_t u, std::size_t baseU,
                                std::size_t mIdx, std::uint16_t fixedPatSite, std::uint16_t usedMask) const {
                const auto& spec = cl.node_specs[u];
                if (mIdx == spec.mentioned.size()) {
                    if (checkBack(depth, u, baseU)) {
                        run(depth + 1);
                    }
                    return;
                }
                const std::uint16_t ps = spec.mentioned[mIdx];
                if (ps == fixedPatSite) {
                    assignDupSites(depth, u, baseU, mIdx + 1, fixedPatSite, usedMask);
                    return;
                }
                const auto& node = cl.pattern.nodes[u];
                for (const std::uint16_t cs : spec.same_name_sites[ps]) {
                    if (usedMask & static_cast<std::uint16_t>(1u << cs)) continue;
                    if (!concreteSiteSatisfiesAtOffset(node, spec, ps, cs, baseU, state)) continue;
                    assignedSmaps[depth][ps] = cs;
                    assignDupSites(depth, u, baseU, mIdx + 1, fixedPatSite,
                                   static_cast<std::uint16_t>(usedMask | static_cast<std::uint16_t>(1u << cs)));
                }
            }

            void run(std::size_t depth) const {
                if (depth == cl.k) {
                    emit();
                    return;
                }
                const std::uint8_t u = cl.order[depth];
                const auto& node = cl.pattern.nodes[u];
                const std::uint8_t pDepth = cl.parent_depth[depth];
                const std::uint8_t pU = cl.order[pDepth];
                const std::uint16_t pPatSite = cl.parent_site[depth];
                const std::uint16_t concPSite = (cl.node_dup[pU] != 0)
                    ? assignedSmaps[pDepth][pPatSite] : pPatSite;
                const auto bi = state.bondAtOffset(state.slotBase(assignedSlots[pDepth]) + concPSite);
                if (!bi.particle.valid()) return;
                const std::uint32_t cSlot = bi.particle.index;
                if (cSlot >= visitStamp.size() || visitStamp[cSlot] != vEp) return;
                if (usedStamp[cSlot] == usedEp) return;
                if (state.typeAtSlot(cSlot) != node.molecule_type) return;

                const std::uint16_t cPatSite = cl.child_site[depth];
                const std::size_t baseU = state.slotBase(cSlot);
                if (cl.node_dup[u] == 0) {
                    if (bi.site != cPatSite) return;
                    if (!nodeMatchesSlotKnownType(node, cSlot, state)) return;
                    assignedSlots[depth] = cSlot;
                    assignedPids[depth] = bi.particle;
                    usedStamp[cSlot] = usedEp;
                    if (checkBack(depth, u, baseU)) {
                        run(depth + 1);
                    }
                    usedStamp[cSlot] = 0;
                } else {
                    if (node.compartment.has_value() && state.compartmentAtSlot(cSlot) != *node.compartment) {
                        return;
                    }
                    if (bi.site >= ConnectedPatternList::kMaxFastSites ||
                        (cl.same_name_masks[u][cPatSite] & static_cast<std::uint16_t>(1u << bi.site)) == 0) {
                        return;
                    }
                    if (!concreteSiteSatisfiesAtOffset(node, cl.node_specs[u], cPatSite, bi.site, baseU, state)) {
                        return;
                    }
                    const std::uint16_t ns = cl.node_total_sites[u];
                    for (std::uint16_t s = 0; s < ns; ++s) assignedSmaps[depth][s] = s;
                    assignedSmaps[depth][cPatSite] = bi.site;
                    assignedSlots[depth] = cSlot;
                    assignedPids[depth] = bi.particle;
                    usedStamp[cSlot] = usedEp;
                    assignDupSites(depth, u, baseU, 0, cPatSite, static_cast<std::uint16_t>(1u << bi.site));
                    usedStamp[cSlot] = 0;
                }
            }
        };

        DfsRunner runner{cl, state, vEp, usedEp, conn_visit_stamp_, conn_used_stamp_,
                         assignedSlots, assignedPids, assignedSmaps, emitMatch, checkBackEdges};
        const std::uint8_t rootU = cl.order[0];
        const auto& rootNode = cl.pattern.nodes[rootU];
        const TypeId rootType = rootNode.molecule_type;
        const bool rootDup = (cl.node_dup[rootU] != 0);
        for (const auto p : conn_bfs_particles_) {
            const std::uint32_t s = p.index;
            if (state.typeAtSlot(s) != rootType) continue;
            const std::size_t baseR = state.slotBase(s);
            if (!rootDup) {
                if (!nodeMatchesSlotKnownType(rootNode, s, state)) continue;
                assignedSlots[0] = s;
                assignedPids[0] = p;
                conn_used_stamp_[s] = usedEp;
                if (checkBackEdges(0, rootU, baseR)) {
                    runner.run(1);
                }
                conn_used_stamp_[s] = 0;
            } else {
                if (rootNode.compartment.has_value() && state.compartmentAtSlot(s) != *rootNode.compartment) {
                    continue;
                }
                const std::uint16_t ns = cl.node_total_sites[rootU];
                for (std::uint16_t si = 0; si < ns; ++si) assignedSmaps[0][si] = si;
                assignedSlots[0] = s;
                assignedPids[0] = p;
                conn_used_stamp_[s] = usedEp;
                runner.assignDupSites(0, rootU, baseR, 0, 0xFFFFu, 0);
                conn_used_stamp_[s] = 0;
            }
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
    std::vector<ConnectedPatternList> connected_lists_;
    std::vector<std::vector<std::uint32_t>> single_by_type_;
    std::vector<std::vector<std::uint32_t>> bond_a_by_type_;
    std::vector<std::vector<std::uint32_t>> bond_b_by_type_;
    std::vector<std::vector<std::uint32_t>> connected_by_type_;
    mutable std::vector<std::uint16_t> seen_rel_scratch_;

    // Hoisted scratch for ConnectedPatternList sync.
    std::vector<std::uint32_t> dirty_slot_stamp_;
    std::uint32_t dirty_slot_epoch_{0};
    std::vector<std::uint32_t> conn_list_stamp_;
    std::uint32_t conn_list_epoch_{0};
    std::vector<std::uint32_t> touched_conn_lists_;
    std::vector<std::uint32_t> conn_seeds_;
    std::vector<std::uint32_t> conn_visit_stamp_;
    std::uint32_t conn_visit_epoch_{0};
    std::vector<std::uint32_t> conn_used_stamp_;
    std::uint32_t conn_used_epoch_{0};
    std::vector<ParticleId> conn_bfs_particles_;
    std::vector<std::size_t> conn_bfs_depths_;
    std::vector<std::uint32_t> conn_type_counts_;
    std::vector<std::uint32_t> rel_key_scratch_;
    std::unordered_set<std::vector<std::uint32_t>, RelKeyHash> seen_local_rel_keys_;
};

} // namespace nfnext
