#include "nfnext/generic_state.hpp"

#include <algorithm>
#include <queue>
#include <sstream>
#include <unordered_map>

namespace nfnext {

GenericGraphState::GenericGraphState(const ModelIR& model) : model_(&model) {
    TypeId max_id = 0;
    for (const auto& mt : model.molecule_types) max_id = std::max(max_id, mt.id);
    type_site_counts_.assign(static_cast<std::size_t>(max_id) + 1, 0);
    slots_by_type_.resize(static_cast<std::size_t>(max_id) + 1);
    for (const auto& mt : model.molecule_types) {
        if (mt.sites.size() > 65535) throw std::invalid_argument("too many sites for compact graph backend");
        type_site_counts_[mt.id] = static_cast<std::uint16_t>(mt.sites.size());
        stride_ = std::max(stride_, static_cast<std::uint16_t>(mt.sites.size()));
    }
    if (stride_ == 0) stride_ = 1;
}

std::uint16_t GenericGraphState::typeSiteCount(TypeId type) const {
    if (type >= type_site_counts_.size()) throw std::out_of_range("unknown molecule type");
    return type_site_counts_[type];
}

GenericGraphState::GenericGraphState(const ModelIR& model, const GenericGraphState& previous)
    : GenericGraphState(previous) {
    const auto& old = previous.model();
    if (old.molecule_types.size() != model.molecule_types.size() ||
        old.compartments.size() != model.compartments.size()) {
        throw std::invalid_argument("NFnext continuation requires the same model topology");
    }
    for (std::size_t i = 0; i < model.molecule_types.size(); ++i) {
        const auto& a = old.molecule_types[i];
        const auto& b = model.molecule_types[i];
        if (a.id != b.id || a.name != b.name || a.is_population != b.is_population ||
            a.sites.size() != b.sites.size()) {
            throw std::invalid_argument("NFnext continuation requires the same molecule types");
        }
        for (std::size_t j = 0; j < a.sites.size(); ++j) {
            if (a.sites[j].name != b.sites[j].name || a.sites[j].states != b.sites[j].states) {
                throw std::invalid_argument("NFnext continuation requires the same site layout");
            }
        }
    }
    for (std::size_t i = 0; i < model.compartments.size(); ++i) {
        const auto& a = old.compartments[i];
        const auto& b = model.compartments[i];
        if (a.id != b.id || a.name != b.name || a.parent != b.parent || a.dimensions != b.dimensions) {
            throw std::invalid_argument("NFnext continuation requires the same compartment layout");
        }
    }
    model_ = &model;
    dirty_tracking_ = false;
    dirty_slots_.clear();
}

ParticleId GenericGraphState::create(TypeId type, CompartmentId comp) {
    const auto sites = typeSiteCount(type);
    std::uint32_t slot;
    if (!free_.empty()) {
        slot = free_.back(); free_.pop_back(); alive_[slot] = 1; types_[slot] = type;
        bound_site_counts_[slot] = 0;
        complex_id_[slot] = slot;
        if (slot >= compartments_.size()) compartments_.resize(slot + 1, 0);
        compartments_[slot] = comp;
    } else {
        slot = static_cast<std::uint32_t>(types_.size());
        types_.push_back(type); generations_.push_back(1); alive_.push_back(1);
        bound_site_counts_.push_back(0);
        complex_id_.push_back(slot);
        compartments_.push_back(comp);
        type_slot_pos_.push_back(0);
        site_states_.resize((static_cast<std::size_t>(slot) + 1) * stride_, 0);
        bond_particles_.resize((static_cast<std::size_t>(slot) + 1) * stride_);
        bond_sites_.resize((static_cast<std::size_t>(slot) + 1) * stride_, 0);
    }
    auto& typeSlots = slots_by_type_[type];
    type_slot_pos_[slot] = static_cast<std::uint32_t>(typeSlots.size());
    typeSlots.push_back(slot);
    const ParticleId id{slot, generations_[slot]};
    for (std::uint16_t s = 0; s < stride_; ++s) {
        const auto o = static_cast<std::size_t>(slot) * stride_ + s;
        site_states_[o] = 0; bond_particles_[o] = {}; bond_sites_[o] = 0;
    }
    (void)sites;
    ++live_count_;
    markSlotDirty(slot);
    return id;
}

void GenericGraphState::require(ParticleId id) const {
    if (!alive(id)) throw std::out_of_range("stale or invalid ParticleId");
}

void GenericGraphState::requireSite(ParticleId id, std::uint16_t site) const {
    require(id);
    if (site >= typeSiteCount(types_[id.index])) throw std::out_of_range("invalid molecule site");
}

std::size_t GenericGraphState::offset(ParticleId id, std::uint16_t site) const {
    requireSite(id, site);
    return static_cast<std::size_t>(id.index) * stride_ + site;
}

void GenericGraphState::destroy(ParticleId id) {
    require(id);
    const TypeId oldType = types_[id.index];
    if (bound_site_counts_[id.index] != 0) {
        const auto count = typeSiteCount(oldType);
        for (std::uint16_t s = 0; s < count; ++s) {
            if (boundAtSlot(id.index, s)) unbind(id, s);
        }
    }
    auto& typeSlots = slots_by_type_[oldType];
    const std::uint32_t pos = type_slot_pos_[id.index];
    const std::uint32_t backSlot = typeSlots.back();
    typeSlots[pos] = backSlot;
    type_slot_pos_[backSlot] = pos;
    typeSlots.pop_back();
    if (id.index < compartments_.size()) compartments_[id.index] = 0;
    alive_[id.index] = 0; ++generations_[id.index]; free_.push_back(id.index); --live_count_;
    markSlotDirty(id.index);
}

TypeId GenericGraphState::type(ParticleId id) const { require(id); return types_[id.index]; }
CompartmentId GenericGraphState::compartment(ParticleId id) const {
    require(id);
    return id.index < compartments_.size() ? compartments_[id.index] : 0;
}
void GenericGraphState::setCompartment(ParticleId id, CompartmentId comp) {
    require(id);
    if (id.index >= compartments_.size()) compartments_.resize(id.index + 1, 0);
    compartments_[id.index] = comp;
    markSlotDirty(id.index);
}
std::int32_t GenericGraphState::siteState(ParticleId id, std::uint16_t site) const { return site_states_[offset(id, site)]; }
void GenericGraphState::setSiteState(ParticleId id, std::uint16_t site, std::int32_t state) {
    site_states_[offset(id, site)] = state;
    markSlotDirty(id.index);
}
bool GenericGraphState::bound(ParticleId id, std::uint16_t site) const { return bond_particles_[offset(id, site)].valid(); }

SiteBond GenericGraphState::bond(ParticleId id, std::uint16_t site) const {
    const auto o = offset(id, site);
    return SiteBond{bond_particles_[o], bond_sites_[o]};
}

void GenericGraphState::relabelComponentFrom(ParticleId start, std::uint32_t newCid) {
    if (complex_id_[start.index] == newCid) return;
    bfs_queue_.clear();
    bfs_queue_.push_back(start);
    complex_id_[start.index] = newCid;
    for (std::size_t head = 0; head < bfs_queue_.size(); ++head) {
        const auto current = bfs_queue_[head];
        const auto count = type_site_counts_[types_[current.index]];
        const auto base = static_cast<std::size_t>(current.index) * stride_;
        for (std::uint16_t site = 0; site < count; ++site) {
            const auto partner = bond_particles_[base + site];
            if (!alive(partner) || complex_id_[partner.index] == newCid) continue;
            complex_id_[partner.index] = newCid;
            bfs_queue_.push_back(partner);
        }
    }
}

std::uint32_t GenericGraphState::recomputeComponentMin(ParticleId start, ParticleId* checkTarget, bool* reachedTarget) {
    if (reachedTarget != nullptr) *reachedTarget = false;
    const auto epoch = nextBfsEpoch();
    bfs_queue_.clear();
    bfs_queue_.push_back(start);
    bfs_stamp_[start.index] = epoch;
    std::uint32_t minimum = start.index;
    for (std::size_t head = 0; head < bfs_queue_.size(); ++head) {
        const auto current = bfs_queue_[head];
        if (current.index < minimum) minimum = current.index;
        const auto count = type_site_counts_[types_[current.index]];
        const auto base = static_cast<std::size_t>(current.index) * stride_;
        for (std::uint16_t site = 0; site < count; ++site) {
            const auto partner = bond_particles_[base + site];
            if (!alive(partner) || bfs_stamp_[partner.index] == epoch) continue;
            if (checkTarget != nullptr && partner == *checkTarget) {
                if (reachedTarget != nullptr) *reachedTarget = true;
                return complex_id_[start.index];
            }
            bfs_stamp_[partner.index] = epoch;
            bfs_queue_.push_back(partner);
        }
    }
    for (const auto p : bfs_queue_) {
        complex_id_[p.index] = minimum;
    }
    return minimum;
}

void GenericGraphState::bind(ParticleId a, std::uint16_t sa, ParticleId b, std::uint16_t sb) {
    const auto oa = offset(a, sa), ob = offset(b, sb);
    if (bond_particles_[oa].valid() || bond_particles_[ob].valid()) throw std::invalid_argument("site already bound");
    const std::uint32_t cidA = complex_id_[a.index];
    const std::uint32_t cidB = complex_id_[b.index];
    const bool wasBoundA = (bound_site_counts_[a.index] != 0);
    const bool wasBoundB = (bound_site_counts_[b.index] != 0);
    bond_particles_[oa] = b; bond_sites_[oa] = sb;
    bond_particles_[ob] = a; bond_sites_[ob] = sa;
    ++bound_site_counts_[a.index];
    ++bound_site_counts_[b.index];
    if (cidA == cidB) {
        ++cyclomatic_number_;
    } else if (!wasBoundA && !wasBoundB) {
        const std::uint32_t minCid = std::min(cidA, cidB);
        complex_id_[a.index] = minCid;
        complex_id_[b.index] = minCid;
    } else if (!wasBoundA && cidB < cidA) {
        complex_id_[a.index] = cidB;
    } else if (!wasBoundB && cidA < cidB) {
        complex_id_[b.index] = cidA;
    } else if (cidA < cidB) {
        relabelComponentFrom(b, cidA);
    } else {
        relabelComponentFrom(a, cidB);
    }
    markSlotDirty(a.index);
    markSlotDirty(b.index);
}

void GenericGraphState::unbind(ParticleId a, std::uint16_t sa) {
    const auto oa = offset(a, sa);
    if (!bond_particles_[oa].valid()) return;
    const ParticleId b = bond_particles_[oa]; const std::uint16_t sb = bond_sites_[oa];
    const std::uint32_t oldCid = complex_id_[a.index];
    bond_particles_[oa] = {}; bond_sites_[oa] = 0;
    if (bound_site_counts_[a.index] > 0) --bound_site_counts_[a.index];
    markSlotDirty(a.index);
    bool bCleared = false;
    if (alive(b) && sb < typeSiteCount(types_[b.index])) {
        const auto ob = static_cast<std::size_t>(b.index) * stride_ + sb;
        if (bond_particles_[ob] == a) {
            bond_particles_[ob] = {}; bond_sites_[ob] = 0;
            if (bound_site_counts_[b.index] > 0) --bound_site_counts_[b.index];
            markSlotDirty(b.index);
            bCleared = true;
        }
    }
    if (a == b) {
        if (cyclomatic_number_ > 0) --cyclomatic_number_;
        return;
    }
    if (!bCleared) {
        recomputeComponentMin(a);
        return;
    }
    const bool boundA = (bound_site_counts_[a.index] != 0);
    const bool boundB = (bound_site_counts_[b.index] != 0);
    if (!boundA && !boundB) {
        complex_id_[a.index] = a.index;
        complex_id_[b.index] = b.index;
    } else if (!boundA) {
        complex_id_[a.index] = a.index;
        if (a.index == oldCid) {
            recomputeComponentMin(b);
        }
    } else if (!boundB) {
        complex_id_[b.index] = b.index;
        if (b.index == oldCid) {
            recomputeComponentMin(a);
        }
    } else {
        ParticleId targetB = b;
        bool reachedB = false;
        const std::uint32_t minA = recomputeComponentMin(a, &targetB, &reachedB);
        if (reachedB) {
            if (cyclomatic_number_ > 0) --cyclomatic_number_;
        } else if (minA == oldCid) {
            recomputeComponentMin(b);
        }
    }
}

std::vector<ParticleId> GenericGraphState::liveParticles() const {
    std::vector<ParticleId> particles;
    particles.reserve(live_count_);
    for (std::size_t index = 0; index < alive_.size(); ++index)
        if (alive_[index] != 0) particles.push_back({static_cast<std::uint32_t>(index), generations_[index]});
    return particles;
}

const std::vector<std::uint32_t>& GenericGraphState::liveSlotsOfType(TypeId type) const {
    static const std::vector<std::uint32_t> empty;
    if (type >= slots_by_type_.size()) return empty;
    return slots_by_type_[type];
}

std::uint32_t GenericGraphState::nextBfsEpoch() const {
    if (bfs_stamp_.size() < types_.size()) bfs_stamp_.resize(types_.size(), 0);
    if (++bfs_epoch_ == 0) {
        std::fill(bfs_stamp_.begin(), bfs_stamp_.end(), 0);
        bfs_epoch_ = 1;
    }
    return bfs_epoch_;
}

bool GenericGraphState::sameComplex(ParticleId a, ParticleId b) const {
    require(a);
    require(b);
    return complex_id_[a.index] == complex_id_[b.index];
}

bool GenericGraphState::stillConnectedWithoutBond(ParticleId a, std::uint16_t sa,
                                                  ParticleId b, std::uint16_t sb) const {
    require(a);
    require(b);
    if (a == b) return true;
    if (cyclomatic_number_ == 0 || bound_site_counts_[a.index] <= 1 || bound_site_counts_[b.index] <= 1) {
        return false;
    }
    const auto epoch = nextBfsEpoch();
    bfs_queue_.clear();
    bfs_queue_.push_back(a);
    bfs_stamp_[a.index] = epoch;
    for (std::size_t head = 0; head < bfs_queue_.size(); ++head) {
        const auto current = bfs_queue_[head];
        const auto count = type_site_counts_[types_[current.index]];
        const auto base = static_cast<std::size_t>(current.index) * stride_;
        for (std::uint16_t site = 0; site < count; ++site) {
            if ((current == a && site == sa) || (current == b && site == sb)) continue;
            const auto partner = bond_particles_[base + site];
            if (!alive(partner) || bfs_stamp_[partner.index] == epoch) continue;
            if (partner == b) return true;
            bfs_stamp_[partner.index] = epoch;
            bfs_queue_.push_back(partner);
        }
    }
    return false;
}

bool GenericGraphState::hasCycleInCurrentState() const {
    return cyclomatic_number_ > 0;
}

std::uint32_t GenericGraphState::complexId(ParticleId id) const {
    require(id);
    return complex_id_[id.index];
}

void GenericGraphState::complexMembers(ParticleId root, std::vector<ParticleId>& out) const {
    require(root);
    out.clear();
    out.push_back(root);
    if (!anySiteBound(root)) return;
    const auto epoch = nextBfsEpoch();
    bfs_stamp_[root.index] = epoch;
    for (std::size_t head = 0; head < out.size(); ++head) {
        const auto current = out[head];
        const auto count = type_site_counts_[types_[current.index]];
        const auto base = static_cast<std::size_t>(current.index) * stride_;
        for (std::uint16_t site = 0; site < count; ++site) {
            const auto partner = bond_particles_[base + site];
            if (!alive(partner) || bfs_stamp_[partner.index] == epoch) continue;
            bfs_stamp_[partner.index] = epoch;
            out.push_back(partner);
        }
    }
}

std::string GenericGraphState::snapshot() const {
    std::ostringstream out;
    out << stride_ << ':' << live_count_ << ':' << types_.size() << ';';
    for (std::size_t i = 0; i < types_.size(); ++i) {
        out << types_[i] << ':' << generations_[i] << ':' << static_cast<unsigned>(alive_[i]) << ';';
        for (std::uint16_t site = 0; site < stride_; ++site) {
            const auto offset = i * stride_ + site;
            out << site_states_[offset] << ':' << bond_particles_[offset].index << ':'
                << bond_particles_[offset].generation << ':' << bond_sites_[offset] << ';';
        }
    }
    out << "free:" << free_.size() << ':';
    for (const auto slot : free_) out << slot << ',';
    return out.str();
}

std::string GenericGraphState::canonicalState() const {
    auto particles = liveParticles();
    std::sort(particles.begin(), particles.end(), [this](ParticleId a, ParticleId b) {
        if (type(a) != type(b)) return type(a) < type(b);
        if (a.index != b.index) return a.index < b.index;
        return a.generation < b.generation;
    });
    std::unordered_map<std::uint64_t, std::size_t> positions;
    for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto key = (static_cast<std::uint64_t>(particles[i].index) << 32) |
                         particles[i].generation;
        positions.emplace(key, i);
    }
    std::ostringstream out;
    for (const auto particle : particles) {
        out << type(particle) << '[';
        const auto count = typeSiteCount(type(particle));
        for (std::uint16_t site = 0; site < count; ++site) {
            if (site != 0) out << ',';
            out << siteState(particle, site) << '/';
            const auto bond_info = bond(particle, site);
            if (!bond_info.particle.valid()) {
                out << '-';
            } else {
                const auto key = (static_cast<std::uint64_t>(bond_info.particle.index) << 32) |
                                 bond_info.particle.generation;
                const auto found = positions.find(key);
                out << (found == positions.end() ? std::numeric_limits<std::size_t>::max() : found->second)
                    << '.' << bond_info.site;
            }
        }
        out << "]";
    }
    return out.str();
}

bool GenericGraphState::matchesLocal(ParticleId id, const std::vector<PredicateIR>& predicates) const {
    require(id);
    for (const auto& p : predicates) {
        if (p.molecule_type != type(id)) return false;
        switch (p.kind) {
            case PredicateKind::SiteStateEq:
                if (siteState(id, p.site) != p.value) return false;
                break;
            case PredicateKind::SiteBound:
                if (!bound(id, p.site)) return false;
                break;
            case PredicateKind::SiteFree:
                if (bound(id, p.site)) return false;
                break;
            default:
                return false; // non-local/topological predicate needs a specialized matcher
        }
    }
    return true;
}

std::vector<FamilyId> GenericGraphState::affectedFamilies(TypeId type, std::uint16_t site,
                                                           PredicateKind kind, std::int32_t value) const {
    const auto it = model_->dependencies.feature_to_families.find(encodeFeature(type, site, kind, value));
    return it == model_->dependencies.feature_to_families.end() ? std::vector<FamilyId>{} : it->second;
}

} // namespace nfnext
