#pragma once

#include "nfnext/nfir.hpp"
#include "nfnext/types.hpp"

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace nfnext {

struct SiteBond {
    ParticleId particle{};
    std::uint16_t site{0};
};

// Generic compact graph state for non-lattice models. Slots are fixed-width by
// the maximum site count in the compiled model, giving direct array indexing
// without per-Molecule site allocations.
class GenericGraphState {
public:
    explicit GenericGraphState(const ModelIR& model);
    GenericGraphState(const ModelIR& model, const GenericGraphState& previous);

    ParticleId create(TypeId type, CompartmentId comp = 0);
    void destroy(ParticleId id);
    bool alive(ParticleId id) const noexcept {
        return id.index < alive_.size() && alive_[id.index] != 0 && generations_[id.index] == id.generation;
    }

    TypeId type(ParticleId id) const;
    CompartmentId compartment(ParticleId id) const;
    void setCompartment(ParticleId id, CompartmentId comp);
    std::int32_t siteState(ParticleId id, std::uint16_t site) const;
    void setSiteState(ParticleId id, std::uint16_t site, std::int32_t state);
    bool bound(ParticleId id, std::uint16_t site) const;
    SiteBond bond(ParticleId id, std::uint16_t site) const;
    void bind(ParticleId a, std::uint16_t sa, ParticleId b, std::uint16_t sb);
    void unbind(ParticleId a, std::uint16_t sa);

    std::vector<ParticleId> liveParticles() const;
    const std::vector<std::uint32_t>& liveSlotsOfType(TypeId type) const;
    ParticleId particleAtSlot(std::uint32_t slot) const noexcept {
        return ParticleId{slot, generations_[slot]};
    }
    // Fast unchecked slot-indexed accessors for callers holding validated live slots.
    TypeId typeAtSlot(std::uint32_t slot) const noexcept { return types_[slot]; }
    CompartmentId compartmentAtSlot(std::uint32_t slot) const noexcept {
        return slot < compartments_.size() ? compartments_[slot] : 0;
    }
    std::size_t slotBase(std::uint32_t slot) const noexcept {
        return static_cast<std::size_t>(slot) * stride_;
    }
    std::int32_t siteStateAtOffset(std::size_t off) const noexcept { return site_states_[off]; }
    bool boundAtOffset(std::size_t off) const noexcept { return bond_particles_[off].valid(); }
    SiteBond bondAtOffset(std::size_t off) const noexcept {
        return SiteBond{bond_particles_[off], bond_sites_[off]};
    }
    std::int32_t siteStateAtSlot(std::uint32_t slot, std::uint16_t site) const noexcept {
        return site_states_[static_cast<std::size_t>(slot) * stride_ + site];
    }
    bool boundAtSlot(std::uint32_t slot, std::uint16_t site) const noexcept {
        return bond_particles_[static_cast<std::size_t>(slot) * stride_ + site].valid();
    }
    SiteBond bondAtSlot(std::uint32_t slot, std::uint16_t site) const noexcept {
        const auto o = static_cast<std::size_t>(slot) * stride_ + site;
        return SiteBond{bond_particles_[o], bond_sites_[o]};
    }
    bool anySiteBoundAtSlot(std::uint32_t slot) const noexcept {
        return bound_site_counts_[slot] != 0;
    }
    std::uint16_t boundSiteCountAtSlot(std::uint32_t slot) const noexcept {
        return bound_site_counts_[slot];
    }
    std::uint32_t complexIdAtSlot(std::uint32_t slot) const {
        if (bound_site_counts_[slot] == 0) return slot;
        if (slot < complex_id_version_.size() &&
            complex_id_version_[slot] == topology_version_) {
            return complex_id_cache_[slot];
        }
        return complexId(particleAtSlot(slot));
    }
    bool anySiteBound(ParticleId id) const noexcept {
        return alive(id) && bound_site_counts_[id.index] != 0;
    }
    std::uint16_t boundSiteCount(ParticleId id) const noexcept {
        return alive(id) ? bound_site_counts_[id.index] : 0;
    }
    bool sameComplex(ParticleId a, ParticleId b) const;
    bool stillConnectedWithoutBond(ParticleId a, std::uint16_t sa,
                                   ParticleId b, std::uint16_t sb) const;
    bool hasCycleInCurrentState() const;
    std::uint32_t complexId(ParticleId id) const;
    void complexMembers(ParticleId root, std::vector<ParticleId>& out) const;
    std::string snapshot() const;
    std::string canonicalState() const;

    bool matchesLocal(ParticleId id, const std::vector<PredicateIR>& predicates) const;
    std::vector<FamilyId> affectedFamilies(TypeId type, std::uint16_t site,
                                           PredicateKind kind, std::int32_t value) const;

    std::size_t liveCount() const noexcept { return live_count_; }
    std::size_t capacity() const noexcept { return types_.size(); }
    std::uint16_t stride() const noexcept { return stride_; }
    const ModelIR& model() const noexcept { return *model_; }

private:
    std::size_t offset(ParticleId id, std::uint16_t site) const;
    void require(ParticleId id) const;
    void requireSite(ParticleId id, std::uint16_t site) const;
    std::uint16_t typeSiteCount(TypeId type) const;
    std::uint32_t nextBfsEpoch() const;

    const ModelIR* model_;
    std::uint16_t stride_{0};
    std::vector<std::uint16_t> type_site_counts_;
    std::vector<TypeId> types_;
    std::vector<std::uint32_t> generations_;
    std::vector<std::uint8_t> alive_;
    std::vector<std::uint16_t> bound_site_counts_;
    std::vector<std::uint32_t> free_;
    std::vector<std::int32_t> site_states_;
    std::vector<ParticleId> bond_particles_;
    std::vector<std::uint16_t> bond_sites_;
    std::vector<CompartmentId> compartments_;
    std::vector<std::vector<std::uint32_t>> slots_by_type_;
    std::vector<std::uint32_t> type_slot_pos_;
    mutable std::vector<std::uint32_t> bfs_stamp_;
    mutable std::uint32_t bfs_epoch_{0};
    mutable std::vector<ParticleId> bfs_queue_;
    std::uint64_t topology_version_{1};
    mutable std::vector<std::uint32_t> complex_id_cache_;
    mutable std::vector<std::uint64_t> complex_id_version_;
    std::size_t live_count_{0};
};

} // namespace nfnext
