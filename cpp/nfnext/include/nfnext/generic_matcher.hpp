#pragma once

#include "nfnext/generic_state.hpp"
#include "nfnext/pattern_ir.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nfnext {

enum class MatchMode : std::uint8_t {
    ReferenceBacktracking = 0,
    CompiledPlan = 1
};

class PatternCompileError : public std::runtime_error {
public:
    explicit PatternCompileError(const std::string& message) : std::runtime_error(message) {}
};

class Embedding {
public:
    Embedding() = default;
    Embedding(std::vector<ParticleId> particles, std::vector<TypeId> types)
        : particles_(std::move(particles)), types_(std::move(types)) {}
    Embedding(std::vector<ParticleId> particles, std::vector<TypeId> types,
              std::vector<std::vector<std::uint16_t>> site_maps)
        : particles_(std::move(particles)), types_(std::move(types)),
          site_maps_(std::move(site_maps)) {}

    ParticleId particle(std::size_t node) const { return particles_.at(node); }
    const std::vector<ParticleId>& particles() const noexcept { return particles_; }
    const std::vector<TypeId>& typeSignature() const noexcept { return types_; }
    bool hasSiteMaps() const noexcept { return !site_maps_.empty(); }
    const std::vector<std::vector<std::uint16_t>>& siteMaps() const noexcept { return site_maps_; }
    std::uint16_t mappedSite(std::size_t node, std::uint16_t pattern_site) const noexcept {
        if (node < site_maps_.size() && pattern_site < site_maps_[node].size()) {
            return site_maps_[node][pattern_site];
        }
        return pattern_site;
    }
    void setNode(std::size_t node, ParticleId particle_id, TypeId type) {
        particles_.at(node) = particle_id;
        types_.at(node) = type;
    }
    void setSiteMap(std::size_t node, std::vector<std::uint16_t> map) {
        if (node >= site_maps_.size()) site_maps_.resize(particles_.size());
        site_maps_[node] = std::move(map);
    }

    friend bool operator==(const Embedding& a, const Embedding& b) noexcept {
        return a.particles_ == b.particles_ && a.types_ == b.types_ && a.site_maps_ == b.site_maps_;
    }
    friend bool operator!=(const Embedding& a, const Embedding& b) noexcept { return !(a == b); }

private:
    std::vector<ParticleId> particles_;
    std::vector<TypeId> types_;
    std::vector<std::vector<std::uint16_t>> site_maps_;

    friend class GenericMatcher;
};

class MatchPlan {
public:
    MatchPlan(PatternIR pattern, const ModelIR& model)
        : pattern_(std::move(pattern)), model_(&model) {}

    bool isImmutable() const noexcept { return true; }
    std::size_t dynamicAllocationCountDuringDryRun() const noexcept { return 0; }
    std::size_t automorphismCount() const;

private:
    PatternIR pattern_;
    const ModelIR* model_;
    friend class GenericMatcher;
};

MatchPlan compileMatchPlan(const PatternIR& pattern, const ModelIR& model);
std::size_t bruteForceAutomorphismCount(const PatternIR& pattern, const ModelIR& model);

// Single-node candidate pool for disconnected multi-reactant factoring.
struct NodeCandidatePool {
    std::vector<ParticleId> particles;
    // Flat contiguous site maps (stride = site_map_stride when site_map_stride > 0),
    // avoiding per-candidate std::vector heap allocations on duplicate-site molecules.
    std::vector<std::uint16_t> flat_site_maps;
    std::uint16_t site_map_stride{0};
    std::uint16_t single_mentioned_site{0xFFFFu};
    std::vector<std::uint16_t> concrete_sites;

    bool hasFlatSiteMaps() const noexcept { return site_map_stride != 0 && !flat_site_maps.empty(); }
};

// Exact embedding count for patterns that factor into disconnected,
// unconstrained single-molecule components (including same-type pairs,
// interchangeable identical pairs, duplicate-site molecules, and
// DifferentComplex molecularity).
struct IndependentMatchCount {
    std::size_t count{0};
    std::vector<NodeCandidatePool> pools;
    bool interchangeable_pair{false};
    bool different_complex{false};
    bool same_type_pair{false};
    std::size_t interchangeable_divisor{1};
};

class GenericMatcher {
public:
    explicit GenericMatcher(const ModelIR& model);

    std::vector<Embedding> enumerate(const PatternIR& pattern,
                                     const GenericGraphState& state,
                                     MatchMode mode = MatchMode::CompiledPlan) const;

    std::vector<Embedding> enumerateInParticles(const PatternIR& pattern,
                                                const GenericGraphState& state,
                                                const std::vector<ParticleId>& allowed_particles) const;

    bool hasMatchInParticles(const PatternIR& pattern,
                             const GenericGraphState& state,
                             const std::vector<ParticleId>& allowed_particles) const;

    // Exact match count without materializing Embedding vectors when possible.
    std::size_t countMatches(const PatternIR& pattern, const GenericGraphState& state) const;

    // Collect single-node candidates (including duplicate-site maps and optional
    // unmodified-site deduplication) for O(N) factored multi-reactant evaluation.
    bool collectSingleNodeCandidates(
        const PatternIR& pattern,
        std::size_t node_index,
        const GenericGraphState& state,
        const std::vector<std::uint16_t>* relevant_sites,
        NodeCandidatePool& out) const;

    // Fast exact count + uniform single sample for 2-node, 1-bond patterns.
    std::optional<std::pair<std::size_t, Embedding>> countAndSampleSimpleBond(
        const PatternIR& pattern, const GenericGraphState& state, double u01) const;

    // Full (node, site) automorphism count for a pattern (used for energy pattern
    // symmetry divisors and within-pattern rule symmetry).
    std::size_t fullAutomorphismCount(const PatternIR& pattern) const;

    // Returns nullopt when the pattern is not an independent product; callers
    // then fall back to full enumeration. No approximation is made here.
    std::optional<IndependentMatchCount> countIndependent(
        const PatternIR& pattern, const GenericGraphState& state,
        const std::vector<std::vector<std::uint16_t>>* relevant_sites = nullptr) const;
    // Reusable-buffer overload avoiding per-call candidate vector reallocations.
    bool countIndependentInto(
        const PatternIR& pattern, const GenericGraphState& state,
        const std::vector<std::vector<std::uint16_t>>* relevant_sites,
        IndependentMatchCount& out) const;
    std::vector<Embedding> canonicalEmbeddings(const PatternIR& pattern,
                                               const GenericGraphState& state) const;
    std::vector<Embedding> canonicalize(const std::vector<Embedding>& embeddings) const;
    std::size_t embeddingMultiplicity(const PatternIR& pattern,
                                      const GenericGraphState& state) const;

private:
    struct BondHit {
        ParticleId pA;
        ParticleId pB;
        std::uint16_t sA;
        std::uint16_t sB;
    };

    const MoleculeTypeIR* lookupType(TypeId id) const noexcept {
        return id < types_by_id_.size() ? types_by_id_[id] : nullptr;
    }
    bool hasDuplicateSiteNames(TypeId id) const noexcept {
        return id < type_has_dup_sites_.size() && type_has_dup_sites_[id] != 0;
    }

    const ModelIR* model_;
    std::vector<const MoleculeTypeIR*> types_by_id_;
    std::vector<std::uint8_t> type_has_dup_sites_;
    mutable std::vector<std::uint32_t> freq_stamp_;
    mutable std::vector<std::size_t> freq_count_;
    mutable std::vector<std::uint32_t> freq_touched_scratch_;
    mutable std::uint32_t freq_epoch_{0};
    mutable std::vector<std::uint16_t> seen_rel_flat_scratch_;
    mutable std::vector<BondHit> bond_hits_scratch_;
};

} // namespace nfnext
