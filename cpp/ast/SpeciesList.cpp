#include "SpeciesList.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace bng::ast {

const char* SpeciesList::identityLayer() {
    // The species identity compares the canonical label, the structural
    // isomorphism and both compartment scopes, so it decides the species
    // layer of the shared identity contract.
    return bng::identity::layerName(bng::identity::Layer::Species);
}

void SpeciesList::setCheckIso(bool enabled) {
    checkIso_ = enabled;
}

bool SpeciesList::getCheckIso() const {
    return checkIso_;
}

std::optional<std::size_t> SpeciesList::findExact(const Species& species) const {
    std::string exact;
    return findExact(species, exact);
}

std::optional<std::size_t> SpeciesList::findExact(
    const Species& species, std::string& exact) const {
    exact = species.getSpeciesGraph().toStringForDedup();
    if (exact.empty()) {
        return std::nullopt;
    }

    const auto exactBucket = indicesByExactString_.find(exact);
    if (exactBucket == indicesByExactString_.end()) {
        return std::nullopt;
    }

    for (const auto index : exactBucket->second) {
        if (species_[index].getCompartment() == species.getCompartment()) {
            return index;
        }
    }
    return std::nullopt;
}

std::pair<std::size_t, bool> SpeciesList::add(Species species) {
    // When check_iso is disabled, direct add() preserves all explicitly added
    // rows (e.g. .net import and seed loading) while still indexing non-empty
    // exact keys so product lookup via findExact()/addWithExactKey() deduplicates
    // by exact string without running graph isomorphism.
    if (!checkIso_) {
        const std::string exact = species.getSpeciesGraph().toStringForDedup();
        const std::size_t index = species_.size();
        species.setIndex(index);
        species_.push_back(std::move(species));
        if (!exact.empty()) {
            indicesByExactString_[exact].push_back(index);
        }
        return {index, true};
    }

    return addChecked(std::move(species), {}, false);
}

std::pair<std::size_t, bool> SpeciesList::addWithExactKey(
    Species species, std::string exact) {
    return addChecked(std::move(species), std::move(exact), true, false);
}

std::pair<std::size_t, bool> SpeciesList::addAfterExactMiss(
    Species species, std::string exact) {
    return addChecked(std::move(species), std::move(exact), true, true);
}

std::pair<std::size_t, bool> SpeciesList::addChecked(
    Species species, std::string exact, bool hasExact, bool skipInitialExactLookup) {
    // Use compartment-aware string for dedup to distinguish species that differ
    // only by per-molecule compartments (e.g., Im@CP.NP vs Im@NU.NP).
    if (!hasExact) {
        exact = species.getSpeciesGraph().toStringForDedup();
    }

    // Fast path 1: exact string match (O(1))
    if (!skipInitialExactLookup && !exact.empty()) {
        const auto exactBucket = indicesByExactString_.find(exact);
        if (exactBucket != indicesByExactString_.end()) {
            for (const auto index : exactBucket->second) {
                auto& existingSpecies = species_[index];
                if (existingSpecies.getCompartment() != species.getCompartment()) {
                    continue;
                }
                return {index, false};
            }
        }
    }

    // When check_iso is disabled (check_iso=>0), skip graph isomorphism checks
    // after exact-string deduplication. Re-check the current printed dedup key
    // (the caller may have canonicalized the graph after findExact()) so two
    // species with identical printed strings are never inserted as duplicates.
    if (!checkIso_) {
        const std::string currentExact = species.getSpeciesGraph().toStringForDedup();
        if (!currentExact.empty() && currentExact != exact) {
            const auto currentBucket = indicesByExactString_.find(currentExact);
            if (currentBucket != indicesByExactString_.end()) {
                for (const auto index : currentBucket->second) {
                    auto& existingSpecies = species_[index];
                    if (existingSpecies.getCompartment() != species.getCompartment()) {
                        continue;
                    }
                    return {index, false};
                }
            }
        }
        const std::size_t index = species_.size();
        species.setIndex(index);
        species_.push_back(std::move(species));
        if (!exact.empty()) {
            indicesByExactString_[exact].push_back(index);
        }
        if (!currentExact.empty() && currentExact != exact) {
            indicesByExactString_[currentExact].push_back(index);
        }
        return {index, true};
    }

    // Canonical labeling is substantially more expensive than exact string
    // serialization. Only compute it after the exact-key fast path misses;
    // product graphs are frequently exact duplicates of an existing species.
    const std::string preCanonicalExact = exact;
    const std::string label = species.getSpeciesGraph().canonicalLabel();
    // Fingerprint is only consulted by fast path 3 and the insert, and
    // computeFingerprint() is a pure read of the graph, so compute it there
    // rather than for every candidate that reaches canonical labeling.
    // Canonical labeling may change node-index tie breakers used by the
    // serializer, so use the canonicalized key for compartmented fallback and
    // insert paths. Unscoped species retain the pre-label exact key and avoid
    // serializing every new species a second time.
    if (!species.getCompartment().empty()) {
        exact = species.getSpeciesGraph().toStringForDedup();
    }

    const auto recordExactAlias = [&](const std::string& key, std::size_t idx) {
        if (key.empty()) {
            return;
        }
        auto& bucket = indicesByExactString_[key];
        if (std::find(bucket.begin(), bucket.end(), idx) == bucket.end()) {
            bucket.push_back(idx);
        }
    };

    // Canonical labeling can reorder symmetric nodes and change the
    // compartment-aware serialization. Check that normalized key before
    // falling back to graph isomorphism (skip if exact did not change).
    if (!exact.empty() && exact != preCanonicalExact) {
        const auto canonicalExactBucket = indicesByExactString_.find(exact);
        if (canonicalExactBucket != indicesByExactString_.end()) {
            for (const auto index : canonicalExactBucket->second) {
                if (species_[index].getCompartment() == species.getCompartment()) {
                    recordExactAlias(preCanonicalExact, index);
                    return {index, false};
                }
            }
        }
    }

    // Fast path 2: canonical label match (O(1))
    // Note: canonical label is compartment-blind. Species with same graph structure
    // and same species-level compartment but different per-molecule compartments
    // (e.g., Im@CP.NP vs Im@NU.NP, both at species @NM) must NOT be merged.
    // Check dedup string to distinguish them.
    const auto existing = indicesByLabel_.find(label);
    if (existing != indicesByLabel_.end()) {
        for (const auto index : existing->second) {
            auto& existingSpecies = species_[index];
            if (existingSpecies.getCompartment() != species.getCompartment()) {
                continue;
            }
            // Fingerprints can differ for equivalent graphs with ambiguous
            // repeated subgraphs. Confirm graph isomorphism and molecule
            // compartments directly.
            if (!existingSpecies.getSpeciesGraph().graphIsomorphicTo(
                    species.getSpeciesGraph().getGraph())) {
                continue;
            }
            recordExactAlias(preCanonicalExact, index);
            if (exact != preCanonicalExact) {
                recordExactAlias(exact, index);
            }
            return {index, false};
        }
    }

    // Fast path 3: structural fingerprint match. This catches equivalent
    // species when canonical labels differ, with isomorphism as confirmation.
    const std::string fp = species.getSpeciesGraph().fingerprint();
    const auto fpBucket = indicesByFingerprint_.find(fp);
    if (fpBucket != indicesByFingerprint_.end()) {
        for (const auto index : fpBucket->second) {
            auto& existingSpecies = species_[index];
            if (existingSpecies.getCompartment() != species.getCompartment()) {
                continue;
            }
            if (!existingSpecies.getSpeciesGraph().graphIsomorphicTo(
                    species.getSpeciesGraph().getGraph())) {
                continue;
            }
            indicesByLabel_[label].push_back(index);
            recordExactAlias(preCanonicalExact, index);
            if (exact != preCanonicalExact) {
                recordExactAlias(exact, index);
            }
            return {index, false};
        }
    }

    const std::size_t index = species_.size();
    species.setIndex(index);
    species_.push_back(std::move(species));
    indicesByLabel_[label].push_back(index);
    recordExactAlias(exact, index);
    if (preCanonicalExact != exact) {
        recordExactAlias(preCanonicalExact, index);
    }
    indicesByFingerprint_[fp].push_back(index);
    return {index, true};
}

const Species& SpeciesList::get(std::size_t index) const {
    return species_.at(index);
}

Species& SpeciesList::get(std::size_t index) {
    return species_.at(index);
}

bool SpeciesList::containsLabel(const std::string& canonicalLabel) const {
    const auto found = indicesByLabel_.find(canonicalLabel);
    return found != indicesByLabel_.end() && !found->second.empty();
}

std::size_t SpeciesList::indexOfLabel(const std::string& canonicalLabel) const {
    const auto found = indicesByLabel_.find(canonicalLabel);
    if (found == indicesByLabel_.end() || found->second.empty()) {
        throw std::runtime_error("Unknown species label: " + canonicalLabel);
    }
    return found->second.front();
}

std::size_t SpeciesList::size() const {
    return species_.size();
}

std::size_t SpeciesList::capacity() const {
    return species_.capacity();
}

const std::vector<Species>& SpeciesList::all() const {
    return species_;
}

} // namespace bng::ast
