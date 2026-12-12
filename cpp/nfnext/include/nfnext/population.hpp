#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace nfnext {

class PopulationError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class PopulationOverflow : public PopulationError {
public:
    using PopulationError::PopulationError;
};

using SpeciesId = std::uint32_t;

class PopulationState {
public:
    SpeciesId addSpecies(const std::string& name, std::uint64_t initial_count = 0) {
        auto it = name_to_id_.find(name);
        if (it != name_to_id_.end()) {
            counts_[it->second] = initial_count;
            return it->second;
        }
        SpeciesId id = static_cast<SpeciesId>(species_.size());
        species_.push_back(name);
        counts_.push_back(initial_count);
        name_to_id_[name] = id;
        return id;
    }

    std::uint64_t count(SpeciesId id) const {
        if (id >= counts_.size()) return 0;
        return counts_[id];
    }

    void setCount(SpeciesId id, std::uint64_t c) {
        if (id >= counts_.size()) counts_.resize(id + 1, 0);
        counts_[id] = c;
    }

    std::vector<std::uint64_t> snapshot() const {
        return counts_;
    }

    void restore(const std::vector<std::uint64_t>& snap) {
        counts_ = snap;
    }

    std::size_t numSpecies() const noexcept { return counts_.size(); }
    const std::string& speciesName(SpeciesId id) const { return species_.at(id); }

private:
    std::vector<std::string> species_;
    std::vector<std::uint64_t> counts_;
    std::unordered_map<std::string, SpeciesId> name_to_id_;
};

class PopulationReaction {
public:
    double rate{0.0};
    std::vector<std::pair<SpeciesId, std::uint32_t>> consumed;
    std::vector<std::pair<SpeciesId, std::uint32_t>> produced;

    void consume(SpeciesId sp, std::uint32_t stoich) {
        consumed.emplace_back(sp, stoich);
    }

    void produce(SpeciesId sp, std::uint32_t stoich) {
        produced.emplace_back(sp, stoich);
    }

    double propensity(const PopulationState& s) const {
        if (std::isnan(rate)) return rate;
        if (rate == 0.0) return 0.0;
        std::unordered_map<SpeciesId, std::uint64_t> totalConsumed;
        totalConsumed.reserve(consumed.size());
        for (const auto& [sp, stoich] : consumed) {
            if (stoich == 0) continue;
            auto& acc = totalConsumed[sp];
            if (acc > std::numeric_limits<std::uint64_t>::max() - stoich) {
                return 0.0;
            }
            acc += stoich;
        }
        double p = rate;
        for (const auto& [sp, stoich] : totalConsumed) {
            std::uint64_t n = s.count(sp);
            if (n < stoich) return 0.0;
            // Use C(n, k) = C(n, min(k, n - k)) to prevent intermediate overflow
            // when stoich is close to n (e.g. C(1100, 1099) == 1100).
            const std::uint64_t k = std::min(stoich, n - stoich);
            double comb = 1.0;
            for (std::uint64_t i = 0; i < k; ++i) {
                comb *= static_cast<double>(n - i);
                comb /= static_cast<double>(i + 1);
            }
            p *= comb;
        }
        return p;
    }

    void fire(PopulationState& s) const {
        std::unordered_map<SpeciesId, std::uint64_t> totalConsumed;
        totalConsumed.reserve(consumed.size());
        for (const auto& [sp, stoich] : consumed) {
            if (stoich == 0) continue;
            auto& acc = totalConsumed[sp];
            if (acc > std::numeric_limits<std::uint64_t>::max() - stoich) {
                throw PopulationError("population underflow");
            }
            acc += stoich;
        }
        for (const auto& [sp, stoich] : totalConsumed) {
            if (s.count(sp) < stoich) {
                throw PopulationError("population underflow");
            }
        }
        std::unordered_map<SpeciesId, std::uint64_t> totalProduced;
        totalProduced.reserve(produced.size());
        for (const auto& [sp, stoich] : produced) {
            if (stoich == 0) continue;
            auto& acc = totalProduced[sp];
            if (acc > std::numeric_limits<std::uint64_t>::max() - stoich) {
                throw PopulationOverflow("population overflow");
            }
            acc += stoich;
        }
        for (const auto& [sp, stoich] : totalProduced) {
            const auto consumedIt = totalConsumed.find(sp);
            const std::uint64_t afterConsume =
                s.count(sp) - (consumedIt != totalConsumed.end() ? consumedIt->second : 0);
            if (afterConsume > std::numeric_limits<std::uint64_t>::max() - stoich) {
                throw PopulationOverflow("population overflow");
            }
        }
        for (const auto& [sp, stoich] : totalConsumed) {
            s.setCount(sp, s.count(sp) - stoich);
        }
        for (const auto& [sp, stoich] : totalProduced) {
            s.setCount(sp, s.count(sp) + stoich);
        }
    }
};

} // namespace nfnext
