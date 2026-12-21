#pragma once

#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

#include "compile/CompiledModel.hpp"
#include "compile/PatternLowering.hpp"
#include "core/BNGcore.hpp"
#include "engine/CompiledComplexRule.hpp"
#include "engine/CompiledSpeciesIndex.hpp"

namespace bng::engine {

struct GeneratedNetwork;

// Shared structural observable projection used by network exporters/backends.
// Patterns are lowered exactly once from CompiledModel and then matched using
// the backend-neutral BioNetGen matcher; no BNGL reparsing occurs here.
class ObservableProjection {
public:
    struct Group {
        std::string name;
        std::string type;
        std::vector<std::pair<std::size_t, std::size_t>> entries; // (speciesIndex, weight)
    };

    explicit ObservableProjection(const compile::CompiledModel& model);

    std::size_t size() const noexcept { return observables_.size(); }
    const std::string& name(std::size_t index) const { return observables_.at(index).name; }

    int weight(std::size_t observableIndex, const BNGcore::PatternGraph& species,
               std::string_view speciesCompartment) const;
    std::vector<int> weights(const BNGcore::PatternGraph& species,
                             std::string_view speciesCompartment) const;
    std::vector<Group> project(const GeneratedNetwork& network) const;

private:
    struct Term {
        BNGcore::PatternGraph pattern;
        // A BNGL graph prefix qualifies the species compartment independently
        // of any molecule-local compartments in `pattern`.
        std::optional<compile::CompartmentId> compartmentPrefix;
        std::string relation;
        int quantity = 0;
        // Number of automorphisms of `pattern`, i.e. the count of embeddings
        // of the pattern into itself. Computed once at construction because it
        // depends only on the pattern. Used by the Molecules CountUnique mode;
        // 1 for an asymmetric pattern, which makes that mode a no-op.
        std::size_t automorphisms = 1;
        // True when `pattern` references at least one population molecule type.
        // Particle-only Species terms must not evaluate against or terminate
        // CountUnique on population proxy species.
        bool targetsPopulation = false;
        std::optional<CompiledComplexRule::CompiledPat> compiledPat;
    };
    struct Observable {
        std::string name;
        std::string type;
        compile::ObservableKind kind = compile::ObservableKind::Unknown;
        std::vector<Term> terms;
        std::optional<std::vector<std::pair<std::size_t, double>>> indexedSpeciesWeights;
    };

    // BNG2's two counting modes. Oracle: legacy/perl/Perl2/Observable.pm:236
    // (Molecules) and :260 (Species). They are NOT the same operation, despite
    // sharing the CountUnique/CountAll spelling:
    //
    //   Molecules + CountAll     total += match_count
    //   Molecules + CountUnique  total += match_count / automorphisms
    //   Species   + CountAll     total += 1 for every matching term
    //   Species   + CountUnique  an unqualified term adds one and stops only
    //                            when it matches; a qualified term applies
    //                            `last if ($mode)` even when its predicate is
    //                            false
    //
    // Note the asymmetry: symmetry correction is commented out on the Species
    // branch in BNG2, where the flag instead short-circuits the term loop.
    enum class CountMode { CountAll, CountUnique };

    CountMode moleculesMode_ = CountMode::CountAll;
    CountMode speciesMode_ = CountMode::CountAll;

    compile::BNGcoreLoweringContext loweringContext_;
    CompiledModelSchema schema_;
    std::map<std::string, compile::CompartmentId, std::less<>> compartmentIds_;
    std::unordered_set<std::string> populationTypeNames_;
    std::vector<Observable> observables_;
};

} // namespace bng::engine
