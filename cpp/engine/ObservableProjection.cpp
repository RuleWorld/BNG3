#include "engine/ObservableProjection.hpp"

#include "core/PatternMatching.hpp"
#include "engine/NetworkGenerator.hpp"

#include <cmath>
#include <stdexcept>

namespace bng::engine {
namespace {

bool isBondNode(const BNGcore::Node& node) {
    return node.get_type().get_type_name() == BNGcore::BOND_NODE_TYPE.get_type_name();
}

bool isComponentNode(const BNGcore::Node& node) {
    if (isBondNode(node)) return false;
    for (auto edge = node.edges_in_begin(); edge != node.edges_in_end(); ++edge) {
        if (!isBondNode(**edge)) return true;
    }
    return false;
}

bool containsPopulationMolecule(
    const BNGcore::PatternGraph& graph,
    const std::unordered_set<std::string>& populationTypeNames) {
    if (populationTypeNames.empty()) return false;
    for (auto node = graph.begin(); node != graph.end(); ++node) {
        if (isBondNode(**node) || isComponentNode(**node)) continue;
        if (populationTypeNames.count((*node)->get_type().get_type_name()) > 0) {
            return true;
        }
    }
    return false;
}

} // namespace

ObservableProjection::ObservableProjection(const compile::CompiledModel& model)
    : loweringContext_(model),
      schema_(model, loweringContext_) {
    for (const auto& compartment : model.compartments()) {
        if (compartment.id.valid() && model.compartment(compartment.id) != nullptr)
            compartmentIds_.emplace(compartment.name, compartment.id);
    }
    for (const auto& mt : model.moleculeTypes()) {
        if (mt.population) {
            populationTypeNames_.insert(mt.name);
        }
    }

    // Counting modes. BNG2 restricts the value to CountUnique|CountAll and
    // defaults to CountAll when the option is absent; bng::ast::options
    // validates the spelling at setOption time, so an unexpected value here
    // means the option bypassed that seam.
    const auto& options = model.metadata().options;
    const auto readMode = [&options](const std::string& key) {
        const auto found = options.find(key);
        if (found == options.end()) return CountMode::CountAll;
        if (found->second == "CountUnique") return CountMode::CountUnique;
        if (found->second == "CountAll") return CountMode::CountAll;
        throw std::runtime_error("unsupported " + key + " value '" + found->second +
                                 "' (expected 'CountUnique' or 'CountAll')");
    };
    moleculesMode_ = readMode("MoleculesObservables");
    speciesMode_ = readMode("SpeciesObservables");

    observables_.reserve(model.observables().size());
    for (const auto& source : model.observables()) {
        Observable observable;
        observable.name = source.name;
        observable.type = source.type;
        observable.kind = source.kind;
        observable.indexedSpeciesWeights = source.indexedSpeciesWeights;
        if (observable.indexedSpeciesWeights.has_value()) {
            observables_.push_back(std::move(observable));
            continue;
        }

        if (source.kind != compile::ObservableKind::Molecules &&
            source.kind != compile::ObservableKind::Species) {
            throw std::runtime_error("unsupported observable type '" + source.type +
                                     "' for observable '" + source.name + "'");
        }

        observable.terms.reserve(source.terms.size());
        for (const auto& term : source.terms) {
            // BNG2 treats a relation on a Molecules term as an inert
            // qualifier. Relations are applied only by the Species branch
            // in weight(), so keep lowering the pattern without rejecting it.
            auto lowered = compile::lowerPatternToBNGcore(term.pattern, loweringContext_);
            std::optional<compile::CompartmentId> compartmentPrefix;
            if (term.pattern.compartmentIsPrefix()) {
                compartmentPrefix = term.pattern.compartmentId();
                if (!compartmentPrefix.has_value() || !compartmentPrefix->valid() ||
                    model.compartment(*compartmentPrefix) == nullptr) {
                    throw std::runtime_error(
                        "observable '" + source.name +
                        "': graph compartment prefix has no resolved compartment ID");
                }
            }
            // Automorphism count = embeddings of the pattern into itself.
            // Only the Molecules CountUnique mode consumes it, so skip the
            // self-match entirely otherwise; it is pure cost for every other
            // configuration.
            std::size_t automorphisms = 1;
            if (source.kind == compile::ObservableKind::Molecules &&
                moleculesMode_ == CountMode::CountUnique) {
                automorphisms = core::countExactPatternAutomorphisms(lowered);
                if (automorphisms == 0) {
                    // A pattern always embeds into itself at least once, so
                    // zero means the matcher disagrees with itself. Fail
                    // rather than divide by zero or silently fall back to
                    // CountAll.
                    throw std::runtime_error(
                        "observable '" + source.name +
                        "': pattern has no self-embedding, so its automorphism "
                        "count cannot be established for CountUnique");
                }
            }
            const bool targetsPopulation =
                containsPopulationMolecule(lowered, populationTypeNames_);
            std::optional<CompiledComplexRule::CompiledPat> compiledPat;
            {
                CompiledComplexRule::CompiledPat cp;
                if (CompiledComplexRule::compilePatternPublic(term.pattern, model, schema_, cp)) {
                    compiledPat = std::move(cp);
                }
            }
            observable.terms.push_back(Term{std::move(lowered), compartmentPrefix,
                                            term.relation, term.quantity, automorphisms,
                                            targetsPopulation, std::move(compiledPat)});
        }
        observables_.push_back(std::move(observable));
    }
}

int ObservableProjection::weight(std::size_t observableIndex,
                                 const BNGcore::PatternGraph& species,
                                 std::string_view speciesCompartment) const {
    const auto& observable = observables_.at(observableIndex);
    if (observable.indexedSpeciesWeights.has_value()) {
        throw std::runtime_error(
            "cannot compute structural weight for indexed observable '" +
            observable.name + "' without species index");
    }
    const bool speciesIsPopulation =
        observable.kind == compile::ObservableKind::Species &&
        containsPopulationMolecule(species, populationTypeNames_);
    int total = 0;
    for (const auto& term : observable.terms) {
        // A population species is an opaque proxy for a physical particle
        // species. Particle-only Species terms (such as A()==0 or A()==1)
        // must not evaluate zero structural matches against the proxy graph or
        // short-circuit CountUnique before population proxy terms added by
        // hybrid generation.
        if (speciesIsPopulation && !term.targetsPopulation) {
            continue;
        }
        bool compartmentMatches = true;
        if (term.compartmentPrefix.has_value()) {
            const auto candidate = compartmentIds_.find(speciesCompartment);
            compartmentMatches = candidate != compartmentIds_.end() &&
                                 candidate->second == *term.compartmentPrefix;
        }
        // A prefix mismatch means zero structural matches, but Species
        // relations still apply to that zero (for example `A()==0`).
        const std::size_t count = compartmentMatches
                                      ? core::countPatternMatches(term.pattern, species)
                                      : 0;
        if (observable.kind == compile::ObservableKind::Species) {
            const bool matches = compile::observablePatternCountMatches(
                count, term.relation, term.quantity);
            if (matches) ++total;
            // BNG2's Species CountUnique branch places `last if ($mode)`
            // inside the qualified relation branch, even when false; the
            // unqualified branch stops only after a positive structural match.
            // See legacy/perl/Perl2/Observable.pm:260.
            if (speciesMode_ == CountMode::CountUnique &&
                (!term.relation.empty() || matches)) {
                break;
            }
        } else if (observable.kind == compile::ObservableKind::Molecules) {
            if (moleculesMode_ == CountMode::CountUnique) {
                // Symmetry correction: divide out the pattern's automorphisms.
                //
                // The division is always exact. Aut(pattern) acts freely on
                // the set of embeddings by precomposition, so the embeddings
                // partition into orbits of size exactly |Aut(pattern)|. A
                // non-zero remainder would mean the matcher and the
                // automorphism count disagree, which is a defect rather than
                // a modelling situation, so it fails loudly instead of
                // truncating a fractional observable value.
                if (count % term.automorphisms != 0) {
                    throw std::runtime_error(
                        "observable '" + observable.name + "': match count " +
                        std::to_string(count) + " is not divisible by the pattern's "
                        "automorphism count " + std::to_string(term.automorphisms) +
                        "; CountUnique cannot produce an exact value");
                }
                total += static_cast<int>(count / term.automorphisms);
            } else {
                total += static_cast<int>(count);
            }
        } else {
            throw std::runtime_error("unknown compiled observable kind: " + observable.name);
        }
    }
    return total;
}

std::vector<int> ObservableProjection::weights(
    const BNGcore::PatternGraph& species, std::string_view speciesCompartment) const {
    std::vector<int> result;
    result.reserve(observables_.size());
    for (std::size_t i = 0; i < observables_.size(); ++i)
        result.push_back(weight(i, species, speciesCompartment));
    return result;
}

std::vector<ObservableProjection::Group> ObservableProjection::project(
    const GeneratedNetwork& network) const {
    const std::size_t nSpecies = network.species.size();
    std::vector<CompactSpecies> compactSpecies;
    const bool useCompact = schema_.valid && populationTypeNames_.empty() && nSpecies > 0;
    if (useCompact) {
        compactSpecies.resize(nSpecies);
        for (std::size_t i = 0; i < nSpecies; ++i) {
            const auto& sp = network.species.get(i);
            compactSpecies[i].ingest(sp.getSpeciesGraph().getGraph(),
                                     sp.getCompartment(), schema_);
        }
    }

    std::vector<Group> groups;
    groups.reserve(observables_.size());
    for (std::size_t observableIndex = 0; observableIndex < observables_.size(); ++observableIndex) {
        const auto& obs = observables_[observableIndex];
        Group group;
        group.name = obs.name;
        group.type = obs.type;

        if (obs.indexedSpeciesWeights.has_value()) {
            for (const auto& [speciesIndex, rawWeight] : *obs.indexedSpeciesWeights) {
                if (speciesIndex < nSpecies && rawWeight > 0.0) {
                    const auto w = static_cast<std::size_t>(std::llround(rawWeight));
                    if (w > 0) {
                        group.entries.emplace_back(speciesIndex, w);
                    }
                }
            }
            groups.push_back(std::move(group));
            continue;
        }

        const bool obsAllCompiled =
            useCompact &&
            std::all_of(obs.terms.begin(), obs.terms.end(),
                        [](const Term& t) { return t.compiledPat.has_value(); });

        for (std::size_t speciesIndex = 0; speciesIndex < nSpecies; ++speciesIndex) {
            int w = 0;
            if (obsAllCompiled && compactSpecies[speciesIndex].valid &&
                !compactSpecies[speciesIndex].hasPolyvalent) {
                const auto& cs = compactSpecies[speciesIndex];
                const auto& spComp = network.species.get(speciesIndex).getCompartment();
                for (const auto& term : obs.terms) {
                    bool compartmentMatches = true;
                    if (term.compartmentPrefix.has_value()) {
                        const auto candidate = compartmentIds_.find(spComp);
                        compartmentMatches = candidate != compartmentIds_.end() &&
                                             candidate->second == *term.compartmentPrefix;
                    }
                    const std::size_t count =
                        compartmentMatches
                            ? CompiledComplexRule::countPatternMatchesPublic(*term.compiledPat, cs)
                            : 0;
                    if (obs.kind == compile::ObservableKind::Species) {
                        const bool matches = compile::observablePatternCountMatches(
                            count, term.relation, term.quantity);
                        if (matches) ++w;
                        if (speciesMode_ == CountMode::CountUnique &&
                            (!term.relation.empty() || matches)) {
                            break;
                        }
                    } else if (obs.kind == compile::ObservableKind::Molecules) {
                        if (moleculesMode_ == CountMode::CountUnique) {
                            if (count % term.automorphisms != 0) {
                                throw std::runtime_error(
                                    "observable '" + obs.name + "': match count " +
                                    std::to_string(count) +
                                    " is not divisible by the pattern's "
                                    "automorphism count " +
                                    std::to_string(term.automorphisms) +
                                    "; CountUnique cannot produce an exact value");
                            }
                            w += static_cast<int>(count / term.automorphisms);
                        } else {
                            w += static_cast<int>(count);
                        }
                    } else {
                        throw std::runtime_error("unknown compiled observable kind: " + obs.name);
                    }
                }
            } else {
                const auto& species = network.species.get(speciesIndex);
                w = weight(
                    observableIndex,
                    species.getSpeciesGraph().getGraph(),
                    species.getCompartment());
            }
            if (w > 0) {
                group.entries.emplace_back(speciesIndex, static_cast<std::size_t>(w));
            }
        }
        groups.push_back(std::move(group));
    }
    return groups;
}

} // namespace bng::engine
