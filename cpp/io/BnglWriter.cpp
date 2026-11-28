#include "BnglWriter.hpp"

#include <sstream>
#include <iomanip>
#include <cctype>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <vector>

#include "compile/TotalRate.hpp"

namespace bng::io {

namespace {

std::string escapeBnglString(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (const char c : text) {
        if (c == '\\' || c == '"') out.push_back('\\');
        out.push_back(c);
    }
    return out;
}

std::string stripOuterQuotes(const std::string& text) {
    if (text.size() >= 2 &&
        ((text.front() == '"' && text.back() == '"') ||
         (text.front() == '\'' && text.back() == '\''))) {
        return text.substr(1, text.size() - 2);
    }
    return text;
}

bool isNumericOrStructuredActionValue(const std::string& value) {
    if (value.empty()) return false;
    const char first = value.front();
    const char last = value.back();
    if ((first == '"' && last == '"') || (first == '\'' && last == '\'') ||
        (first == '[' && last == ']') || (first == '{' && last == '}')) {
        return true;
    }
    try {
        std::size_t consumed = 0;
        (void)std::stod(value, &consumed);
        return consumed == value.size();
    } catch (...) {
        return false;
    }
}

std::string canonicalActionName(const std::string& name) {
    if (name == "setparameter") return "setParameter";
    if (name == "setconcentration") return "setConcentration";
    if (name == "addconcentration") return "addConcentration";
    if (name == "saveconcentrations") return "saveConcentrations";
    if (name == "resetconcentrations") return "resetConcentrations";
    if (name == "saveparameters") return "saveParameters";
    if (name == "resetparameters") return "resetParameters";
    if (name == "setvolume") return "setVolume";
    if (name == "writexml") return "writeXML";
    if (name == "writesbml") return "writeSBML";
    if (name == "writesbmlmulti") return "writeSBMLMulti";
    if (name == "writemodel") return "writeModel";
    if (name == "writenetwork") return "writeNetwork";
    if (name == "writefile") return "writeFile";
    if (name == "writemfile") return "writeMfile";
    if (name == "writemexfile") return "writeMexfile";
    if (name == "writecppfile") return "writeCPPfile";
    if (name == "writecpyfile") return "writeCPYfile";
    if (name == "writelatex") return "writeLatex";
    if (name == "writemdl") return "writeMDL";
    if (name == "writessc") return "writeSSC";
    if (name == "writessccfg") return "writeSSCcfg";
    if (name == "readfile") return "readFile";
    if (name == "linearparametersensitivity") return "LinearParameterSensitivity";
    return name;
}

std::string sanitizeSingleLineComment(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (const char c : text) {
        if (c == '\r' || c == '\n') {
            out.push_back(' ');
        } else {
            out.push_back(c);
        }
    }
    return out;
}

std::string writeObservablesWithNetwork(const ast::Model& model,
                                        const engine::GeneratedNetwork* network) {
    std::ostringstream bngl;
    bngl << "begin observables\n";

    for (const auto& obs : model.getObservables()) {
        std::vector<std::string> patterns = obs.getPatterns();
        if (patterns.empty() && obs.getIndexedSpeciesWeights().has_value() && network != nullptr) {
            if (const auto& indexed = obs.getIndexedSpeciesWeights(); indexed.has_value()) {
                for (const auto& [speciesIndex, weight] : *indexed) {
                    if (speciesIndex >= network->species.size() || weight <= 0.0) continue;
                    const auto& sp = network->species.get(speciesIndex);
                    std::string pat = sp.getSpeciesGraph().toString();
                    if (!pat.empty() && pat.front() == '$') {
                        pat.erase(pat.begin());
                    }
                    if (!sp.getCompartment().empty() && pat.find('@') == std::string::npos) {
                        pat = "@" + sp.getCompartment() + ":" + pat;
                    }
                    if (!pat.empty()) {
                        patterns.push_back(std::move(pat));
                    }
                }
            }
        }
        if (patterns.empty()) {
            bngl << "  # " << obs.getType() << " " << obs.getName() << " (no patterns)\n";
            continue;
        }
        bngl << "  " << obs.getType()
             << " " << obs.getName() << " ";
        for (std::size_t i = 0; i < patterns.size(); ++i) {
            if (i > 0) bngl << ",";
            bngl << patterns[i];
        }
        bngl << "\n";
    }

    bngl << "end observables\n\n";
    return bngl.str();
}

} // namespace

std::string BnglWriter::formatNumber(double value) {
    if (!std::isfinite(value)) return "0";

    // Use scientific notation for very large or very small numbers
    if (std::abs(value) > 1e6 || (std::abs(value) < 1e-3 && value != 0.0)) {
        std::ostringstream oss;
        oss << std::scientific << std::setprecision(6) << value;
        return oss.str();
    }

    // For normal numbers, use fixed notation
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(6) << value;
    std::string str = oss.str();

    // Remove trailing zeros
    str.erase(str.find_last_not_of('0') + 1, std::string::npos);
    if (str.back() == '.') str.pop_back();

    return str;
}

std::string BnglWriter::write(const ast::Model& model, const engine::GeneratedNetwork* network) {
    Options options;
    options.includeComments = true;
    options.includeActions = false;
    options.evaluateExpressions = false;
    return write(model, network, options);
}

std::string BnglWriter::write(const ast::Model& model, const engine::GeneratedNetwork* network, const Options& options) {
    std::ostringstream bngl;

    if (options.includeComments) {
        bngl << "# Generated by BioNetGen C++\n";
        bngl << "# Model: " << sanitizeSingleLineComment(model.getModelName()) << "\n\n";
    }

    bool emittedHeaderDirective = false;
    if (!model.getVersion().empty()) {
        bngl << "version(\"" << escapeBnglString(model.getVersion()) << "\")\n";
        emittedHeaderDirective = true;
    }
    if (!model.getSubstanceUnits().empty()) {
        bngl << "substanceUnits(\"" << escapeBnglString(model.getSubstanceUnits()) << "\")\n";
        emittedHeaderDirective = true;
    }
    for (const auto& [key, value] : model.getOptions()) {
        if (key == "BNG3AbsoluteFluxRules") continue;
        bngl << "setOption(\"" << escapeBnglString(key) << "\",\""
             << escapeBnglString(value) << "\")\n";
        emittedHeaderDirective = true;
    }
    // Preserve source-law provenance across BNGL export/reparse. BNG2 stores
    // the unknown option without changing authored TotalRate semantics.
    const auto absoluteFluxRules = compile::absoluteFluxRuleNames(model);
    if (!absoluteFluxRules.empty()) {
        bngl << "setOption(\"BNG3AbsoluteFluxRules\",\""
             << absoluteFluxRules << "\")\n";
        emittedHeaderDirective = true;
    }
    if (emittedHeaderDirective) {
        bngl << "\n";
    }

    bngl << "begin model\n\n";

    const bool hasUnitMetadata = !model.getUnitDefaults().empty() ||
        std::any_of(model.getUnitSystem().definitions().begin(),
                    model.getUnitSystem().definitions().end(),
                    [](const auto& definition) { return !definition.builtin; }) ||
        std::any_of(model.getParameters().all().begin(), model.getParameters().all().end(),
                    [](const auto& parameter) { return parameter.hasUnit(); }) ||
        std::any_of(model.getCompartments().begin(), model.getCompartments().end(),
                    [](const auto& compartment) { return compartment.hasUnit(); }) ||
        std::any_of(model.getSeedSpecies().begin(), model.getSeedSpecies().end(),
                    [](const auto& seed) { return seed.hasUnit(); });
    if (hasUnitMetadata) {
        bngl << "begin units\n";
        for (const auto& [role, unit] : model.getUnitDefaults()) {
            bngl << "  " << role << " = " << unit << "\n";
        }
        for (const auto& definition : model.getUnitSystem().definitions()) {
            if (!definition.builtin) {
                bngl << "  unit " << definition.id << " = "
                     << definition.expression << "\n";
            }
        }
        bngl << "end units\n\n";
    }

    // Parameters
    bngl << writeParameters(model, options);

    // Compartments
    if (!model.getCompartments().empty()) {
        bngl << writeCompartments(model, options);
    }

    // Molecule types
    if (!model.getMoleculeTypes().empty()) {
        bngl << writeMoleculeTypes(model);
    }

    // Seed species
    if (!model.getSeedSpecies().empty()) {
        bngl << writeSeedSpecies(model);
    }

    // Observables
    if (!model.getObservables().empty()) {
        bngl << writeObservablesWithNetwork(model, network);
    }

    // Functions
    if (!model.getFunctions().empty()) {
        bngl << writeFunctions(model);
    }

    // Energy patterns, then barrier patterns: a barrier modifies the
    // transition state of an Arrhenius rule, so it is only meaningful once the
    // ground-state energies exist. Both precede the rules that reference them.
    if (!model.getEnergyPatterns().empty()) {
        bngl << writeEnergyPatterns(model);
    }
    if (!model.getBarrierPatterns().empty()) {
        bngl << writeBarrierPatterns(model);
    }

    // Reaction rules
    if (!model.getReactionRules().empty()) {
        bngl << writeReactionRules(model);
    }
    if (!model.getPopulationMaps().empty()) {
        bngl << "begin population maps\n";
        for (const auto& pm : model.getPopulationMaps()) {
            bngl << "  ";
            if (!pm.label.empty()) {
                bngl << pm.label;
                if (pm.label.back() != ':') bngl << ":";
                bngl << " ";
            }
            const auto& popName = !pm.populationName.empty() ? pm.populationName : pm.populationFunction;
            const auto& popArgs = !pm.populationArgs.empty() ? pm.populationArgs : pm.functionArgs;
            bngl << pm.patternText << " -> " << popName << "(";
            for (std::size_t i = 0; i < popArgs.size(); ++i) {
                if (i > 0) bngl << ",";
                bngl << popArgs[i];
            }
            bngl << ")";
            if (pm.hasExplicitRate) {
                if (!pm.rateText.empty()) {
                    bngl << " " << pm.rateText;
                } else {
                    bngl << " " << pm.rateExpression.toBnglString();
                }
            }
            if (pm.totalRate) {
                bngl << " TotalRate";
            }
            bngl << "\n";
        }
        bngl << "end population maps\n\n";
    }
    if (model.getEventFormatVersion().has_value()) {
        bngl << writeEvents(model);
    }
    if (!model.getSimulationProtocol().empty()) {
        bngl << writeProtocol(model);
    }

    bngl << "end model\n";

    // Actions
    if (options.includeActions && !model.getActions().empty()) {
        bngl << "\n" << writeActions(model);
    }

    return bngl.str();
}

std::string BnglWriter::writeParameters(const ast::Model& model, const Options& opts) {
    std::ostringstream bngl;
    bngl << "begin parameters\n";

    for (const auto& param : model.getParameters().all()) {
        bngl << "  " << param.getName() << " ";

        if (opts.evaluateExpressions) {
            bngl << formatNumber(param.getValue());
        } else {
            bngl << param.getExpression().toBnglString();
        }

        if (param.hasUnit()) bngl << " [" << param.getUnitName() << "]";
        bngl << "\n";
    }

    bngl << "end parameters\n\n";
    return bngl.str();
}

std::string BnglWriter::writeCompartments(const ast::Model& model,
                                           const Options& opts) {
    std::ostringstream bngl;
    bngl << "begin compartments\n";

    for (const auto& comp : model.getCompartments()) {
        bngl << "  " << comp.getName()
             << " " << comp.getDimension() << " ";

        if (!opts.evaluateExpressions && comp.getVolumeExpression().has_value()) {
            bngl << comp.getVolumeExpression()->toBnglString();
        } else {
            bngl << formatNumber(comp.getVolume());
        }

        if (!comp.getParent().empty()) {
            bngl << " " << comp.getParent();
        }

        if (comp.hasUnit()) bngl << " [" << comp.getUnitName() << "]";

        bngl << "\n";
    }

    bngl << "end compartments\n\n";
    return bngl.str();
}

std::string BnglWriter::writeMoleculeTypes(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin molecule types\n";

    std::vector<const ast::MoleculeType*> moleculeTypes;
    moleculeTypes.reserve(model.getMoleculeTypes().size());
    for (const auto& mt : model.getMoleculeTypes()) {
        moleculeTypes.push_back(&mt);
    }
    std::sort(moleculeTypes.begin(), moleculeTypes.end(),
              [](const auto* left, const auto* right) {
                  return left->getName() < right->getName();
              });

    for (const auto* mtPtr : moleculeTypes) {
        const auto& mt = *mtPtr;
        bngl << "  " << mt.getName();

        const auto& components = mt.getComponents();
        if (!components.empty()) {
            bngl << "(";
            for (std::size_t i = 0; i < components.size(); ++i) {
                if (i > 0) bngl << ",";
                bngl << components[i].name;  // ComponentType is a struct with public fields

                if (!components[i].allowedStates.empty()) {
                    for (const auto& state : components[i].allowedStates) {
                        bngl << "~" << state;
                    }
                }
            }
            bngl << ")";
        }

        if (mt.isPopulation()) bngl << " population";

        bngl << "\n";
    }

    bngl << "end molecule types\n\n";
    return bngl.str();
}

std::string BnglWriter::writeSeedSpecies(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin seed species\n";

    for (const auto& seed : model.getSeedSpecies()) {
        // Prefix compartments are stored separately from the seed pattern.
        // Emit compartment prefix before '$' (canonical BNGL: @EC:$L(r)).
        bngl << "  ";
        const std::string& pattern = seed.getPattern();
        const bool hasSpeciesPrefix = [&]() {
            std::size_t pos = 0;
            if (pos < pattern.size() && pattern[pos] == '$') ++pos;
            if (pos >= pattern.size() || pattern[pos] != '@') return false;
            const auto colon = pattern.find(':', pos + 1);
            if (colon == std::string::npos || colon <= pos + 1) return false;
            const auto delim = pattern.find_first_of(".(", pos + 1);
            return delim == std::string::npos || colon < delim;
        }();
        if (!seed.getCompartment().empty() && !hasSpeciesPrefix) {
            bngl << "@" << seed.getCompartment() << ":";
            if (seed.isConstant()) bngl << "$";
            bngl << pattern;
        } else if (seed.isConstant() && !pattern.empty() && pattern.front() == '@') {
            const auto colon = pattern.find(':');
            if (colon != std::string::npos) {
                std::size_t insertPos = colon + 1;
                if (insertPos < pattern.size() && pattern[insertPos] == ':') {
                    ++insertPos;
                }
                bngl << pattern.substr(0, insertPos) << "$" << pattern.substr(insertPos);
            } else {
                bngl << "$" << pattern;
            }
        } else {
            if (seed.isConstant()) bngl << "$";
            bngl << pattern;
        }
        bngl << " " << seed.getAmount().toString()
             << (seed.hasUnit() ? " [" + seed.getUnitName() + "]" : "")
             << "\n";
    }

    bngl << "end seed species\n\n";
    return bngl.str();
}

std::string BnglWriter::writeObservables(const ast::Model& model) {
    return writeObservablesWithNetwork(model, nullptr);
}

std::string BnglWriter::writeFunctions(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin functions\n";

    for (const auto& func : model.getFunctions()) {
        bngl << "  " << func.getName() << "(";
        const auto& args = func.getArgs();
        for (std::size_t i = 0; i < args.size(); ++i) {
            if (i > 0) bngl << ", ";
            bngl << args[i];
        }
        bngl << ") = " << func.getExpression().toBnglString();
        bngl << "\n";
    }

    bngl << "end functions\n\n";
    return bngl.str();
}

std::string BnglWriter::writeEnergyPatterns(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin energy patterns\n";
    for (const auto& pattern : model.getEnergyPatterns()) {
        bngl << "  ";
        if (!pattern.getLabel().empty()) bngl << pattern.getLabel() << ": ";
        bngl << pattern.getPattern() << " " << pattern.getExpression().toBnglString()
             << "\n";
    }
    bngl << "end energy patterns\n\n";
    return bngl.str();
}

std::string BnglWriter::writeBarrierPatterns(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin barrier patterns\n";
    for (const auto& barrier : model.getBarrierPatterns()) {
        bngl << "  ";
        if (!barrier.getLabel().empty()) bngl << barrier.getLabel() << ": ";

        // Re-emit the backing transition. The energy occupies the rate-law
        // position, which is what normalizeThermodynamicSyntax() expects on
        // read-back, so this round-trips.
        const auto& transition = barrier.transition();
        const auto& reactants = transition.getReactants();
        if (reactants.empty()) {
            bngl << "0";
        } else {
            for (std::size_t index = 0; index < reactants.size(); ++index) {
                if (index != 0) bngl << " + ";
                bngl << reactants[index];
            }
        }
        bngl << (transition.isBidirectional() ? " <-> " : " -> ");
        const auto& products = transition.getProducts();
        if (products.empty()) {
            bngl << "0";
        } else {
            for (std::size_t index = 0; index < products.size(); ++index) {
                if (index != 0) bngl << " + ";
                bngl << products[index];
            }
        }
        if (barrier.hasExpression()) {
            bngl << " " << barrier.expression().toBnglString();
        }
        bngl << "\n";
    }
    bngl << "end barrier patterns\n\n";
    return bngl.str();
}

std::string BnglWriter::writeReactionRules(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin reaction rules\n";

    for (const auto& rule : model.getReactionRules()) {
        bngl << "  ";

        // ruleName is an internal generated identity; the parsed label includes
        // its colon. Emitting the generated name replaces user labels on reload.
        if (!rule.getLabel().empty()) {
            bngl << rule.getLabel();
            if (rule.getLabel().back() != ':') bngl << ":";
            bngl << " ";
        }

        // Reactants (these are pattern strings)
        const auto& reactants = rule.getReactants();
        if (reactants.empty()) {
            bngl << "0";
        } else {
            for (std::size_t i = 0; i < reactants.size(); ++i) {
                if (i > 0) bngl << " + ";
                bngl << reactants[i];  // Already strings
            }
        }

        // Arrow
        if (rule.isBidirectional()) {
            bngl << " <-> ";
        } else {
            bngl << " -> ";
        }

        // Products (these are pattern strings)
        const auto& products = rule.getProducts();
        if (products.empty()) {
            bngl << "0";
        } else {
            for (std::size_t i = 0; i < products.size(); ++i) {
                if (i > 0) bngl << " + ";
                bngl << products[i];  // Already strings
            }
        }

        // Rates
        const auto& rates = rule.getRates();
        if (!rates.empty()) {
            bngl << " " << rates[0].toBnglString();
            if (rule.isBidirectional() && rates.size() > 1) {
                bngl << ", " << rates[1].toBnglString();
            }
        }

        for (const auto& modifier : rule.getModifiers()) {
            bngl << " " << modifier;
        }

        // Reservoir work is part of the rule's kinetics, not a comment: losing
        // it here would silently turn a driven model into an equilibrium one.
        if (rule.hasDrivingWork()) {
            bngl << " driven_by(" << rule.drivingWorkExpression().toBnglString() << ")";
        }

        if (rule.getDelayExpression()) {
            bngl << " delay=" << rule.getDelayExpression()->toBnglString();
            if (rule.isNonConsuming()) bngl << " NonConsuming";
        }

        bngl << "\n";
    }

    bngl << "end reaction rules\n\n";
    return bngl.str();
}

std::string BnglWriter::writeActions(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin actions\n";

    for (const auto& action : model.getActions()) {
        const std::string actionName = canonicalActionName(action.name);
        if (action.name == "setparameter" || action.name == "setconcentration" ||
            action.name == "addconcentration" || action.name == "setvolume") {
            const auto target = action.arguments.find("target");
            const auto value = action.arguments.find("value");
            if (target != action.arguments.end() && value != action.arguments.end()) {
                bngl << "  " << actionName << "(\""
                     << escapeBnglString(stripOuterQuotes(target->second))
                     << "\", " << value->second << ")\n";
                continue;
            }
        }
        if (action.arguments.empty()) {
            bngl << "  " << actionName << "()\n";
            continue;
        }
        bngl << "  " << actionName << "({";
        bool first = true;
        for (const auto& [key, value] : action.arguments) {
            if (!first) bngl << ", ";
            first = false;
            bngl << key << "=>";
            if (isNumericOrStructuredActionValue(value)) {
                bngl << value;
            } else {
                bngl << "\"" << escapeBnglString(value) << "\"";
            }
        }
        bngl << "})\n";
    }

    bngl << "end actions\n";
    return bngl.str();
}

std::string BnglWriter::writeEvents(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin bng3_events version " << *model.getEventFormatVersion() << "\n";
    for (const auto& event : model.getEvents()) {
        bngl << "  event \"" << event.id << "\"\n"
             << "    trigger: " << event.trigger.toBnglString() << "\n"
             << "    initial_value: " << (event.initialValue ? "true" : "false") << "\n"
             << "    persistent: " << (event.persistent ? "true" : "false") << "\n"
             << "    use_values_from_trigger_time: "
             << (event.useValuesFromTriggerTime ? "true" : "false") << "\n";
        if (event.delay.has_value()) {
            bngl << "    delay: " << event.delay->toBnglString() << "\n";
        }
        if (event.priority.has_value()) {
            bngl << "    priority: " << event.priority->toBnglString() << "\n";
        }
        for (const auto& assignment : event.assignments) {
            bngl << "    assignment: " << assignment.target << " = "
                 << assignment.value.toBnglString() << "\n";
        }
        bngl << "  end event\n";
    }
    bngl << "end bng3_events\n\n";
    return bngl.str();
}

std::string BnglWriter::writeProtocol(const ast::Model& model) {
    std::ostringstream bngl;
    bngl << "begin protocol\n";
    for (const auto& action : model.getSimulationProtocol()) {
        const auto protocolActionName = [&] {
            if (action.name == "setparameter") return std::string("setParameter");
            if (action.name == "setconcentration") return std::string("setConcentration");
            if (action.name == "addconcentration") return std::string("addConcentration");
            if (action.name == "saveconcentrations") return std::string("saveConcentrations");
            if (action.name == "resetconcentrations") return std::string("resetConcentrations");
            if (action.name == "saveparameters") return std::string("saveParameters");
            if (action.name == "resetparameters") return std::string("resetParameters");
            if (action.name == "setvolume") return std::string("setVolume");
            if (action.name == "writexml") return std::string("writeXML");
            if (action.name == "writesbml") return std::string("writeSBML");
            if (action.name == "writesbmlmulti") return std::string("writeSBMLMulti");
            if (action.name == "writemodel") return std::string("writeModel");
            if (action.name == "writenetwork") return std::string("writeNetwork");
            if (action.name == "readfile") return std::string("readFile");
            if (action.name == "linearparametersensitivity") {
                return std::string("LinearParameterSensitivity");
            }
            return action.name;
        }();
        if (action.name == "setparameter" || action.name == "setconcentration" ||
            action.name == "addconcentration") {
            const auto target = action.arguments.find("target");
            const auto value = action.arguments.find("value");
            if (target == action.arguments.end() || value == action.arguments.end()) {
                throw std::runtime_error(
                    "Cannot serialize protocol action without target and value: " +
                    action.name);
            }
            bngl << "  " << protocolActionName << "(\"" << target->second << "\", "
                 << value->second << ")\n";
            continue;
        }
        bngl << "  " << protocolActionName << "({";
        bool first = true;
        for (const auto& [key, value] : action.arguments) {
            if (!first) bngl << ", ";
            first = false;
            bngl << key << "=>" << value;
        }
        bngl << "})\n";
    }
    bngl << "end protocol\n\n";
    return bngl.str();
}

} // namespace bng::io
