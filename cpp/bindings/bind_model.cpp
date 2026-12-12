#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cctype>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "ast/Model.hpp"
#include "ast/Parameter.hpp"
#include "ast/ParameterList.hpp"
#include "ast/Observable.hpp"
#include "ast/MoleculeType.hpp"
#include "ast/SeedSpecies.hpp"
#include "ast/BarrierPattern.hpp"
#include "ast/ReactionRule.hpp"
#include "ast/Function.hpp"
#include "ast/Compartment.hpp"
#include "ast/EnergyPattern.hpp"
#include "ast/Expression.hpp"
#include "ast/PopulationMap.hpp"

namespace py = pybind11;
using namespace bng::ast;

namespace {

std::string formatPatternWithScope(const SpeciesGraph& sg,
                                   const std::vector<std::string>& rawPatterns,
                                   std::size_t index) {
    std::string rendered = sg.toString();
    if (index >= rawPatterns.size()) return rendered;
    const std::string& raw = rawPatterns[index];
    const std::size_t first = raw.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return rendered;
    const std::size_t last = raw.find_last_not_of(" \t\r\n");
    const std::string trimmed = raw.substr(first, last - first + 1);
    if (trimmed.size() > 2 && trimmed[0] == '%' &&
        (std::isalpha(static_cast<unsigned char>(trimmed[1])) || trimmed[1] == '_')) {
        std::size_t end = 2;
        while (end < trimmed.size() &&
               (std::isalnum(static_cast<unsigned char>(trimmed[end])) || trimmed[end] == '_')) {
            ++end;
        }
        if (end < trimmed.size() && trimmed[end] == ':') {
            const std::size_t colonEnd =
                (end + 1 < trimmed.size() && trimmed[end + 1] == ':') ? end + 2 : end + 1;
            const std::string prefix = trimmed.substr(0, colonEnd);
            if (rendered.rfind(prefix, 0) != 0) {
                return prefix + rendered;
            }
        }
    }
    for (std::size_t pos = 0; pos + 1 < trimmed.size(); ++pos) {
        if (trimmed[pos] == '%' &&
            (std::isalpha(static_cast<unsigned char>(trimmed[pos + 1])) || trimmed[pos + 1] == '_')) {
            return trimmed;
        }
    }
    return rendered;
}

// Owning value snapshots for move-only AST types (ReactionRule, BarrierPattern).
// Returning copies prevents dangling raw pointers into Model's std::vector
// storage when execute(readFile) or other mutations replace model contents.
struct ReactionRuleSnapshot {
    std::string label;
    bool isBidirectional = false;
    bool hasDelay = false;
    std::optional<std::string> delayExpression;
    bool isNonConsuming = false;
    bool hasDrivingWork = false;
    std::string drivingWork;
    std::string ruleName;
    std::vector<std::string> reactantPatterns;
    std::vector<std::string> productPatterns;
    std::vector<std::string> rates;
    std::vector<std::string> modifiers;

    static ReactionRuleSnapshot from(const ReactionRule& rr) {
        ReactionRuleSnapshot snap;
        snap.label = rr.getLabel();
        snap.isBidirectional = rr.isBidirectional();
        if (rr.getDelayExpression().has_value()) {
            snap.hasDelay = true;
            snap.delayExpression = rr.getDelayExpression()->toString();
        }
        snap.isNonConsuming = rr.isNonConsuming();
        snap.hasDrivingWork = rr.hasDrivingWork();
        snap.drivingWork = rr.drivingWorkExpression().toString();
        snap.ruleName = rr.getRuleName();
        {
            const auto& patterns = rr.getReactantPatterns();
            const auto& raw = rr.getReactants();
            snap.reactantPatterns.reserve(patterns.size());
            for (std::size_t i = 0; i < patterns.size(); ++i) {
                snap.reactantPatterns.push_back(formatPatternWithScope(patterns[i], raw, i));
            }
        }
        {
            const auto& patterns = rr.getProductPatterns();
            const auto& raw = rr.getProducts();
            snap.productPatterns.reserve(patterns.size());
            for (std::size_t i = 0; i < patterns.size(); ++i) {
                snap.productPatterns.push_back(formatPatternWithScope(patterns[i], raw, i));
            }
        }
        {
            const auto& rateExprs = rr.getRates();
            snap.rates.reserve(rateExprs.size());
            for (const auto& expr : rateExprs) {
                snap.rates.push_back(expr.toBnglString());
            }
        }
        snap.modifiers = rr.getModifiers();
        return snap;
    }
};

struct BarrierPatternSnapshot {
    std::string label;
    std::string expression;
    bool hasExpression = false;
    ReactionRuleSnapshot transition;
    std::string reprText;

    static BarrierPatternSnapshot from(const BarrierPattern& bp) {
        BarrierPatternSnapshot snap;
        snap.label = bp.getLabel();
        snap.expression = bp.expression().toString();
        snap.hasExpression = bp.hasExpression();
        snap.transition = ReactionRuleSnapshot::from(bp.transition());
        snap.reprText = "<BarrierPattern " + bp.toString() + ">";
        return snap;
    }
};

} // anonymous namespace

void bind_model(py::module_& m) {

    py::class_<Expression>(m, "Expression")
        .def("__str__", &Expression::toString)
        .def("to_string", &Expression::toString)
        .def("to_bngl_string", &Expression::toBnglString);

    py::class_<Parameter>(m, "Parameter")
        .def_property_readonly("name", &Parameter::getName)
        .def_property_readonly("unit", &Parameter::getUnitName)
        .def_property_readonly("expression", &Parameter::getExpression,
                               py::return_value_policy::reference_internal)
        .def_property_readonly("value",
            [](const Parameter& p) -> py::object {
                if (p.hasValue()) return py::cast(p.getValue());
                return py::none();
            })
        .def("__repr__", [](const Parameter& p) {
            return "<Parameter '" + p.getName() + "'>";
        });

    py::class_<ParameterList>(m, "ParameterList")
        .def("__len__", &ParameterList::size)
        .def("__contains__", &ParameterList::contains)
        .def("__getitem__", [](const ParameterList& pl, const std::string& name) {
            return pl.get(name);
        })
        .def("all", [](const ParameterList& pl) { return pl.all(); })
        .def("evaluate_all", &ParameterList::evaluateAll, py::arg("t") = 0.0);

    py::class_<ComponentType>(m, "ComponentType")
        .def_readonly("name", &ComponentType::name)
        .def_readonly("allowed_states", &ComponentType::allowedStates);

    py::class_<MoleculeType>(m, "MoleculeType")
        .def_property_readonly("name", &MoleculeType::getName)
        .def_property_readonly("components", [](const MoleculeType& mt) {
            return mt.getComponents();
        })
        .def_property_readonly("is_population", &MoleculeType::isPopulation)
        .def("__repr__", [](const MoleculeType& mt) {
            return "<MoleculeType '" + mt.getName() + "'>";
        });

    py::class_<Observable>(m, "Observable")
        .def(py::init<std::string, std::string, std::vector<std::string>>(),
             py::arg("name"), py::arg("type"), py::arg("patterns"))
        .def_property_readonly("name", &Observable::getName)
        .def_property_readonly("type", &Observable::getType)
        .def_property_readonly("patterns", [](const Observable& o) {
            return o.getPatterns();
        })
        .def("__repr__", [](const Observable& o) {
            return "<Observable '" + o.getName() + "' type='" + o.getType() + "'>";
        });

    py::class_<SeedSpecies>(m, "SeedSpecies")
        .def_property_readonly("pattern", &SeedSpecies::getPattern)
        .def_property_readonly("unit", &SeedSpecies::getUnitName)
        .def_property_readonly("amount", &SeedSpecies::getAmount,
                               py::return_value_policy::reference_internal)
        .def_property_readonly("is_constant", &SeedSpecies::isConstant)
        .def_property_readonly("compartment", &SeedSpecies::getCompartment)
        .def("__repr__", [](const SeedSpecies& ss) {
            return "<SeedSpecies '" + ss.getPattern() + "'>";
        });

    py::class_<ReactionRuleSnapshot>(m, "ReactionRule")
        .def_readonly("label", &ReactionRuleSnapshot::label)
        .def_readonly("is_bidirectional", &ReactionRuleSnapshot::isBidirectional)
        .def_readonly("has_delay", &ReactionRuleSnapshot::hasDelay)
        .def_property_readonly("delay_expression", [](const ReactionRuleSnapshot& rule) -> py::object {
            if (rule.delayExpression.has_value()) {
                return py::cast(*rule.delayExpression);
            }
            return py::none();
        })
        .def_readonly("is_non_consuming", &ReactionRuleSnapshot::isNonConsuming)
        .def_readonly("has_driving_work", &ReactionRuleSnapshot::hasDrivingWork)
        .def_readonly("driving_work", &ReactionRuleSnapshot::drivingWork)
        .def_readonly("rule_name", &ReactionRuleSnapshot::ruleName)
        .def_readonly("reactant_patterns", &ReactionRuleSnapshot::reactantPatterns)
        .def_readonly("product_patterns", &ReactionRuleSnapshot::productPatterns)
        .def_readonly("rates", &ReactionRuleSnapshot::rates)
        .def_readonly("modifiers", &ReactionRuleSnapshot::modifiers)
        .def("__repr__", [](const ReactionRuleSnapshot& rr) {
            std::string label = rr.label;
            if (label.empty()) label = "(unnamed)";
            return "<ReactionRule '" + label + "'>";
        });

    py::class_<BarrierPatternSnapshot>(m, "BarrierPattern")
        .def_readonly("label", &BarrierPatternSnapshot::label)
        .def_readonly("expression", &BarrierPatternSnapshot::expression)
        .def_readonly("has_expression", &BarrierPatternSnapshot::hasExpression)
        .def_property_readonly("transition", [](const BarrierPatternSnapshot& bp) {
            return bp.transition;
        })
        .def("__repr__", [](const BarrierPatternSnapshot& bp) {
            return bp.reprText;
        });

    py::class_<Function>(m, "Function")
        .def_property_readonly("name", &Function::getName)
        .def_property_readonly("args", &Function::getArgs)
        .def_property_readonly("expression", &Function::getExpression,
                               py::return_value_policy::reference_internal)
        .def("__repr__", [](const Function& f) {
            return "<Function '" + f.getName() + "'>";
        });

    py::class_<Compartment>(m, "Compartment")
        .def_property_readonly("name", &Compartment::getName)
        .def_property_readonly("unit", &Compartment::getUnitName)
        .def_property_readonly("volume", &Compartment::getVolume)
        .def_property_readonly("dimension", &Compartment::getDimension)
        .def_property_readonly("parent", &Compartment::getParent)
        .def("__repr__", [](const Compartment& c) {
            return "<Compartment '" + c.getName() + "'>";
        });

    py::class_<EnergyPattern>(m, "EnergyPattern")
        .def_property_readonly("label", &EnergyPattern::getLabel)
        .def_property_readonly("pattern", &EnergyPattern::getPattern)
        .def_property_readonly("expression", &EnergyPattern::getExpression,
                               py::return_value_policy::reference_internal)
        .def("__repr__", [](const EnergyPattern& p) {
            return "<EnergyPattern '" + p.getPattern() + "'>";
        });

    py::class_<PopulationMap>(m, "PopulationMap")
        .def_readonly("label", &PopulationMap::label)
        .def_readonly("pattern", &PopulationMap::patternText)
        .def_readonly("function", &PopulationMap::populationFunction)
        .def_readonly("total_rate", &PopulationMap::totalRate)
        .def_readonly("args", &PopulationMap::functionArgs);

    py::class_<Action>(m, "Action")
        .def_readonly("name", &Action::name)
        .def_readonly("arguments", &Action::arguments)
        .def("__repr__", [](const Action& a) {
            return "<Action '" + a.name + "'>";
        });

    py::class_<Model, std::unique_ptr<Model>>(m, "Model")
        .def_property_readonly("parameters", [](const Model& m) {
            return m.getParameters().all();
        })
        .def_property_readonly("parameter_list",
            py::overload_cast<>(&Model::getParameters),
            py::return_value_policy::reference_internal)
        .def_property_readonly("molecule_types", [](const Model& m) {
            return m.getMoleculeTypes();
        })
        .def_property_readonly("seed_species", [](const Model& m) {
            return m.getSeedSpecies();
        })
        .def_property_readonly("observables", [](const Model& m) {
            return m.getObservables();
        })
        .def_property_readonly("reaction_rules", [](const Model& model) {
            std::vector<ReactionRuleSnapshot> result;
            const auto& rules = model.getReactionRules();
            result.reserve(rules.size());
            for (const auto& rule : rules) {
                result.push_back(ReactionRuleSnapshot::from(rule));
            }
            return result;
        })
        .def_property_readonly("functions", [](const Model& m) {
            return m.getFunctions();
        })
        .def_property_readonly("energy_patterns", [](const Model& m) {
            return m.getEnergyPatterns();
        })
        .def_property_readonly("barrier_patterns", [](const Model& model) {
            std::vector<BarrierPatternSnapshot> result;
            const auto& patterns = model.getBarrierPatterns();
            result.reserve(patterns.size());
            for (const auto& bp : patterns) {
                result.push_back(BarrierPatternSnapshot::from(bp));
            }
            return result;
        })
        .def_property_readonly("population_maps", [](const Model& m) {
            return m.getPopulationMaps();
        })
        .def_property_readonly("compartments", [](const Model& m) {
            return m.getCompartments();
        })
        .def_property_readonly("actions", [](const Model& m) {
            return m.getActions();
        })
        .def_property_readonly("protocol_actions", [](const Model& m) {
            return m.getSimulationProtocol();
        })
        .def_property_readonly("model_name", &Model::getModelName)
        .def_property_readonly("version", &Model::getVersion)
        .def_property_readonly("substance_units", &Model::getSubstanceUnits)
        .def_property_readonly("unit_defaults", &Model::getUnitDefaults)
        .def_property_readonly("unit_definitions", [](const Model& model) {
            py::list result;
            for (const auto& def : model.getUnitSystem().definitions()) {
                if (!def.builtin) {
                    py::dict d;
                    d["name"] = def.id;
                    d["expression"] = def.expression;
                    result.append(std::move(d));
                }
            }
            return result;
        })
        .def_property_readonly("options", &Model::getOptions)
        .def_property_readonly("num_events", [](const Model& m) {
            return m.getEvents().size();
        })
        .def("set_model_name", &Model::setModelName, py::arg("name"))
        .def("addObservable", &Model::addObservable, py::arg("observable"))
        .def("define_unit", &Model::defineUnit,
             py::arg("name"), py::arg("expression"))
        .def("set_unit_default", &Model::setUnitDefault,
             py::arg("role"), py::arg("unit"))
        .def("set_parameter", [](Model& model, const std::string& name, double value) {
            auto params = model.getParameters();
            if (!params.contains(name)) {
                throw py::key_error("Parameter '" + name + "' not found");
            }
            // Replace only the targeted parameter with a literal-value expression so
            // evaluateAll() picks up the new value while leaving unrelated and
            // dependent parameter expressions intact.
            Parameter replacement(name, Expression::number(value));
            const auto& previous = params.get(name);
            if (previous.hasUnit()) {
                replacement.setUnit(*previous.getUnit(), previous.getUnitName());
            }
            params.add(std::move(replacement));
            model.updateParameters(std::move(params));
        })
        .def("set_parameter_expression", [](Model& model, const std::string& name, const Expression& expr) {
            auto params = model.getParameters();
            if (!params.contains(name)) {
                throw py::key_error("Parameter '" + name + "' not found");
            }
            Parameter replacement(name, expr);
            const auto& previous = params.get(name);
            if (previous.hasUnit()) {
                replacement.setUnit(*previous.getUnit(), previous.getUnitName());
            }
            params.add(std::move(replacement));
            model.updateParameters(std::move(params));
        }, py::arg("name"), py::arg("expression"))
        .def("snapshot_parameters", [](const Model& model) {
            return model.getParameters();
        })
        .def("restore_parameters", [](Model& model, const ParameterList& snapshot) {
            auto restored = snapshot;
            restored.bumpVersionsAtLeast(model.getParameters());
            model.updateParameters(std::move(restored));
        }, py::arg("parameters"))
        .def("get_parameter", [](const Model& m, const std::string& name) {
            return m.getParameters().get(name);
        })
        .def("__repr__", [](const Model& model) {
            std::string name = model.getModelName();
            if (name.empty()) name = "(unnamed)";
            return "<Model '" + name + "' rules=" +
                   std::to_string(model.getReactionRules().size()) +
                   " species=" + std::to_string(model.getSeedSpecies().size()) + ">";
        });
}
