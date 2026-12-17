#include "ast/EventSupport.hpp"
#include "CompiledModel.hpp"

#include "energy/BarrierCompiler.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include <cctype>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "ast/Model.hpp"
#include "UnitAnalysis.hpp"

namespace bng::compile {

void requireNoNativeEvents(const ast::Model& model, const std::string& consumer) {
    if (model.getEventFormatVersion()) {
        throw std::runtime_error(std::string(ast::kUnsupportedEventExecutionMessage) +
                                 ": " + consumer + " does not preserve native events");
    }
}


namespace {

std::string lower(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return value;
}

void addDiagnostic(std::vector<Diagnostic>& diagnostics,
                   ValidationCategory category,
                   const std::string& entity,
                   const std::string& message) {
    Diagnostic diagnostic;
    diagnostic.code = DiagnosticCode::InvalidModel;
    diagnostic.severity = Severity::Error;
    diagnostic.category = category;
    diagnostic.entity = entity;
    diagnostic.message = message;
    diagnostics.push_back(std::move(diagnostic));
}

ObservableKind observableKind(const std::string& type) {
    const auto value = lower(type);
    if (value == "molecules" || value == "molecule") return ObservableKind::Molecules;
    if (value == "species") return ObservableKind::Species;
    if (value == "counter") return ObservableKind::Counter;
    return ObservableKind::Unknown;
}

PopulationMapKind populationMapKind(const std::string& name) {
    const auto value = lower(name);
    if (value == "lumped") return PopulationMapKind::Lumped;
    if (!name.empty()) return PopulationMapKind::Function;
    return PopulationMapKind::Unknown;
}

std::vector<units::UnitDefinition> authoredUnitDefinitions(const ast::Model& model) {
    std::vector<units::UnitDefinition> result;
    for (const auto& definition : model.getUnitSystem().definitions()) {
        if (!definition.builtin) result.push_back(definition);
    }
    return result;
}

using FunctionExpressionRoot =
    std::pair<std::string, const ResolvedExpression*>;

void validateFunctionExpressions(
    std::vector<CompiledFunction>& functions,
    const std::vector<FunctionExpressionRoot>& roots,
    std::vector<Diagnostic>& diagnostics) {
    using ArgumentKind = FunctionArgumentKind;
    using ExpressionKind = ResolvedExpressionKind;

    std::vector<std::vector<std::optional<ArgumentKind>>> directConstraints;
    directConstraints.reserve(functions.size());
    for (const auto& function : functions) {
        directConstraints.emplace_back(function.arguments.size());
    }
    std::set<std::string> conflictingFormals;
    auto constrainFormal = [&](std::size_t functionIndex,
                               const std::string& localName,
                               ArgumentKind expected,
                               auto& conflicts,
                               auto& constraints) {
        const auto& formals = functions[functionIndex].arguments;
        const auto found = std::find(formals.begin(), formals.end(), localName);
        if (found == formals.end()) return;
        const auto index = static_cast<std::size_t>(std::distance(formals.begin(), found));
        auto& current = constraints[functionIndex][index];
        if (current.has_value() && *current != expected) {
            conflicts.insert(functions[functionIndex].name + "." + localName);
        } else {
            current = expected;
        }
    };

    // Seed the type inference with uses that do not depend on another
    // function's signature. Local observable arguments are scope names;
    // ordinary expression operands are numeric. Calls are propagated below.
    std::function<void(std::size_t, const ResolvedExpression&)> inferDirect;
    inferDirect = [&](std::size_t functionIndex,
                      const ResolvedExpression& expression) {
        if (expression.kind == ExpressionKind::LocalRef) {
            constrainFormal(functionIndex, expression.localName,
                            ArgumentKind::Numeric, conflictingFormals,
                            directConstraints);
            return;
        }
        if (expression.kind == ExpressionKind::FunctionRef) {
            // A bare LocalRef actual may be either a scope or a number
            // depending on the callee's signature (resolved in inferCalls).
            // Any non-LocalRef actual (such as `Ap(x)` or `x + 1`) is
            // unambiguously a numeric expression whose subexpressions
            // constrain caller formals independently of the callee.
            for (const auto& argument : expression.arguments) {
                if (argument.kind != ExpressionKind::LocalRef) {
                    inferDirect(functionIndex, argument);
                }
            }
            return;
        }
        if (expression.kind == ExpressionKind::ObservableRef &&
            !expression.arguments.empty()) {
            for (const auto& argument : expression.arguments) {
                if (argument.kind == ExpressionKind::LocalRef) {
                    constrainFormal(functionIndex, argument.localName,
                                    ArgumentKind::LocalScope, conflictingFormals,
                                    directConstraints);
                }
            }
            return;
        }
        for (const auto& argument : expression.arguments) {
            inferDirect(functionIndex, argument);
        }
    };
    for (std::size_t index = 0; index < functions.size(); ++index) {
        inferDirect(index, functions[index].expression);
    }

    // An otherwise-unused formal has no type evidence in its body. Preserve
    // the established local-function form in that case by inferring its kind
    // from the typed actual at a model call site: a bare LocalRef is a scope,
    // while every other expression is numeric. Body evidence takes
    // precedence, so passing a bare scope to a numeric formal is still an
    // error.
    auto inferredConstraints = directConstraints;
    std::function<void(const ResolvedExpression&)> inferRootCalls;
    inferRootCalls = [&](const ResolvedExpression& expression) {
        if (expression.kind == ExpressionKind::FunctionRef &&
            expression.symbol.has_value() &&
            expression.symbol->kind == SymbolKind::Function &&
            expression.symbol->index < functions.size()) {
            const auto targetIndex = expression.symbol->index;
            const auto count = std::min(functions[targetIndex].arguments.size(),
                                        expression.arguments.size());
            for (std::size_t index = 0; index < count; ++index) {
                if (!directConstraints[targetIndex][index].has_value()) {
                    const auto actualKind =
                        expression.arguments[index].kind == ExpressionKind::LocalRef
                            ? ArgumentKind::LocalScope
                            : ArgumentKind::Numeric;
                    auto& constraint = inferredConstraints[targetIndex][index];
                    if (!constraint.has_value()) {
                        constraint = actualKind;
                    } else if (*constraint != actualKind) {
                        conflictingFormals.insert(
                            functions[targetIndex].name + "." +
                            functions[targetIndex].arguments[index]);
                    }
                }
            }
        }
        for (const auto& argument : expression.arguments) inferRootCalls(argument);
    };
    for (const auto& [entity, expression] : roots) {
        (void)entity;
        if (expression != nullptr) inferRootCalls(*expression);
    }

    const auto applyConstraints = [&](
        const std::vector<std::vector<std::optional<ArgumentKind>>>& constraints) {
        for (std::size_t functionIndex = 0; functionIndex < functions.size();
             ++functionIndex) {
            auto& kinds = functions[functionIndex].argumentKinds;
            kinds.resize(functions[functionIndex].arguments.size(),
                         ArgumentKind::Numeric);
            for (std::size_t argumentIndex = 0; argumentIndex < kinds.size();
                 ++argumentIndex) {
                kinds[argumentIndex] = constraints[functionIndex][argumentIndex]
                    .value_or(ArgumentKind::Numeric);
            }
        }
    };
    applyConstraints(inferredConstraints);

    // Propagate scope requirements through nested user-function calls until
    // signatures stabilize (for example, wrapper(x) = gate(x, k)).
    for (std::size_t pass = 0; pass <= functions.size(); ++pass) {
        auto constraints = inferredConstraints;
        std::set<std::string> passConflicts;
        std::function<void(std::size_t, const ResolvedExpression&)> inferCalls;
        inferCalls = [&](std::size_t functionIndex,
                         const ResolvedExpression& expression) {
            if (expression.kind == ExpressionKind::LocalRef) {
                constrainFormal(functionIndex, expression.localName,
                                ArgumentKind::Numeric, passConflicts, constraints);
                return;
            }
            if (expression.kind == ExpressionKind::FunctionRef) {
                if (!expression.symbol.has_value() ||
                    expression.symbol->kind != SymbolKind::Function ||
                    expression.symbol->index >= functions.size()) return;
                const auto targetIndex = expression.symbol->index;
                const auto& target = functions[targetIndex];
                const auto count = std::min(target.argumentKinds.size(),
                                            expression.arguments.size());
                for (std::size_t index = 0; index < count; ++index) {
                    const auto& actual = expression.arguments[index];
                    const auto targetConstraint = constraints[targetIndex][index];
                    if (targetConstraint == ArgumentKind::LocalScope) {
                        if (actual.kind == ExpressionKind::LocalRef) {
                            constrainFormal(functionIndex, actual.localName,
                                            ArgumentKind::LocalScope, passConflicts,
                                            constraints);
                        }
                    } else if (targetConstraint == ArgumentKind::Numeric) {
                        inferCalls(functionIndex, actual);
                    } else if (actual.kind == ExpressionKind::LocalRef) {
                        const auto& callerArguments = functions[functionIndex].arguments;
                        const auto callerFormal = std::find(
                            callerArguments.begin(), callerArguments.end(),
                            actual.localName);
                        if (callerFormal != callerArguments.end()) {
                            const auto callerIndex = static_cast<std::size_t>(
                                std::distance(callerArguments.begin(), callerFormal));
                            const auto callerConstraint = constraints[functionIndex][callerIndex];
                            if (callerConstraint.has_value()) {
                                auto& current = constraints[targetIndex][index];
                                if (!current.has_value()) current = *callerConstraint;
                            }
                        }
                    } else {
                        // Non-LocalRef actuals (e.g. `Ap(x)` or `h(x)`) are
                        // numeric expressions even when the callee formal is
                        // unused; recurse so nested calls and local
                        // observables still constrain the caller's formals.
                        inferCalls(functionIndex, actual);
                    }
                }
                return;
            }
            if (expression.kind == ExpressionKind::ObservableRef &&
                !expression.arguments.empty()) {
                for (const auto& argument : expression.arguments) {
                    if (argument.kind == ExpressionKind::LocalRef) {
                        constrainFormal(functionIndex, argument.localName,
                                        ArgumentKind::LocalScope, passConflicts,
                                        constraints);
                    }
                }
                return;
            }
            for (const auto& argument : expression.arguments) {
                inferCalls(functionIndex, argument);
            }
        };
        for (std::size_t index = 0; index < functions.size(); ++index) {
            inferCalls(index, functions[index].expression);
        }

        const auto previous = [&]() {
            std::vector<std::vector<ArgumentKind>> result;
            result.reserve(functions.size());
            for (const auto& function : functions) result.push_back(function.argumentKinds);
            return result;
        }();
        const bool constraintsChanged = constraints != inferredConstraints;
        applyConstraints(constraints);
        bool changed = false;
        for (std::size_t index = 0; index < functions.size(); ++index) {
            changed = changed || previous[index] != functions[index].argumentKinds;
        }
        inferredConstraints = std::move(constraints);
        if (!changed && !constraintsChanged) {
            conflictingFormals.insert(passConflicts.begin(), passConflicts.end());
            break;
        }
    }

    for (const auto& formal : conflictingFormals) {
        addDiagnostic(diagnostics, ValidationCategory::Expressions, formal,
                      "function argument is used as both a numeric value and a local scope");
    }

    // Reject recursive dependencies explicitly, including mutual recursion.
    std::vector<unsigned char> visitState(functions.size(), 0);
    std::vector<std::size_t> stack;
    std::set<std::string> reportedCycles;
    std::function<void(std::size_t)> visitFunction;
    visitFunction = [&](std::size_t index) {
        visitState[index] = 1;
        stack.push_back(index);
        std::function<void(const ResolvedExpression&)> visitExpression;
        visitExpression = [&](const ResolvedExpression& expression) {
            if (expression.kind == ExpressionKind::FunctionRef &&
                expression.symbol.has_value() &&
                expression.symbol->kind == SymbolKind::Function &&
                expression.symbol->index < functions.size()) {
                const auto target = expression.symbol->index;
                if (visitState[target] == 0) {
                    visitFunction(target);
                } else if (visitState[target] == 1) {
                    const auto begin = std::find(stack.begin(), stack.end(), target);
                    std::ostringstream cycle;
                    for (auto position = begin; position != stack.end(); ++position) {
                        if (position != begin) cycle << " -> ";
                        cycle << functions[*position].name;
                    }
                    cycle << " -> " << functions[target].name;
                    const auto message = cycle.str();
                    if (reportedCycles.insert(message).second) {
                        addDiagnostic(diagnostics, ValidationCategory::Expressions,
                                      functions[index].name,
                                      "recursive function dependency: " + message);
                    }
                }
            }
            for (const auto& argument : expression.arguments) visitExpression(argument);
        };
        visitExpression(functions[index].expression);
        stack.pop_back();
        visitState[index] = 2;
    };
    for (std::size_t index = 0; index < functions.size(); ++index) {
        if (visitState[index] == 0) visitFunction(index);
    }

    const auto localReferenceMatchesKind = [&](const ResolvedExpression& current,
                                               ArgumentKind expected,
                                               const std::optional<std::size_t>& caller) {
        if (!caller.has_value()) return expected == ArgumentKind::LocalScope;
        const auto& callerFunction = functions[*caller];
        const auto formal = std::find(callerFunction.arguments.begin(),
                                      callerFunction.arguments.end(),
                                      current.localName);
        if (formal == callerFunction.arguments.end()) return false;
        const auto index = static_cast<std::size_t>(std::distance(
            callerFunction.arguments.begin(), formal));
        return callerFunction.argumentKinds[index] == expected;
    };
    const auto localReferencesMatchKind = [&](
        const ResolvedExpression& expression, ArgumentKind expected,
        const std::optional<std::size_t>& caller) {
        std::function<bool(const ResolvedExpression&)> visit;
        visit = [&](const ResolvedExpression& current) {
            if (current.kind == ExpressionKind::LocalRef) {
                return localReferenceMatchesKind(current, expected, caller);
            }
            if (current.kind == ExpressionKind::FunctionRef) return true;
            if (current.kind == ExpressionKind::ObservableRef &&
                !current.arguments.empty()) {
                return current.arguments.size() == 1 &&
                       current.arguments.front().kind == ExpressionKind::LocalRef &&
                       localReferenceMatchesKind(current.arguments.front(),
                                                 ArgumentKind::LocalScope, caller) &&
                       expected == ArgumentKind::Numeric;
            }
            return std::all_of(current.arguments.begin(), current.arguments.end(),
                               [&](const auto& argument) { return visit(argument); });
        };
        return visit(expression);
    };
    std::function<void(const ResolvedExpression&, const std::string&,
                       const std::optional<std::size_t>&)> validateCalls;
    validateCalls = [&](const ResolvedExpression& expression,
                        const std::string& entity,
                        const std::optional<std::size_t>& caller) {
        if (expression.kind == ExpressionKind::ObservableRef &&
            !expression.arguments.empty() &&
            (expression.arguments.size() != 1 ||
             expression.arguments.front().kind != ExpressionKind::LocalRef ||
             !localReferencesMatchKind(expression.arguments.front(),
                                       ArgumentKind::LocalScope, caller))) {
            addDiagnostic(diagnostics, ValidationCategory::Expressions, entity,
                          "local observable calls require exactly one local-scope argument");
        }
        if (expression.kind == ExpressionKind::FunctionRef) {
            if (!expression.symbol.has_value() ||
                expression.symbol->kind != SymbolKind::Function ||
                expression.symbol->index >= functions.size()) {
                addDiagnostic(diagnostics, ValidationCategory::Expressions, entity,
                              "function call has no valid compiled function declaration");
            } else {
                const auto& function = functions[expression.symbol->index];
                if (expression.arguments.size() != function.arguments.size()) {
                    addDiagnostic(diagnostics, ValidationCategory::Expressions,
                                  function.name,
                                  "function call has incompatible arity: expected " +
                                      std::to_string(function.arguments.size()) +
                                      " arguments, received " +
                                      std::to_string(expression.arguments.size()));
                } else {
                    const auto count = std::min(function.argumentKinds.size(),
                                                expression.arguments.size());
                    for (std::size_t index = 0; index < count; ++index) {
                        const auto& actual = expression.arguments[index];
                        if (function.argumentKinds[index] == ArgumentKind::LocalScope &&
                            (actual.kind != ExpressionKind::LocalRef ||
                             !localReferencesMatchKind(
                                 actual, ArgumentKind::LocalScope, caller))) {
                            addDiagnostic(diagnostics, ValidationCategory::Expressions,
                                          function.name,
                                          "local-scope argument '" +
                                              function.arguments[index] +
                                              "' must be passed a local scope name");
                        } else if (function.argumentKinds[index] ==
                                       ArgumentKind::Numeric &&
                                   !localReferencesMatchKind(
                                       actual, ArgumentKind::Numeric, caller)) {
                            addDiagnostic(diagnostics, ValidationCategory::Expressions,
                                          function.name,
                                          "numeric argument '" +
                                              function.arguments[index] +
                                              "' cannot be passed a local scope");
                        }
                    }
                }
            }
        }
        for (const auto& argument : expression.arguments) {
            validateCalls(argument, entity, caller);
        }
    };
    for (std::size_t index = 0; index < functions.size(); ++index) {
        validateCalls(functions[index].expression, functions[index].name, index);
    }
    for (const auto& [entity, expression] : roots) {
        if (expression != nullptr) validateCalls(*expression, entity, std::nullopt);
    }
}

void recordResolvedUnitReference(ModelMetadata& metadata, const ast::Model& model,
                                 const std::string& authored,
                                 const units::Unit& unit) {
    if (authored.empty()) return;
    const bool namedDefinition = model.getUnitSystem().find(authored) != nullptr;
    metadata.resolvedUnitReferences.try_emplace(
        authored, ResolvedUnitReference{unit, namedDefinition});
}

std::optional<units::Unit> defaultUnit(const ast::Model& model,
                                       const std::string& role) {
    const auto found = model.getUnitDefaults().find(role);
    if (found == model.getUnitDefaults().end()) return std::nullopt;
    const auto parsed = model.getUnitSystem().parse(found->second);
    return parsed ? parsed.unit : std::nullopt;
}

std::optional<ObservablePatternSource> splitObservablePatternImpl(
    const std::string& source, std::string& error) {
    ObservablePatternSource result;
    result.pattern = source;
    int depth = 0;
    std::size_t relationPos = std::string::npos;
    std::string relation;
    for (std::size_t i = 0; i < source.size(); ++i) {
        const char c = source[i];
        if (c == '(') { ++depth; continue; }
        if (c == ')') { --depth; continue; }
        if (depth != 0) continue;
        if (i + 1 < source.size()) {
            const auto two = source.substr(i, 2);
            if (two == "==" || two == "!=" || two == ">=" || two == "<=") {
                relationPos = i; relation = two; break;
            }
        }
        if (c == '>' || c == '<') { relationPos = i; relation.assign(1, c); break; }
    }
    if (depth != 0) { error = "unbalanced parentheses"; return std::nullopt; }
    if (relationPos == std::string::npos) return result;

    auto trim = [](std::string value) {
        const auto first = value.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) return std::string{};
        const auto last = value.find_last_not_of(" \t\r\n");
        return value.substr(first, last - first + 1);
    };
    result.pattern = trim(source.substr(0, relationPos));
    result.relation = relation;
    const auto rhs = trim(source.substr(relationPos + relation.size()));
    if (result.pattern.empty() || rhs.empty()) {
        error = "missing pattern or comparison quantity"; return std::nullopt;
    }
    try {
        std::size_t consumed = 0;
        const long long value = std::stoll(rhs, &consumed, 10);
        if (consumed != rhs.size() || value < std::numeric_limits<int>::min() ||
            value > std::numeric_limits<int>::max()) {
            error = "comparison quantity is not an integer"; return std::nullopt;
        }
        result.quantity = static_cast<int>(value);
    } catch (...) {
        error = "comparison quantity is not an integer"; return std::nullopt;
    }
    // BNGL accepts a bare molecule type in a stoichiometric term (`R==2`).
    // Normalize that spelling to the ordinary empty-site structural pattern.
    if (result.pattern.find('(') == std::string::npos) result.pattern += "()";
    return result;
}

} // namespace

std::optional<ObservablePatternSource> splitObservablePattern(
    const std::string& source, std::string& error) {
    return splitObservablePatternImpl(source, error);
}

bool observablePatternCountMatches(std::size_t count, const std::string& relation,
                                  int quantity) {
    const auto value = static_cast<long long>(count);
    if (relation.empty()) return count > 0;
    if (relation == "==") return value == quantity;
    if (relation == "!=") return value != quantity;
    if (relation == "<") return value < quantity;
    if (relation == "<=") return value <= quantity;
    if (relation == ">") return value > quantity;
    if (relation == ">=") return value >= quantity;
    throw std::runtime_error("unsupported observable relation: " + relation);
}

std::optional<StateId> CompiledComponentType::resolveState(const std::string& name) const {
    const auto found = std::find(stateNames.begin(), stateNames.end(), name);
    if (found == stateNames.end()) return std::nullopt;
    return StateId{id, static_cast<std::size_t>(std::distance(stateNames.begin(), found))};
}

const CompiledComponentType* CompiledMoleculeType::component(ComponentTypeId requested) const noexcept {
    if (requested.moleculeType != id || requested.index >= components.size()) return nullptr;
    return &components[requested.index];
}

const CompiledComponentType* CompiledMoleculeType::findComponent(const std::string& requested) const noexcept {
    const auto found = std::find_if(components.begin(), components.end(), [&](const auto& component) {
        return component.name == requested;
    });
    return found == components.end() ? nullptr : &*found;
}

CompiledModel::CompiledModel(const ast::Model& model)
    : metadata_{model.getModelName(), model.getVersion(), model.getSubstanceUnits(),
                model.getOptions(), model.getUnitDefaults(), authoredUnitDefinitions(model)},
      features_(featuresUsed(model)),
      symbols_(SymbolTable::fromModel(model)),
      diagnostics_(symbols_.diagnostics()) {
    metadata_.hasNativeEvents = model.getEventFormatVersion().has_value();

    for (const auto& definition : model.getUnitSystem().definitions()) {
        metadata_.resolvedUnitReferences.try_emplace(
            definition.id, ResolvedUnitReference{definition.unit, true});
    }
    for (const auto& [_, authored] : model.getUnitDefaults()) {
        const auto parsed = model.getUnitSystem().parse(authored);
        if (parsed) recordResolvedUnitReference(metadata_, model, authored, *parsed.unit);
    }
    for (const auto& parameter : model.getParameters().all()) {
        if (parameter.hasUnit()) {
            recordResolvedUnitReference(metadata_, model, parameter.getUnitName(),
                                        *parameter.getUnit());
        }
    }
    for (const auto& compartment : model.getCompartments()) {
        if (compartment.hasUnit()) {
            recordResolvedUnitReference(metadata_, model, compartment.getUnitName(),
                                        *compartment.getUnit());
        }
    }
    for (const auto& seed : model.getSeedSpecies()) {
        if (seed.hasUnit()) {
            recordResolvedUnitReference(metadata_, model, seed.getUnitName(), *seed.getUnit());
        }
    }

    try {
        ast::validateNativeEventSubset(model);
    } catch (const std::exception& error) {
        Diagnostic diagnostic;
        diagnostic.code = DiagnosticCode::UnsupportedFeature;
        diagnostic.severity = Severity::Error;
        diagnostic.category = ValidationCategory::BackendCapability;
        diagnostic.entity = "bng3_events";
        diagnostic.message = error.what();
        diagnostics_.push_back(std::move(diagnostic));
    }

    for (const auto& event : model.getEvents()) {
        const auto resolve = [&](const ast::Expression& value) {
            const auto compiled = CompiledRateLaw::compile(value, symbols_);
            diagnostics_.insert(diagnostics_.end(), compiled.diagnostics().begin(),
                                compiled.diagnostics().end());
            return compiled.resolvedExpression();
        };
        CompiledEvent compiled;
        compiled.id = event.id;
        compiled.trigger = resolve(event.trigger);
        compiled.initialValue = event.initialValue;
        compiled.persistent = event.persistent;
        compiled.useValuesFromTriggerTime = event.useValuesFromTriggerTime;
        if (event.delay) compiled.delay = resolve(*event.delay);
        if (event.priority) compiled.priority = resolve(*event.priority);
        for (const auto& assignment : event.assignments) {
            compiled.assignments.push_back({assignment.target, resolve(assignment.value)});
        }
        events_.push_back(std::move(compiled));
    }

    const auto unitAnalysis = analyzeUnits(model);
    diagnostics_.insert(diagnostics_.end(), unitAnalysis.diagnostics.begin(),
                        unitAnalysis.diagnostics.end());

    parameters_.reserve(model.getParameters().size());
    for (std::size_t index = 0; index < model.getParameters().all().size(); ++index) {
        const auto& parameter = model.getParameters().all()[index];
        auto expression = CompiledRateLaw::compile(parameter.getExpression(), symbols_);
        diagnostics_.insert(diagnostics_.end(), expression.diagnostics().begin(),
                            expression.diagnostics().end());
        CompiledParameter compiled;
        compiled.id = ParameterId::fromDenseIndex(index);
        compiled.index = index;
        compiled.name = parameter.getName();
        compiled.sourceExpression = parameter.getExpression().toString();
        compiled.expression = expression.resolvedExpression();
        compiled.timeDependent =
            model.getParameters().isTimeDependent(parameter.getName());
        try {
            compiled.constantValue = model.getParameters().evaluate(parameter.getName(), 0.0);
        } catch (const std::exception&) {
            if (parameter.hasValue()) compiled.constantValue = parameter.getValue();
        }
        if (parameter.hasUnit()) {
            compiled.declaredUnit = parameter.getUnit();
            compiled.unitName = parameter.getUnitName();
        }
        const auto inferred = unitAnalysis.inferredParameters.find(parameter.getName());
        if (inferred != unitAnalysis.inferredParameters.end()) {
            compiled.inferredUnit = inferred->second;
            if (compiled.unitName.empty()) compiled.unitName = units::formatUnit(inferred->second);
        }
        const auto& normalizedUnit = compiled.inferredUnit.has_value()
                                         ? compiled.inferredUnit
                                         : compiled.declaredUnit;
        if (compiled.constantValue.has_value() && normalizedUnit.has_value()) {
            const double normalized = *compiled.constantValue * normalizedUnit->factor;
            if (std::isfinite(normalized)) compiled.normalizedValue = normalized;
        }
        parameters_.push_back(std::move(compiled));
    }

    moleculeTypes_.reserve(model.getMoleculeTypes().size());
    for (std::size_t index = 0; index < model.getMoleculeTypes().size(); ++index) {
        const auto& molecule = model.getMoleculeTypes()[index];
        CompiledMoleculeType compiled;
        compiled.id = MoleculeTypeId::fromDenseIndex(index);
        compiled.index = index;
        compiled.name = molecule.getName();
        compiled.population = molecule.isPopulation();
        compiled.components.reserve(molecule.getComponents().size());
        for (std::size_t componentIndex = 0;
             componentIndex < molecule.getComponents().size(); ++componentIndex) {
            const auto& component = molecule.getComponents()[componentIndex];
            compiled.components.push_back(CompiledComponentType{
                ComponentTypeId{compiled.id, componentIndex},
                component.name,
                component.allowedStates});
        }
        moleculeTypes_.push_back(std::move(compiled));
    }

    compartments_.reserve(model.getCompartments().size());
    for (std::size_t index = 0; index < model.getCompartments().size(); ++index) {
        const auto& compartment = model.getCompartments()[index];
        CompiledCompartment compiled;
        compiled.id = CompartmentId::fromDenseIndex(index);
        compiled.index = index;
        compiled.name = compartment.getName();
        compiled.volume = compartment.getVolume();
        compiled.volumeTimeDependent = compartment.isVolumeTimeDependent();
        compiled.dimension = compartment.getDimension();
        compiled.parentName = compartment.getParent();
        if (const auto& expression = compartment.getVolumeExpression();
            expression.has_value()) {
            for (const auto& dep : expression->getDependencies()) {
                if (symbols_.resolveParameter(dep).has_value() &&
                    symbols_.resolveObservable(dep).has_value()) {
                    addDiagnostic(diagnostics_, ValidationCategory::Symbols, dep,
                                  "ambiguous reference to '" + dep +
                                      "': parameter collides with observable of the same name");
                }
            }
            if (expression->kind() == ast::ExpressionKind::Identifier &&
                model.getParameters().contains(expression->name())) {
                compiled.volumeParameterName = expression->name();
            } else if (!compartment.isVolumeTimeDependent() &&
                       !expression->getDependencies().empty()) {
                compiled.volumeExpression = *expression;
            }
        }
        if (compartment.hasUnit()) {
            compiled.declaredUnit = compartment.getUnit();
            compiled.unitName = compartment.getUnitName();
            const double normalized = compiled.volume * compartment.getUnit()->factor;
            if (std::isfinite(normalized)) compiled.normalizedVolume = normalized;
        } else if (unitAnalysis.enabled) {
            std::string defaultRole = "volumeUnits";
            if (compiled.dimension == 2 &&
                model.getUnitDefaults().count("areaUnits") != 0) {
                defaultRole = "areaUnits";
            } else if (compiled.dimension == 1 &&
                       model.getUnitDefaults().count("lengthUnits") != 0) {
                defaultRole = "lengthUnits";
            }
            if (const auto unit = defaultUnit(model, defaultRole)) {
                compiled.declaredUnit = unit;
                compiled.unitName = model.getUnitDefaults().at(defaultRole);
                const double normalized = compiled.volume * unit->factor;
                if (std::isfinite(normalized)) compiled.normalizedVolume = normalized;
            }
        }
        if (!compiled.parentName.empty()) {
            compiled.parent = symbols_.resolveCompartment(compiled.parentName);
            if (!compiled.parent.has_value()) {
                addDiagnostic(diagnostics_, ValidationCategory::InternalStructure, compiled.name,
                              "unknown parent compartment '" + compiled.parentName + "'");
            }
        }
        compartments_.push_back(std::move(compiled));
    }

    rules_.reserve(model.getReactionRules().size());
    for (std::size_t index = 0; index < model.getReactionRules().size(); ++index) {
        auto compiled = CompiledRule::compile(
            model.getReactionRules()[index], model, symbols_, &diagnostics_);
        const auto& sourceRates = model.getReactionRules()[index].getRates();
        const auto annotateRate = [&](CompiledRateLaw& rate,
                                      const ast::Expression& source) {
            const auto inferred = unitAnalysis.inferredExpressions.find(source.toString());
            if (inferred != unitAnalysis.inferredExpressions.end()) {
                rate.unit = inferred->second;
                rate.unitName = units::formatUnit(inferred->second);
            }
        };
        for (std::size_t rateIndex = 0;
             rateIndex < compiled.rateLaws_.size() && rateIndex < sourceRates.size();
             ++rateIndex) {
            annotateRate(compiled.rateLaws_[rateIndex], sourceRates[rateIndex]);
        }
        if (compiled.forward_.rateLaw.has_value() && !sourceRates.empty()) {
            annotateRate(*compiled.forward_.rateLaw, sourceRates.front());
        }
        if (compiled.reverse_.has_value() && compiled.reverse_->rateLaw.has_value() &&
            !sourceRates.empty()) {
            const auto reverseIndex = sourceRates.size() > 1 ? 1u : 0u;
            annotateRate(*compiled.reverse_->rateLaw, sourceRates[reverseIndex]);
        }
        compiled.setId(ReactionRuleId::fromDenseIndex(index));
        rules_.push_back(std::move(compiled));
    }

    functions_.reserve(model.getFunctions().size());
    for (std::size_t index = 0; index < model.getFunctions().size(); ++index) {
        const auto& function = model.getFunctions()[index];
        const auto compiled = CompiledRateLaw::compile(
            function.getExpression(), symbols_, function.getArgs(),
            model.getFunctions());
        diagnostics_.insert(diagnostics_.end(), compiled.diagnostics().begin(),
                            compiled.diagnostics().end());
        functions_.push_back(CompiledFunction{
            FunctionId::fromDenseIndex(index), function.getName(), function.getArgs(),
            std::vector<FunctionArgumentKind>(function.getArgs().size(),
                                              FunctionArgumentKind::Numeric),
            compiled.resolvedExpression()});
    }

    const auto isStaticEnergyExpr =
        [&](const auto& self, const ResolvedExpression& node) -> bool {
            using Kind = ResolvedExpressionKind;
            if (node.kind == Kind::TimeRef || node.kind == Kind::ObservableRef ||
                node.kind == Kind::FunctionRef || node.kind == Kind::LocalRef ||
                node.kind == Kind::ReactantCountRef ||
                node.kind == Kind::TableFunction || node.kind == Kind::Unresolved) {
                return false;
            }
            if (node.kind == Kind::ParameterRef) {
                const std::string& paramName =
                    !node.operation.empty() ? node.operation : node.source;
                if (model.getParameters().isTimeDependent(paramName)) {
                    return false;
                }
            }
            if (node.kind == Kind::BuiltinCall && node.builtin.has_value()) {
                if (*node.builtin == BuiltinFunction::Time ||
                    *node.builtin == BuiltinFunction::Delay ||
                    *node.builtin == BuiltinFunction::TableFunction) {
                    return false;
                }
            }
            return std::all_of(node.arguments.begin(), node.arguments.end(),
                               [&](const auto& child) { return self(self, child); });
        };

    energyFactors_.reserve(model.getEnergyPatterns().size());
    for (std::size_t index = 0; index < model.getEnergyPatterns().size(); ++index) {
        const auto& factor = model.getEnergyPatterns()[index];
        const auto expression = CompiledRateLaw::compile(factor.getExpression(), symbols_);
        diagnostics_.insert(diagnostics_.end(), expression.diagnostics().begin(),
                            expression.diagnostics().end());
        CompiledEnergyFactor compiled;
        compiled.id = EnergyPatternId::fromDenseIndex(index);
        compiled.index = index;
        compiled.label = factor.getLabel();
        compiled.sourcePattern = factor.getPattern();
        compiled.structuralFingerprint = factor.getGraph().fingerprint();
        compiled.energyExpression = factor.getExpression().toString();
        compiled.expression = expression.resolvedExpression();
        // Preserve a pre-evaluated value for static energy factors so backend
        // adapters do not need an AST expression evaluator. Dynamic references
        // remain explicit in the resolved expression and fail closed below.
        if (isStaticEnergyExpr(isStaticEnergyExpr, compiled.expression) &&
            !model.getParameters().expressionIsTimeDependent(factor.getExpression())) {
            try {
                compiled.evaluatedValue = factor.getExpression().evaluate(
                    [&](const std::string& name) -> double {
                        if (name == "_PI" || name == "_pi") return 3.14159265358979323846;
                        if (name == "_e") return 2.71828182845904523536;
                        if (name == "_Na") return 6.02214076e23;
                        return model.getParameters().evaluate(name, 0.0);
                    }, 0.0);
            } catch (...) {
                compiled.evaluatedValue.reset();
            }
        }
        compiled.pattern = Pattern::fromSpeciesGraph(
            factor.getGraph(), model, symbols_, &diagnostics_);
        energyFactors_.push_back(std::move(compiled));
    }

    const auto graphHasBoundSite = [](const BNGcore::PatternGraph& graph,
                                      const std::string& molType,
                                      const std::string& compName) -> bool {
        const auto& bondTypeName = BNGcore::BOND_NODE_TYPE.get_type_name();
        for (auto node = graph.begin(); node != graph.end(); ++node) {
            if ((*node)->get_type().get_type_name() == bondTypeName) continue;
            bool hasIncomingEntity = false;
            for (auto in = (*node)->edges_in_begin(); in != (*node)->edges_in_end(); ++in) {
                if ((*in)->get_type().get_type_name() != bondTypeName) {
                    hasIncomingEntity = true;
                    break;
                }
            }
            if (hasIncomingEntity || (*node)->get_type().get_type_name() != molType) {
                continue;
            }
            for (auto comp = (*node)->edges_out_begin(); comp != (*node)->edges_out_end(); ++comp) {
                if ((*comp)->get_type().get_type_name() != compName) continue;
                for (auto bond = (*comp)->edges_out_begin(); bond != (*comp)->edges_out_end(); ++bond) {
                    if ((*bond)->get_type().get_type_name() != bondTypeName) continue;
                    const std::string bondState = (*bond)->get_state().get_BNG2_string();
                    if (bondState != "!-" && bondState != "!?") return true;
                }
            }
        }
        return false;
    };
    const auto modelHasBoundSite = [&](const std::string& molType,
                                       const std::string& compName) -> bool {
        for (const auto& seed : model.getSeedSpecies()) {
            if (graphHasBoundSite(seed.getGraph(), molType, compName)) return true;
        }
        for (const auto& rule : model.getReactionRules()) {
            for (const auto& pat : rule.getReactantPatterns()) {
                if (graphHasBoundSite(pat.getGraph(), molType, compName)) return true;
            }
            for (const auto& pat : rule.getProductPatterns()) {
                if (graphHasBoundSite(pat.getGraph(), molType, compName)) return true;
            }
        }
        return false;
    };
    const auto barrierStateCenterIsUnbound = [](const ast::ReactionRule& transition) -> bool {
        const auto& ops = transition.getOperations();
        if (ops.size() != 1 ||
            ops.front().type != ast::ReactionRule::TransformOp::Type::ChangeState) {
            return false;
        }
        const auto& op = ops.front();
        const auto& reactants = transition.getReactantPatterns();
        if (op.source.patternIndex >= reactants.size()) return false;
        const auto& graph = reactants[op.source.patternIndex].getGraph();
        const auto& bondTypeName = BNGcore::BOND_NODE_TYPE.get_type_name();
        std::size_t molIdx = 0;
        for (auto node = graph.begin(); node != graph.end(); ++node) {
            if ((*node)->get_type().get_type_name() == bondTypeName) continue;
            bool hasIncomingEntity = false;
            for (auto in = (*node)->edges_in_begin(); in != (*node)->edges_in_end(); ++in) {
                if ((*in)->get_type().get_type_name() != bondTypeName) {
                    hasIncomingEntity = true;
                    break;
                }
            }
            if (hasIncomingEntity) continue;
            if (molIdx == op.source.moleculeIndex) {
                std::size_t compIdx = 0;
                for (auto comp = (*node)->edges_out_begin(); comp != (*node)->edges_out_end(); ++comp) {
                    if ((*comp)->get_type().get_type_name() == bondTypeName) continue;
                    if (compIdx == op.source.componentIndex) {
                        for (auto bond = (*comp)->edges_out_begin();
                             bond != (*comp)->edges_out_end(); ++bond) {
                            if ((*bond)->get_type().get_type_name() != bondTypeName) continue;
                            if ((*bond)->get_state().get_BNG2_string() == "!-") return true;
                        }
                        return false;
                    }
                    ++compIdx;
                }
                return false;
            }
            ++molIdx;
        }
        return false;
    };

    // Barrier factors: a transition-state energy plus the canonical reaction
    // center its transition lowers to. A barrier whose transition cannot be
    // reduced to one supported rewrite is recorded with centerResolved=false
    // and a diagnostic, never dropped.
    barrierFactors_.reserve(model.getBarrierPatterns().size());
    for (std::size_t index = 0; index < model.getBarrierPatterns().size(); ++index) {
        const auto& barrier = model.getBarrierPatterns()[index];
        CompiledBarrierFactor compiled;
        compiled.index = index;
        compiled.label = barrier.getLabel();
        compiled.sourceTransition = barrier.toString();

        if (!barrier.hasExpression()) {
            addDiagnostic(diagnostics_, ValidationCategory::Energy, compiled.label,
                          "barrier pattern has no transition-state energy expression");
            barrierFactors_.push_back(std::move(compiled));
            continue;
        }

        const auto expression = CompiledRateLaw::compile(barrier.expression(), symbols_);
        diagnostics_.insert(diagnostics_.end(), expression.diagnostics().begin(),
                            expression.diagnostics().end());
        compiled.energyExpression = barrier.expression().toString();
        compiled.expression = expression.resolvedExpression();

        if (isStaticEnergyExpr(isStaticEnergyExpr, compiled.expression) &&
            !model.getParameters().expressionIsTimeDependent(barrier.expression())) {
            try {
                compiled.evaluatedValue = barrier.expression().evaluate(
                    [&](const std::string& name) -> double {
                        if (name == "_PI" || name == "_pi") return 3.14159265358979323846;
                        if (name == "_e") return 2.71828182845904523536;
                        if (name == "_Na") return 6.02214076e23;
                        return model.getParameters().evaluate(name, 0.0);
                    }, 0.0);
            } catch (...) {
                compiled.evaluatedValue.reset();
            }
        } else {
            // A time- or observable-dependent transition state would change
            // the rate during a trajectory; that is not implemented and must
            // not be folded to its initial value.
            addDiagnostic(diagnostics_, ValidationCategory::Energy, compiled.label,
                          "barrier pattern energy must be statically evaluable");
        }

        energy::ReactionCenterKey key;
        std::string diagnostic;
        bool centerOk =
            energy::compileBarrierCenter(barrier.transition(), key, diagnostic) &&
            energy::validateUnconditionalBarrierTransition(barrier.transition(), diagnostic);
        if (centerOk && key.kind == energy::ReactionCenterKind::StateChange &&
            barrierStateCenterIsUnbound(barrier.transition())) {
            const std::string compName =
                key.firstName.substr(0, key.firstName.find('~'));
            if (modelHasBoundSite(key.firstType, compName)) {
                diagnostic = "barrier state transition with bond constraint on '" +
                             key.firstType + "." + compName + "' is not supported";
                centerOk = false;
            }
        }
        if (centerOk) {
            compiled.reactionCenter = key;
            compiled.reactionCenterKey = key.toString();
            compiled.centerResolved = true;
        } else {
            addDiagnostic(diagnostics_, ValidationCategory::Energy, compiled.label,
                          "barrier pattern transition is unsupported: " + diagnostic);
        }
        barrierFactors_.push_back(std::move(compiled));
    }

    observables_.reserve(model.getObservables().size());
    for (std::size_t index = 0; index < model.getObservables().size(); ++index) {
        const auto& observable = model.getObservables()[index];
        CompiledObservable compiled;
        compiled.id = ObservableId::fromDenseIndex(index);
        compiled.index = index;
        compiled.name = observable.getName();
        compiled.type = observable.getType();
        compiled.kind = observableKind(compiled.type);
        compiled.sourcePatterns = observable.getPatterns();
        compiled.indexedSpeciesWeights = observable.getIndexedSpeciesWeights();
        for (const auto& sourcePattern : compiled.sourcePatterns) {
            try {
                std::string splitError;
                const auto parsed = splitObservablePattern(sourcePattern, splitError);
                if (!parsed.has_value()) {
                    addDiagnostic(diagnostics_, ValidationCategory::Patterns, compiled.name,
                                  "invalid observable pattern '" + sourcePattern + "': " +
                                      splitError);
                    continue;
                }
                auto pattern = Pattern::parse(parsed->pattern);
                if (!pattern.resolve(model, symbols_, &diagnostics_)) continue;
                compiled.terms.push_back(CompiledObservablePattern{
                    sourcePattern, pattern, parsed->relation, parsed->quantity});
                compiled.patterns.push_back(std::move(pattern));
            } catch (const std::invalid_argument& error) {
                addDiagnostic(diagnostics_, ValidationCategory::Patterns, compiled.name,
                              "invalid observable pattern '" + sourcePattern + "': " +
                                  error.what());
            }
        }
        observables_.push_back(std::move(compiled));
    }

    seeds_.reserve(model.getSeedSpecies().size());
    for (std::size_t index = 0; index < model.getSeedSpecies().size(); ++index) {
        const auto& seed = model.getSeedSpecies()[index];
        const auto amount = CompiledRateLaw::compile(seed.getAmount(), symbols_);
        diagnostics_.insert(diagnostics_.end(), amount.diagnostics().begin(),
                            amount.diagnostics().end());
        CompiledSeed compiled;
        compiled.id = SeedSpeciesId::fromDenseIndex(index);
        compiled.index = index;
        compiled.sourcePattern = seed.getPattern();
        compiled.amountExpression = seed.getAmount().toString();
        compiled.amount = amount.resolvedExpression();
        compiled.constant = seed.isConstant();
        compiled.compartment = seed.getCompartment();
        if (seed.hasUnit()) {
            compiled.declaredUnit = seed.getUnit();
            compiled.unitName = seed.getUnitName();
        } else if (unitAnalysis.enabled) {
            if (seed.getAmount().kind() == ast::ExpressionKind::Identifier &&
                model.getParameters().contains(seed.getAmount().name()) &&
                model.getParameters().get(seed.getAmount().name()).hasUnit()) {
                const auto& param = model.getParameters().get(seed.getAmount().name());
                compiled.declaredUnit = param.getUnit();
                compiled.unitName = param.getUnitName();
            } else {
                const auto inferred = unitAnalysis.inferredExpressions.find(compiled.amountExpression);
                if (inferred != unitAnalysis.inferredExpressions.end()) {
                    compiled.declaredUnit = inferred->second;
                    compiled.unitName = units::formatUnit(inferred->second);
                } else if (seed.getAmount().kind() == ast::ExpressionKind::Identifier) {
                    const auto inferredParam =
                        unitAnalysis.inferredParameters.find(seed.getAmount().name());
                    if (inferredParam != unitAnalysis.inferredParameters.end() &&
                        !inferredParam->second.isDimensionless()) {
                        compiled.declaredUnit = inferredParam->second;
                        compiled.unitName = units::formatUnit(inferredParam->second);
                    }
                }
            }
            if (compiled.declaredUnit.has_value()) {
                recordResolvedUnitReference(metadata_, model, compiled.unitName,
                                            *compiled.declaredUnit);
            } else if (const auto unit = defaultUnit(model, "substanceUnits")) {
                compiled.declaredUnit = unit;
                compiled.unitName = model.getUnitDefaults().at("substanceUnits");
            }
        }
        if (!compiled.compartment.empty()) {
            compiled.compartmentId = symbols_.resolveCompartment(compiled.compartment);
            if (!compiled.compartmentId.has_value()) {
                addDiagnostic(diagnostics_, ValidationCategory::InternalStructure,
                              compiled.sourcePattern,
                              "unknown seed compartment '" + compiled.compartment + "'");
            }
        }
        try {
            compiled.evaluatedAmount = seed.getAmount().evaluate(
                [&](const std::string& name) { return model.getParameters().evaluate(name); });
            if (compiled.declaredUnit.has_value()) {
                const double normalized = *compiled.evaluatedAmount * compiled.declaredUnit->factor;
                if (std::isfinite(normalized)) compiled.normalizedAmount = normalized;
            }
        } catch (const std::exception&) {
            // Dynamic/time/function-dependent amounts are intentionally retained
            // as expressions without pretending they are compile-time constants.
        }
        compiled.structuralFingerprint = seed.getGraph().computeFingerprint();
        compiled.pattern = Pattern::fromSpeciesGraph(
            ast::SpeciesGraph(seed.getGraph(), seed.getCompartment()),
            model, symbols_, &diagnostics_);
        seeds_.push_back(std::move(compiled));
    }

    {
        std::set<std::string> seenPopulationTypes;
        for (const auto& mapping : model.getPopulationMaps()) {
            const auto& name = !mapping.populationName.empty()
                ? mapping.populationName : mapping.populationFunction;
            if (name.empty() || !seenPopulationTypes.insert(name).second) continue;
            CompiledPopulationType type;
            type.name = name;
            if (const auto id = symbols_.resolvePopulationType(name)) type.id = *id;
            populationTypes_.push_back(std::move(type));
        }
    }

    populationMaps_.reserve(model.getPopulationMaps().size());
    for (std::size_t index = 0; index < model.getPopulationMaps().size(); ++index) {
        const auto& mapping = model.getPopulationMaps()[index];
        CompiledPopulationMap compiled;
        compiled.index = index;
        compiled.label = mapping.label;
        compiled.sourcePattern = mapping.patternText;
        compiled.populationName = !mapping.populationName.empty()
            ? mapping.populationName : mapping.populationFunction;
        compiled.population = symbols_.resolvePopulationType(compiled.populationName);
        compiled.populationArguments = !mapping.populationArgs.empty()
            ? mapping.populationArgs : mapping.functionArgs;
        compiled.functionName = compiled.populationName;
        compiled.arguments = compiled.populationArguments;
        compiled.sourceRate = mapping.hasExplicitRate ? mapping.rateText : "0";
        compiled.totalRate = mapping.totalRate;
        const auto compiledRate = CompiledRateLaw::compile(
            mapping.hasExplicitRate ? mapping.rateExpression : ast::Expression::number(0.0),
            symbols_);
        compiled.rate = compiledRate.resolvedExpression();
        diagnostics_.insert(diagnostics_.end(), compiledRate.diagnostics().begin(),
                            compiledRate.diagnostics().end());
        try {
            compiled.pattern = Pattern::parse(mapping.patternText);
            compiled.pattern.resolve(model, symbols_, &diagnostics_);
        } catch (const std::invalid_argument& error) {
            addDiagnostic(diagnostics_, ValidationCategory::Patterns, compiled.label,
                          "invalid population-map pattern '" + mapping.patternText + "': " +
                              error.what());
        }
        populationMaps_.push_back(std::move(compiled));
    }

    std::vector<FunctionExpressionRoot> expressionRoots;
    const auto addRoot = [&](const std::string& entity,
                             const ResolvedExpression& expression) {
        expressionRoots.emplace_back(entity, &expression);
    };
    for (const auto& parameter : parameters_) {
        addRoot(parameter.name, parameter.expression);
    }
    for (const auto& rule : rules_) {
        if (rule.forward().rateLaw.has_value()) {
            addRoot(rule.name(), rule.forward().rateLaw->resolvedExpression());
        }
        if (rule.reverse().has_value() && rule.reverse()->rateLaw.has_value()) {
            addRoot("_reverse__" + rule.name(),
                    rule.reverse()->rateLaw->resolvedExpression());
        }
    }
    for (const auto& factor : energyFactors_) addRoot(factor.label, factor.expression);
    for (const auto& factor : barrierFactors_) addRoot(factor.label, factor.expression);
    for (const auto& seed : seeds_) addRoot(seed.sourcePattern, seed.amount);
    for (const auto& mapping : populationMaps_) {
        addRoot(mapping.label, mapping.rate);
    }
    validateFunctionExpressions(functions_, expressionRoots, diagnostics_);
}

bool CompiledModel::valid() const noexcept {
    return std::none_of(diagnostics_.begin(), diagnostics_.end(), [](const auto& diagnostic) {
        return diagnostic.severity == Severity::Error;
    });
}

const CompiledParameter* CompiledModel::parameter(ParameterId id) const noexcept {
    return id.valid() && id.value() < parameters_.size() ? &parameters_[id.value()] : nullptr;
}

const CompiledMoleculeType* CompiledModel::moleculeType(MoleculeTypeId id) const noexcept {
    return id.valid() && id.value() < moleculeTypes_.size() ? &moleculeTypes_[id.value()] : nullptr;
}

const CompiledComponentType* CompiledModel::component(ComponentTypeId id) const noexcept {
    const auto* molecule = moleculeType(id.moleculeType);
    return molecule == nullptr ? nullptr : molecule->component(id);
}

const std::string* CompiledModel::stateName(StateId id) const noexcept {
    const auto* componentType = component(id.component);
    if (componentType == nullptr || id.index >= componentType->stateNames.size()) return nullptr;
    return &componentType->stateNames[id.index];
}

const CompiledCompartment* CompiledModel::compartment(CompartmentId id) const noexcept {
    return id.valid() && id.value() < compartments_.size() ? &compartments_[id.value()] : nullptr;
}

const CompiledFunction* CompiledModel::function(FunctionId id) const noexcept {
    return id.valid() && id.value() < functions_.size() ? &functions_[id.value()] : nullptr;
}

const CompiledObservable* CompiledModel::observable(ObservableId id) const noexcept {
    return id.valid() && id.value() < observables_.size() ? &observables_[id.value()] : nullptr;
}

ResolvedExpression CompiledModel::expandFunctions(
    const ResolvedExpression& expression) const {
    using Kind = ResolvedExpressionKind;
    using Bindings = std::unordered_map<std::string, ResolvedExpression>;
    std::unordered_set<std::size_t> activeFunctions;
    std::function<ResolvedExpression(const ResolvedExpression&, const Bindings&)> expand;
    expand = [&](const ResolvedExpression& current,
                 const Bindings& bindings) -> ResolvedExpression {
        if (current.kind == Kind::LocalRef) {
            const auto binding = bindings.find(current.localName);
            if (binding != bindings.end()) return binding->second;
            return current;
        }

        if (current.kind == Kind::FunctionRef) {
            if (!current.symbol.has_value() ||
                current.symbol->kind != SymbolKind::Function) {
                throw std::invalid_argument(
                    "function reference has no compiled function identity");
            }
            const auto functionIndex = current.symbol->index;
            if (functionIndex >= functions_.size()) {
                throw std::invalid_argument("function reference is out of range");
            }
            const auto& target = functions_[functionIndex];
            if (current.arguments.size() != target.arguments.size()) {
                throw std::invalid_argument("function '" + target.name +
                                            "' has incompatible arity");
            }
            // Zero-argument functions already have stable runtime identities in
            // generated networks (notably table-function rate aliases). Only
            // expand argument-taking calls, where typed substitution is
            // needed to evaluate their actual expressions consistently.
            if (target.arguments.empty()) return current;
            Bindings nestedBindings;
            nestedBindings.reserve(target.arguments.size());
            for (std::size_t index = 0; index < target.arguments.size(); ++index) {
                nestedBindings.emplace(target.arguments[index],
                                       expand(current.arguments[index], bindings));
            }
            // Actual arguments belong to the caller, so nested calls such as
            // f(f(k)) must finish before guarding expansion of f's body.
            if (!activeFunctions.insert(functionIndex).second) {
                throw std::invalid_argument("recursive function dependency at '" +
                                            target.name + "'");
            }

            auto result = expand(target.expression, nestedBindings);
            activeFunctions.erase(functionIndex);
            return result;
        }

        auto result = current;
        for (auto& argument : result.arguments) {
            argument = expand(argument, bindings);
        }
        return result;
    };

    return expand(expression, {});
}

} // namespace bng::compile
