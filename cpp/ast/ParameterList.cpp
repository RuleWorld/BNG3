#include "ParameterList.hpp"

#include "ExpressionBuiltins.hpp"

#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <unordered_set>
#include <utility>

namespace bng::ast {

void ParameterList::add(Parameter parameter) {
    // Names can be referenced transitively, including forward references. A
    // declaration change invalidates both cached values and time dependence.
    // Defer the linear reset so adding a block of declarations stays linear.
    cachesDirty_ = true;
    const auto& name = parameter.getName();
    const auto existing = indexByName_.find(name);
    if (existing != indexByName_.end()) {
        parameters_[existing->second] = std::move(parameter);
        if (existing->second < versions_.size()) {
            ++versions_[existing->second];
        }
        if (existing->second < valuesStale_.size()) {
            valuesStale_[existing->second] = true;
        }
        return;
    }

    indexByName_[name] = parameters_.size();
    parameters_.push_back(std::move(parameter));
    versions_.push_back(1);
    timeDependent_.push_back(kUnknown);
    valuesStale_.push_back(true);
}

void ParameterList::refreshCaches() const {
    if (!cachesDirty_) return;
    // Retain the memoized values: they are the last values evaluated against a
    // settled model and direct getValue() consumers depend on them. Marking them
    // stale is enough for evaluate() to recompute, and avoids zeroing live
    // values that export writers read without re-evaluating.
    valuesStale_.assign(parameters_.size(), true);
    timeDependent_.assign(parameters_.size(), kUnknown);
    cachesDirty_ = false;
}

bool ParameterList::hasFreshValue(std::size_t index) const {
    return index < valuesStale_.size() && !valuesStale_[index] &&
           index < parameters_.size() && parameters_[index].hasValue();
}

namespace {

// True when the expression reads the simulation clock. `time()` and `t()`
// always read the simulation clock, while bare `time` and `t` read the
// simulation clock ONLY when no user parameter of that name is declared.
bool referencesTime(const Expression& expression,
                    bool tIsUserParameter,
                    bool timeIsUserParameter) {
    if (expression.kind() == ExpressionKind::Identifier) {
        if (expression.name() == "time" && !timeIsUserParameter) return true;
        if (expression.name() == "t" && !tIsUserParameter) return true;
    } else if (expression.kind() == ExpressionKind::Function) {
        if (expression.name() == "time" || expression.name() == "t") return true;
    }
    for (const auto& child : expression.args()) {
        if (referencesTime(child, tIsUserParameter, timeIsUserParameter)) {
            return true;
        }
    }
    return false;
}

void validateNoParameterCallArgs(const Expression& expression,
                                 const std::string& ownerParam) {
    const Expression* current = &expression;
    while (current->kind() == ExpressionKind::Function &&
           current->name() == "if" && current->args().size() == 3) {
        validateNoParameterCallArgs(current->args()[0], ownerParam);
        validateNoParameterCallArgs(current->args()[1], ownerParam);
        current = &current->args()[2];
    }
    if (current->kind() == ExpressionKind::ObservableRef &&
        !current->args().empty()) {
        throw std::runtime_error(
            "Unsupported function '" + current->name() + "' called with " +
            std::to_string(current->args().size()) +
            " argument(s) in parameter '" + ownerParam + "'");
    }
    for (const auto& child : current->args()) {
        validateNoParameterCallArgs(child, ownerParam);
    }
}

bool referencesIdentifier(const Expression& expression, const std::string& target) {
    if (expression.kind() == ExpressionKind::Identifier && expression.name() == target) {
        return true;
    }
    for (const auto& child : expression.args()) {
        if (referencesIdentifier(child, target)) {
            return true;
        }
    }
    return false;
}

bool isPureMathBuiltin(std::string_view name) {
    return builtins::isSharedEvaluable(name) ||
           name == "factorial" || name == "mratio" ||
           name == "ceiling" || name == "round" || name == "pow" ||
           name == "_pi" || name == "_PI" || name == "_e";
}

} // namespace
bool ParameterList::isTimeDependent(const std::string& name) const {
    const auto it = indexByName_.find(name);
    return it != indexByName_.end() && isTimeDependent(it->second);
}

bool ParameterList::expressionIsTimeDependent(const Expression& expression) const {
    const bool tIsUserParameter = indexByName_.find("t") != indexByName_.end();
    const bool timeIsUserParameter = indexByName_.find("time") != indexByName_.end();
    std::unordered_set<std::string> visiting;
    const auto mayDependOnTime = [&](const auto& self, const Expression& candidate) -> bool {
        if (referencesTime(candidate, tIsUserParameter, timeIsUserParameter)) return true;

        switch (candidate.kind()) {
        case ExpressionKind::Number:
            return false;
        case ExpressionKind::Identifier: {
            const auto iter = indexByName_.find(candidate.name());
            if (iter == indexByName_.end()) return true;
            if (isTimeDependent(iter->second)) return true;
            if (!visiting.insert(candidate.name()).second) return true;
            const bool dependent = self(self, parameters_[iter->second].getExpression());
            visiting.erase(candidate.name());
            return dependent;
        }
        case ExpressionKind::Function: {
            if (!isPureMathBuiltin(candidate.name())) {
                // Non-pure / user / stochastic / delay call: cannot prove static.
                return true;
            }
            for (const auto& child : candidate.args()) {
                if (self(self, child)) return true;
            }
            return false;
        }
        case ExpressionKind::ObservableRef:
        case ExpressionKind::TableFunction:
            // A non-clock call can still resolve to a user function or table
            // lookup with runtime state. The volume bridge has no proof for
            // those semantics, so leave them outside its static subset.
            return true;
        case ExpressionKind::Unary:
        case ExpressionKind::Binary:
            for (const auto& child : candidate.args()) {
                if (self(self, child)) return true;
            }
            return false;
        }
        return true;
    };
    return mayDependOnTime(mayDependOnTime, expression);
}


bool ParameterList::isTimeDependent(std::size_t index) const {
    refreshCaches();
    if (index >= timeDependent_.size()) {
        return false;
    }
    if (timeDependent_[index] == kUnknown) {
        std::vector<bool> visiting(parameters_.size(), false);
        computeTimeDependent(index, visiting);
    }
    return timeDependent_[index] == kTimeDependent;
}

bool ParameterList::computeTimeDependent(std::size_t index, std::vector<bool>& visiting) const {
    if (timeDependent_[index] != kUnknown) {
        return timeDependent_[index] == kTimeDependent;
    }
    // A dependency cycle makes the parameter's value undefined; the existing
    // evaluator reports that when it recurses, so treat it as time-dependent
    // here rather than caching a value that cycle-detection will reject.
    if (visiting[index]) {
        timeDependent_[index] = kTimeDependent;
        return true;
    }
    visiting[index] = true;

    const auto& expression = parameters_[index].getExpression();
    const bool tIsUserParameter = indexByName_.find("t") != indexByName_.end();
    const bool timeIsUserParameter = indexByName_.find("time") != indexByName_.end();
    bool dependent = referencesTime(expression, tIsUserParameter, timeIsUserParameter);
    if (!dependent) {
        for (const auto& dependency : expression.getDependencies()) {
            const auto iter = indexByName_.find(dependency);
            if (iter != indexByName_.end() && computeTimeDependent(iter->second, visiting)) {
                dependent = true;
                break;
            }
        }
    }
    // Expression::getDependencies() omits "t" and "time" for legacy time-alias
    // callers; when declared as a user parameter, follow its dependency edge here.
    if (!dependent && tIsUserParameter && referencesIdentifier(expression, "t")) {
        const auto iter = indexByName_.find("t");
        if (iter != indexByName_.end() && computeTimeDependent(iter->second, visiting)) {
            dependent = true;
        }
    }
    if (!dependent && timeIsUserParameter && referencesIdentifier(expression, "time")) {
        const auto iter = indexByName_.find("time");
        if (iter != indexByName_.end() && computeTimeDependent(iter->second, visiting)) {
            dependent = true;
        }
    }

    visiting[index] = false;
    timeDependent_[index] = dependent ? kTimeDependent : kTimeIndependent;
    return dependent;
}

bool ParameterList::contains(const std::string& name) const {
    return indexByName_.find(name) != indexByName_.end();
}

const Parameter& ParameterList::get(const std::string& name) const {
    const auto iter = indexByName_.find(name);
    if (iter == indexByName_.end()) {
        throw std::runtime_error("Unknown parameter '" + name + "'");
    }
    return parameters_[iter->second];
}

std::uint64_t ParameterList::version(const std::string& name) const {
    const auto iter = indexByName_.find(name);
    if (iter == indexByName_.end() || iter->second >= versions_.size()) {
        return 0;
    }
    return versions_[iter->second];
}

void ParameterList::bumpVersionsAtLeast(const ParameterList& baseline) {
    if (versions_.size() < parameters_.size()) {
        versions_.resize(parameters_.size(), 1);
    }
    for (std::size_t i = 0; i < parameters_.size(); ++i) {
        const std::uint64_t baseVer = baseline.version(parameters_[i].getName());
        versions_[i] = std::max(versions_[i], baseVer) + 1;
    }
}

const std::vector<Parameter>& ParameterList::all() const {
    return parameters_;
}

std::vector<Parameter>& ParameterList::all() {
    return parameters_;
}

std::size_t ParameterList::size() const {
    return parameters_.size();
}

void ParameterList::evaluateAll(double t) {
    for (auto& parameter : parameters_) {
        parameter.clearValue();
    }
    std::unordered_map<std::string, bool> visiting;
    for (std::size_t i = 0; i < parameters_.size(); ++i) {
        evaluateIndex(i, visiting, t);
    }
}

double ParameterList::evaluate(const std::string& name, double t) const {
    const auto iter = indexByName_.find(name);
    if (iter == indexByName_.end()) {
        throw std::runtime_error("Unknown parameter '" + name + "'");
    }

    // A time-dependent parameter is never memoized: its value is a function
    // of `t`, so returning a value cached at an earlier time would freeze it
    // for the rest of the run.  Time-independent parameters still short-circuit
    // on the memo, which is what keeps the rate-evaluation hot path cheap.
    if (!isTimeDependent(iter->second) && hasFreshValue(iter->second)) {
        return parameters_[iter->second].getValue();
    }

    std::unordered_map<std::string, bool> visiting;
    return evaluateIndex(iter->second, visiting, t);
}

double ParameterList::evaluateIndex(std::size_t index, std::unordered_map<std::string, bool>& visiting, double t) const {
    auto& parameter = parameters_[index];
    const bool cacheable = !isTimeDependent(index);
    if (cacheable && hasFreshValue(index)) {
        return parameter.getValue();
    }

    const auto& name = parameter.getName();
    if (visiting[name]) {
        throw std::runtime_error("Circular parameter dependency detected at '" + name + "'");
    }

    visiting[name] = true;
    validateNoParameterCallArgs(parameter.getExpression(), name);
    const double value = parameter.getExpression().evaluate(
        [&](const std::string& dependency) {
            const auto iter = indexByName_.find(dependency);
            if (iter == indexByName_.end()) {
                if (dependency == "_pi" || dependency == "_PI") {
                    return 3.14159265358979323846;
                }
                if (dependency == "_e") {
                    return 2.71828182845904523536;
                }
                throw std::runtime_error(
                    "Unknown parameter dependency '" + dependency + "' referenced by '" + name + "'");
            }
            return evaluateIndex(iter->second, visiting, t);
        },
        t);
    visiting[name] = false;
    if (cacheable) {
        parameter.setValue(value);
        if (index < valuesStale_.size()) valuesStale_[index] = false;
    }
    return value;
}

} // namespace bng::ast
