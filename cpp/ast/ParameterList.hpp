#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "Parameter.hpp"

namespace bng::ast {

class ParameterList {
public:
    void add(Parameter parameter);
    bool contains(const std::string& name) const;
    const Parameter& get(const std::string& name) const;
    std::uint64_t version(const std::string& name) const;
    void bumpVersionsAtLeast(const ParameterList& baseline);
    const std::vector<Parameter>& all() const;
    std::vector<Parameter>& all();
    std::size_t size() const;

    void evaluateAll(double t = 0.0);
    double evaluate(const std::string& name, double t = 0.0) const;
    // True when the named parameter's value changes with time. Callers use this
    // to decide whether a rate that merely *references* the parameter still has
    // to be evaluated per timestep. Unknown names are not time dependent.
    bool isTimeDependent(const std::string& name) const;

    // Conservatively classify an expression used to prove a static physical
    // context. Clock references and transitive timed parameters return true;
    // calls or constructs whose time independence cannot be established also
    // return true so callers do not freeze an unknown dynamic value.
    bool expressionIsTimeDependent(const Expression& expression) const;

private:
    void refreshCaches() const;
    // A memoized value is reusable only while it is still valid for the current
    // declarations. `Parameter::hasValue` alone cannot answer that: the value is
    // retained across a declaration change so consumers that read the last
    // evaluated value (export writers, derived-rate folding) keep working, while
    // evaluate() recomputes from scratch once the value is marked stale.
    bool hasFreshValue(std::size_t index) const;
    double evaluateIndex(std::size_t index, std::unordered_map<std::string, bool>& visiting, double t) const;

    // A parameter is memoized only when its value cannot change with time.
    // `time`/`t` is the sole varying input Expression::evaluate accepts, so
    // a parameter whose expression references it -- directly or through
    // another parameter -- must be recomputed on every call.
    bool isTimeDependent(std::size_t index) const;
    bool computeTimeDependent(std::size_t index, std::vector<bool>& visiting) const;

    // kUnknown until classified; see isTimeDependent.
    static constexpr std::int8_t kUnknown = 0;
    static constexpr std::int8_t kTimeIndependent = 1;
    static constexpr std::int8_t kTimeDependent = 2;
    mutable std::vector<std::int8_t> timeDependent_;
    mutable bool cachesDirty_ = false;
    // Parallel to `parameters_`; true when the memoized value no longer matches
    // the current declarations and evaluate() must recompute it.
    mutable std::vector<bool> valuesStale_;

    mutable std::vector<Parameter> parameters_;
    std::vector<std::uint64_t> versions_;
    std::unordered_map<std::string, std::size_t> indexByName_;
};

} // namespace bng::ast
