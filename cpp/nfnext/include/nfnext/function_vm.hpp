#pragma once

#include "nfnext/types.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace nfnext {

class FunctionCompileError : public std::runtime_error {
public:
    explicit FunctionCompileError(const std::string& message) : std::runtime_error(message) {}
};
class FunctionEvaluationError : public std::runtime_error {
public:
    explicit FunctionEvaluationError(const std::string& message) : std::runtime_error(message) {}
};
class InvalidPropensity : public std::runtime_error {
public:
    explicit InvalidPropensity(const std::string& message) : std::runtime_error(message) {}
};

enum class NonFinitePolicy : std::uint8_t { Reject = 0, Allow = 1 };

struct FunctionCompilerOptions {
    NonFinitePolicy nonfinite_policy{NonFinitePolicy::Reject};
};

class FunctionEnvironment {
public:
    static constexpr std::uint32_t kInvalidSlot = std::numeric_limits<std::uint32_t>::max();

    struct Binding {
        double value{0.0};
        std::uint32_t id{0};
        std::uint32_t slot{kInvalidSlot};
    };

    FunctionEnvironment() : layout_id_(nextLayoutId()) {}

    static FunctionEnvironment parameter(const std::string& name, double value,
                                         ParameterId id = 0) {
        FunctionEnvironment environment;
        environment.addParameter(name, value, id);
        return environment;
    }

    void addParameter(const std::string& name, double value, ParameterId id) {
        auto it = parameters_.find(name);
        if (it != parameters_.end()) {
            it->second.value = value;
            it->second.id = id;
            slot_values_[it->second.slot] = value;
            return;
        }
        if (observables_.find(name) != observables_.end()) {
            layout_id_ = nextLayoutId();
        }
        const auto slot = static_cast<std::uint32_t>(slot_values_.size());
        slot_values_.push_back(value);
        parameters_.emplace(name, Binding{value, id, slot});
    }
    void addObservable(const std::string& name, double value, ObservableId id) {
        auto it = observables_.find(name);
        if (it != observables_.end()) {
            it->second.value = value;
            it->second.id = id;
            slot_values_[it->second.slot] = value;
            return;
        }
        const auto slot = static_cast<std::uint32_t>(slot_values_.size());
        slot_values_.push_back(value);
        observables_.emplace(name, Binding{value, id, slot});
    }
    void set(const std::string& name, double value) {
        auto parameter = parameters_.find(name);
        if (parameter != parameters_.end()) {
            parameter->second.value = value;
            slot_values_[parameter->second.slot] = value;
            return;
        }
        auto observable = observables_.find(name);
        if (observable != observables_.end()) {
            observable->second.value = value;
            slot_values_[observable->second.slot] = value;
            return;
        }
        throw FunctionEvaluationError("unknown function symbol: " + name);
    }

    std::uint32_t slotFor(const std::string& name) const noexcept {
        const auto parameter = parameters_.find(name);
        if (parameter != parameters_.end()) return parameter->second.slot;
        const auto observable = observables_.find(name);
        if (observable != observables_.end()) return observable->second.slot;
        return kInvalidSlot;
    }
    void setSlot(std::uint32_t slot, double value) noexcept {
        slot_values_[slot] = value;
    }
    double valueAtSlot(std::uint32_t slot) const noexcept {
        return slot_values_[slot];
    }
    const std::vector<double>& slotValues() const noexcept { return slot_values_; }
    std::uint64_t layoutId() const noexcept { return layout_id_; }

    bool has(const std::string& name) const noexcept {
        return parameters_.find(name) != parameters_.end() ||
               observables_.find(name) != observables_.end();
    }
    double value(const std::string& name) const {
        const auto parameter = parameters_.find(name);
        if (parameter != parameters_.end()) return slot_values_[parameter->second.slot];
        const auto observable = observables_.find(name);
        if (observable != observables_.end()) return slot_values_[observable->second.slot];
        throw FunctionEvaluationError("unknown function symbol: " + name);
    }
    const Binding* parameterBinding(const std::string& name) const noexcept {
        const auto it = parameters_.find(name);
        return it == parameters_.end() ? nullptr : &it->second;
    }
    const Binding* observableBinding(const std::string& name) const noexcept {
        const auto it = observables_.find(name);
        return it == observables_.end() ? nullptr : &it->second;
    }

private:
    static std::uint64_t nextLayoutId() noexcept {
        static std::atomic<std::uint64_t> counter{1};
        return counter.fetch_add(1, std::memory_order_relaxed);
    }

    std::uint64_t layout_id_{0};
    std::vector<double> slot_values_;
    std::unordered_map<std::string, Binding> parameters_;
    std::unordered_map<std::string, Binding> observables_;
};

namespace function_vm_detail {

enum class Op : std::uint8_t {
    Constant, Symbol, Add, Subtract, Multiply, Divide, Power, Negate, Function,
    Less, LessEqual, Greater, GreaterEqual, Equal, NotEqual, JumpIfZero, Jump
};

struct Instruction {
    Op op{Op::Constant};
    double value{0.0};
    std::uint8_t function{0};
    std::uint8_t argc{0};
    std::uint32_t slot{FunctionEnvironment::kInvalidSlot};
    std::string symbol{};
    std::size_t jump_target{0};
};

struct Bytecode {
    std::vector<Instruction> code;
    std::size_t max_stack{0};
};

inline bool builtin(const std::string& name, std::uint8_t& id) {
    static const char* names[] = {
        "exp", "log", "sqrt", "pow", "sin", "cos", "tan", "abs", "min", "max",
        "floor", "ceil", "rint", "sinh", "cosh", "tanh", "asin", "acos", "atan", "fmod"
    };
    for (std::uint8_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
        if (name == names[i]) { id = i; return true; }
    }
    return false;
}

class Parser {
public:
    static constexpr std::size_t kMaxEvalDepth = 256;
    static constexpr std::size_t kMaxStackDepth = 256;

    Parser(const std::string& source, const FunctionEnvironment& environment,
           Bytecode& bytecode, std::vector<ParameterId>& parameter_dependencies,
           std::vector<ObservableId>& observable_dependencies)
        : source_(source), environment_(environment), bytecode_(bytecode),
          parameter_dependencies_(parameter_dependencies),
          observable_dependencies_(observable_dependencies) {}

    void parse() {
        expression();
        skipSpace();
        if (position_ != source_.size()) fail("unexpected trailing input");
        bytecode_.max_stack = std::max(bytecode_.max_stack, stack_depth_);
    }

private:
    struct DepthGuard {
        std::size_t& depth;
        const Parser* parser;
        DepthGuard(std::size_t& d, const Parser* p) : depth(d), parser(p) {
            if (++depth > kMaxEvalDepth) parser->fail("expression nesting depth exceeds limit");
        }
        ~DepthGuard() { --depth; }
    };

    void skipSpace() {
        while (position_ < source_.size() && std::isspace(static_cast<unsigned char>(source_[position_]))) ++position_;
    }
    bool consume(char value) {
        skipSpace();
        if (position_ < source_.size() && source_[position_] == value) { ++position_; return true; }
        return false;
    }
    bool consumePair(char first, char second) {
        skipSpace();
        if (position_ + 1 >= source_.size() ||
            source_[position_] != first || source_[position_ + 1] != second) return false;
        position_ += 2;
        return true;
    }
    void require(char value) {
        if (!consume(value)) fail(std::string("expected '") + value + "'");
    }
    [[noreturn]] void fail(const std::string& message) const {
        throw FunctionCompileError(message + " at offset " + std::to_string(position_));
    }

    void expression() {
        DepthGuard guard(depth_, this);
        comparison();
        for (;;) {
            if (consumePair('=', '=')) { comparison(); emitBinary(Op::Equal); }
            else if (consumePair('!', '=')) { comparison(); emitBinary(Op::NotEqual); }
            else return;
        }
    }
    void comparison() {
        addSub();
        for (;;) {
            if (consumePair('<', '=')) { addSub(); emitBinary(Op::LessEqual); }
            else if (consumePair('>', '=')) { addSub(); emitBinary(Op::GreaterEqual); }
            else if (consume('<')) { addSub(); emitBinary(Op::Less); }
            else if (consume('>')) { addSub(); emitBinary(Op::Greater); }
            else return;
        }
    }
    void addSub() {
        multiply();
        for (;;) {
            if (consume('+')) { multiply(); emitBinary(function_vm_detail::Op::Add); }
            else if (consume('-')) { multiply(); emitBinary(function_vm_detail::Op::Subtract); }
            else return;
        }
    }
    void multiply() {
        unary();
        for (;;) {
            if (consume('*')) { unary(); emitBinary(function_vm_detail::Op::Multiply); }
            else if (consume('/')) { unary(); emitBinary(function_vm_detail::Op::Divide); }
            else return;
        }
    }
    void unary() {
        if (consume('+')) { DepthGuard guard(depth_, this); unary(); return; }
        if (consume('-')) { DepthGuard guard(depth_, this); unary(); emitUnary(function_vm_detail::Op::Negate); return; }
        power();
    }
    void power() {
        primary();
        if (consume('^')) { DepthGuard guard(depth_, this); unary(); emitBinary(function_vm_detail::Op::Power); }
    }
    void conditional() {
        const auto incomingDepth = stack_depth_;
        expression();
        require(',');
        const auto jumpToElse = bytecode_.code.size();
        bytecode_.code.push_back({Op::JumpIfZero});
        stack_depth_ = incomingDepth;
        expression();
        require(',');
        const auto jumpToEnd = bytecode_.code.size();
        bytecode_.code.push_back({Op::Jump});
        bytecode_.code[jumpToElse].jump_target = bytecode_.code.size();
        stack_depth_ = incomingDepth;
        expression();
        require(')');
        bytecode_.code[jumpToEnd].jump_target = bytecode_.code.size();
    }
    void primary() {
        skipSpace();
        if (consume('(')) {
            expression();
            require(')');
            return;
        }
        if (position_ >= source_.size()) fail("expected expression");
        const char first = source_[position_];
        if (std::isdigit(static_cast<unsigned char>(first)) || first == '.') {
            const char* begin = source_.c_str() + position_;
            char* end = nullptr;
            const double value = std::strtod(begin, &end);
            if (end == begin) fail("invalid number");
            position_ += static_cast<std::size_t>(end - begin);
            bytecode_.code.push_back({Op::Constant, value});
            pushStack();
            return;
        }
        if (!std::isalpha(static_cast<unsigned char>(first)) && first != '_')
            fail("expected number, symbol, or parenthesized expression");
        const auto begin = position_++;
        while (position_ < source_.size() &&
               (std::isalnum(static_cast<unsigned char>(source_[position_])) || source_[position_] == '_')) ++position_;
        const std::string name = source_.substr(begin, position_ - begin);
        if (consume('(')) {
            if (name == "if") {
                conditional();
                return;
            }
            std::uint8_t function_id = 0;
            if (!builtin(name, function_id)) fail("unknown function: " + name);
            std::uint8_t argc = 0;
            skipSpace();
            if (!consume(')')) {
                for (;;) {
                    expression();
                    if (argc == std::numeric_limits<std::uint8_t>::max()) fail("too many function arguments");
                    ++argc;
                    if (consume(')')) break;
                    require(',');
                }
            }
            const bool isBinary = (function_id == 3 || function_id == 8 ||
                                   function_id == 9 || function_id == 19);
            const bool valid_arity = isBinary ? (argc == 2) : (argc == 1);
            if (!valid_arity) fail("wrong number of function arguments: " + name);
            bytecode_.code.push_back({Op::Function, 0.0, function_id, argc});
            stack_depth_ -= argc;
            pushStack();
            return;
        }
        if (!environment_.has(name)) throw FunctionCompileError("unknown function symbol: " + name);
        const std::uint32_t symSlot = environment_.slotFor(name);
        bytecode_.code.push_back({Op::Symbol, 0.0, 0, 0, symSlot, name, 0});
        const auto* parameter = environment_.parameterBinding(name);
        if (parameter != nullptr) {
            if (std::find(parameter_dependencies_.begin(), parameter_dependencies_.end(), parameter->id) == parameter_dependencies_.end())
                parameter_dependencies_.push_back(parameter->id);
        } else {
            const auto* observable = environment_.observableBinding(name);
            if (observable != nullptr && std::find(observable_dependencies_.begin(), observable_dependencies_.end(), observable->id) == observable_dependencies_.end())
                observable_dependencies_.push_back(observable->id);
        }
        pushStack();
    }
    void pushStack() {
        ++stack_depth_;
        if (stack_depth_ > kMaxStackDepth) fail("expression stack depth exceeds limit");
        bytecode_.max_stack = std::max(bytecode_.max_stack, stack_depth_);
    }
    void emitUnary(Op op) { bytecode_.code.push_back({op}); }
    void emitBinary(Op op) { if (stack_depth_ < 2) fail("operator stack underflow"); --stack_depth_; bytecode_.code.push_back({op}); }

    const std::string& source_;
    const FunctionEnvironment& environment_;
    Bytecode& bytecode_;
    std::vector<ParameterId>& parameter_dependencies_;
    std::vector<ObservableId>& observable_dependencies_;
    std::size_t position_{0};
    std::size_t stack_depth_{0};
    std::size_t depth_{0};
};

inline double evaluateBuiltin(std::uint8_t id, const double* args) {
    switch (id) {
        case 0: return std::exp(args[0]);
        case 1: return std::log(args[0]);
        case 2: return std::sqrt(args[0]);
        case 3: return std::pow(args[0], args[1]);
        case 4: return std::sin(args[0]);
        case 5: return std::cos(args[0]);
        case 6: return std::tan(args[0]);
        case 7: return std::abs(args[0]);
        case 8: return (std::isnan(args[0]) || std::isnan(args[1]))
            ? std::numeric_limits<double>::quiet_NaN() : std::min(args[0], args[1]);
        case 9: return (std::isnan(args[0]) || std::isnan(args[1]))
            ? std::numeric_limits<double>::quiet_NaN() : std::max(args[0], args[1]);
        case 10: return std::floor(args[0]);
        case 11: return std::ceil(args[0]);
        case 12: return (args[0] >= 0.0) ? std::floor(args[0] + 0.5) : std::ceil(args[0] - 0.5);
        case 13: return std::sinh(args[0]);
        case 14: return std::cosh(args[0]);
        case 15: return std::tanh(args[0]);
        case 16: return std::asin(args[0]);
        case 17: return std::acos(args[0]);
        case 18: return std::atan(args[0]);
        case 19: return (args[1] == 0.0)
            ? std::numeric_limits<double>::quiet_NaN() : std::fmod(args[0], args[1]);
        default: throw FunctionEvaluationError("unknown compiled function");
    }
}

} // namespace function_vm_detail

class CompiledFunction {
public:
    double evaluate(const FunctionEnvironment& environment) const {
        std::array<double, 256> stack;
        std::size_t top = 0;
        const bool fastSlot = (environment.layoutId() == bound_layout_id_);
        const auto& slotValues = environment.slotValues();
        const std::size_t slotCount = slotValues.size();
        const auto& code = code_->code;
        const std::size_t codeSize = code.size();
        const bool rejectNonFinite = (options_.nonfinite_policy == NonFinitePolicy::Reject);
        for (std::size_t pc = 0; pc < codeSize;) {
            const auto& instruction = code[pc++];
            using Op = function_vm_detail::Op;
            switch (instruction.op) {
                case Op::Constant:
                    if (top >= stack.size()) throw FunctionEvaluationError("expression stack overflow");
                    stack[top++] = instruction.value;
                    break;
                case Op::Symbol:
                    if (top >= stack.size()) throw FunctionEvaluationError("expression stack overflow");
                    stack[top++] = (fastSlot && instruction.slot < slotCount)
                        ? slotValues[instruction.slot]
                        : environment.value(instruction.symbol);
                    break;
                case Op::Negate: if (top < 1) throw FunctionEvaluationError("stack underflow"); stack[top - 1] = -stack[top - 1]; break;
                case Op::Add: binary(stack, top, [](double a, double b) { return a + b; }); break;
                case Op::Subtract: binary(stack, top, [](double a, double b) { return a - b; }); break;
                case Op::Multiply: binary(stack, top, [](double a, double b) { return a * b; }); break;
                case Op::Divide:
                    binary(stack, top, [rejectNonFinite](double a, double b) {
                        if (b == 0.0 && rejectNonFinite)
                            throw FunctionEvaluationError("division by zero");
                        return a / b;
                    });
                    break;
                case Op::Power: binary(stack, top, [](double a, double b) { return std::pow(a, b); }); break;
                case Op::Less: binary(stack, top, [](double a, double b) { return a < b; }); break;
                case Op::LessEqual: binary(stack, top, [](double a, double b) { return a <= b; }); break;
                case Op::Greater: binary(stack, top, [](double a, double b) { return a > b; }); break;
                case Op::GreaterEqual: binary(stack, top, [](double a, double b) { return a >= b; }); break;
                case Op::Equal: binary(stack, top, [](double a, double b) { return a == b; }); break;
                case Op::NotEqual: binary(stack, top, [](double a, double b) { return a != b; }); break;
                case Op::JumpIfZero: {
                    if (top == 0) throw FunctionEvaluationError("condition stack underflow");
                    const double cond = stack[--top];
                    if (cond == 0.0 || std::isnan(cond)) pc = instruction.jump_target;
                    break;
                }
                case Op::Jump: pc = instruction.jump_target; break;
                case Op::Function: {
                    if (top < instruction.argc) throw FunctionEvaluationError("function stack underflow");
                    const auto first = top - instruction.argc;
                    const auto value = function_vm_detail::evaluateBuiltin(instruction.function, stack.data() + first);
                    top = first;
                    stack[top++] = value;
                    break;
                }
            }
            if (rejectNonFinite && top != 0 && !std::isfinite(stack[top - 1]))
                throw FunctionEvaluationError("non-finite function result");
        }
        if (top != 1) throw FunctionEvaluationError("function did not produce one value");
        return stack[0];
    }

    const std::vector<ParameterId>& parameterDependencies() const noexcept { return parameter_dependencies_; }
    const std::vector<ObservableId>& observableDependencies() const noexcept { return observable_dependencies_; }
    const std::vector<std::string>& dependencies() const noexcept { return dependencies_; }
    bool isImmutable() const noexcept { return true; }
    std::shared_ptr<const function_vm_detail::Bytecode> sharedCode() const noexcept { return code_; }

private:
    explicit CompiledFunction(std::shared_ptr<const function_vm_detail::Bytecode> code,
                              FunctionCompilerOptions options,
                              std::vector<ParameterId> parameter_dependencies,
                              std::vector<ObservableId> observable_dependencies,
                              std::uint64_t bound_layout_id)
        : code_(std::move(code)), options_(options),
          parameter_dependencies_(std::move(parameter_dependencies)),
          observable_dependencies_(std::move(observable_dependencies)),
          bound_layout_id_(bound_layout_id) {}

    template <class Fn>
    static void binary(std::array<double, 256>& stack, std::size_t& top, Fn&& fn) {
        if (top < 2) throw FunctionEvaluationError("operator stack underflow");
        const auto right = stack[--top];
        stack[top - 1] = fn(stack[top - 1], right);
    }

    std::shared_ptr<const function_vm_detail::Bytecode> code_;
    FunctionCompilerOptions options_;
    std::vector<ParameterId> parameter_dependencies_;
    std::vector<ObservableId> observable_dependencies_;
    std::vector<std::string> dependencies_;
    std::uint64_t bound_layout_id_{0};
    friend class FunctionCompiler;
};

class FunctionCompiler {
public:
    explicit FunctionCompiler(FunctionCompilerOptions options = {}) : options_(options) {}

    CompiledFunction compile(const std::string& source, const FunctionEnvironment& environment) const {
        auto code = std::make_shared<function_vm_detail::Bytecode>();
        std::vector<ParameterId> parameters;
        std::vector<ObservableId> observables;
        function_vm_detail::Parser parser(source, environment, *code, parameters, observables);
        parser.parse();
        return CompiledFunction(std::move(code), options_, std::move(parameters),
                                std::move(observables), environment.layoutId());
    }

private:
    FunctionCompilerOptions options_;
};

inline void validatePropensity(double value) {
    if (!std::isfinite(value) || value < 0.0) throw InvalidPropensity("invalid propensity");
}

inline std::size_t allocationCounter() noexcept {
    return 0;
}

} // namespace nfnext
