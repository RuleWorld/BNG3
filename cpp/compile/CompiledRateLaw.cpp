#include "CompiledRateLaw.hpp"
#include "ast/Expression.hpp"
#include "ast/ExpressionBuiltins.hpp"
#include "ast/Function.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

#include "SymbolTable.hpp"

namespace bng::compile {

namespace {

std::string encodeHex(const std::string& value) {
    static constexpr char digits[] = "0123456789abcdef";
    std::string encoded;
    encoded.reserve(value.size() * 2);
    for (const unsigned char byte : value) {
        encoded.push_back(digits[byte >> 4]);
        encoded.push_back(digits[byte & 0x0f]);
    }
    return encoded;
}

std::string lower(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return value;
}

bool isTruthy(double value) noexcept {
    return value != 0.0 && !std::isnan(value);
}

bool isReactantCountName(const std::string& name) {
    return name.size() == 10 && name.compare(0, 9, "reactant_") == 0 &&
           name.back() >= '1' && name.back() <= '9';
}

RateLawKind classifyFunction(const std::string& rawName) {
    const auto name = lower(rawName);
    if (name == "arrhenius") return RateLawKind::ArrheniusEnergy;
    if (name == "sat") return RateLawKind::Saturation;
    if (name == "mm") return RateLawKind::MichaelisMenten;
    if (name == "hill") return RateLawKind::Hill;
    if (name == "functionproduct") return RateLawKind::FunctionProduct;
    if (name == "hybrid") return RateLawKind::Hybrid;
    return RateLawKind::Expression;
}

BuiltinFunction builtinFunction(const std::string& rawName) {
    const auto name = lower(rawName);
    if (name == "abs") return BuiltinFunction::Abs;
    if (name == "acos") return BuiltinFunction::Acos;
    if (name == "acosh") return BuiltinFunction::Acosh;
    if (name == "asin") return BuiltinFunction::Asin;
    if (name == "asinh") return BuiltinFunction::Asinh;
    if (name == "atan") return BuiltinFunction::Atan;
    if (name == "atanh") return BuiltinFunction::Atanh;
    if (name == "avg") return BuiltinFunction::Avg;
    if (name == "ceil") return BuiltinFunction::Ceil;
    if (name == "cos") return BuiltinFunction::Cos;
    if (name == "cosh") return BuiltinFunction::Cosh;
    if (name == "e" || name == "_e") return BuiltinFunction::E;
    if (name == "exp") return BuiltinFunction::Exp;
    if (name == "factorial") return BuiltinFunction::Factorial;
    if (name == "floor") return BuiltinFunction::Floor;
    if (name == "if") return BuiltinFunction::If;
    if (name == "ln") return BuiltinFunction::Ln;
    if (name == "log10") return BuiltinFunction::Log10;
    if (name == "log2") return BuiltinFunction::Log2;
    if (name == "max") return BuiltinFunction::Max;
    if (name == "min") return BuiltinFunction::Min;
    if (name == "mratio") return BuiltinFunction::MRatio;
    if (name == "pi" || name == "_pi") return BuiltinFunction::Pi;
    if (name == "piecewise_undefined") return BuiltinFunction::PiecewiseUndefined;
    if (name == "quotient") return BuiltinFunction::Quotient;
    if (name == "rem") return BuiltinFunction::Rem;
    if (name == "rint") return BuiltinFunction::Rint;
    if (name == "sign") return BuiltinFunction::Sign;
    if (name == "sin") return BuiltinFunction::Sin;
    if (name == "sinh") return BuiltinFunction::Sinh;
    if (name == "sqrt") return BuiltinFunction::Sqrt;
    if (name == "sum") return BuiltinFunction::Sum;
    if (name == "tan") return BuiltinFunction::Tan;
    if (name == "tanh") return BuiltinFunction::Tanh;
    // Only the exact lower-case spellings are time operands.  The rest of the
    // builtin dispatch is case-insensitive, but an SBML model may legitimately
    // declare a parameter or function named ``T``; treating it as the time
    // builtin would silently evaluate it to zero.
    if (rawName == "t" || rawName == "time") return BuiltinFunction::Time;
    if (name == "time") return BuiltinFunction::Time;
    if (name == "delay") return BuiltinFunction::Delay;
    if (name == "arrhenius") return BuiltinFunction::Arrhenius;
    if (name == "sat") return BuiltinFunction::Saturation;
    if (name == "mm") return BuiltinFunction::MichaelisMenten;
    if (name == "hill") return BuiltinFunction::Hill;
    if (name == "functionproduct") return BuiltinFunction::FunctionProduct;
    if (name == "hybrid") return BuiltinFunction::Hybrid;
    if (name == "tfun") return BuiltinFunction::TableFunction;
    if (name == "distrib_bernoulli") return BuiltinFunction::DistribBernoulli;
    if (name == "distrib_binomial") return BuiltinFunction::DistribBinomial;
    if (name == "distrib_cauchy") return BuiltinFunction::DistribCauchy;
    if (name == "distrib_chisquare") return BuiltinFunction::DistribChisquare;
    if (name == "distrib_exponential") return BuiltinFunction::DistribExponential;
    if (name == "distrib_gamma") return BuiltinFunction::DistribGamma;
    if (name == "distrib_laplace") return BuiltinFunction::DistribLaplace;
    if (name == "distrib_lognormal") return BuiltinFunction::DistribLognormal;
    if (name == "distrib_normal") return BuiltinFunction::DistribNormal;
    if (name == "distrib_poisson") return BuiltinFunction::DistribPoisson;
    if (name == "distrib_rayleigh") return BuiltinFunction::DistribRayleigh;
    if (name == "distrib_uniform") return BuiltinFunction::DistribUniform;
    return BuiltinFunction::Unknown;
}

bool isBuiltinFunction(const std::string& rawName) {
    return builtinFunction(rawName) != BuiltinFunction::Unknown;
}

UnaryOp unaryOperator(const std::string& op) {
    if (op == "+") return UnaryOp::Plus;
    if (op == "-") return UnaryOp::Negate;
    if (op == "!" || op == "~" || lower(op) == "not") return UnaryOp::LogicalNot;
    return UnaryOp::Unknown;
}

BinaryOp binaryOperator(const std::string& op) {
    if (op == "+") return BinaryOp::Add;
    if (op == "-") return BinaryOp::Subtract;
    if (op == "*") return BinaryOp::Multiply;
    if (op == "/") return BinaryOp::Divide;
    if (op == "%") return BinaryOp::Modulo;
    if (op == "^" || op == "**") return BinaryOp::Power;
    if (op == "<") return BinaryOp::Less;
    if (op == "<=") return BinaryOp::LessEqual;
    if (op == ">") return BinaryOp::Greater;
    if (op == ">=") return BinaryOp::GreaterEqual;
    if (op == "==" || op == "=") return BinaryOp::Equal;
    if (op == "!=" || op == "~=") return BinaryOp::NotEqual;
    if (op == "&&" || lower(op) == "and") return BinaryOp::LogicalAnd;
    if (op == "||" || lower(op) == "or") return BinaryOp::LogicalOr;
    if (op == "^^" || lower(op) == "xor") return BinaryOp::LogicalXor;
    return BinaryOp::Unknown;
}

void addReference(std::vector<SymbolRef>& references, SymbolRef reference) {
    if (std::find_if(references.begin(), references.end(), [&](const auto& existing) {
            return existing.kind == reference.kind && existing.index == reference.index;
        }) == references.end()) {
        references.push_back(reference);
    }
}

void unresolved(std::vector<Diagnostic>& diagnostics, const std::string& name) {
    Diagnostic diagnostic;
    diagnostic.code = DiagnosticCode::InvalidModel;
    diagnostic.severity = Severity::Error;
    diagnostic.category = ValidationCategory::Expressions;
    diagnostic.entity = name;
    diagnostic.message = "unresolved expression symbol: " + name;
    diagnostics.push_back(std::move(diagnostic));
}

void ambiguousReference(std::vector<Diagnostic>& diagnostics,
                        const std::string& name,
                        const char* kindA,
                        const char* kindB) {
    Diagnostic diagnostic;
    diagnostic.code = DiagnosticCode::InvalidModel;
    diagnostic.severity = Severity::Error;
    diagnostic.category = ValidationCategory::Symbols;
    diagnostic.entity = name;
    diagnostic.message = "ambiguous reference to '" + name + "': " +
                         kindA + " collides with " + kindB + " of the same name";
    diagnostics.push_back(std::move(diagnostic));
}

ResolvedExpression resolveExpression(const ast::Expression& expression,
                                     const SymbolTable& symbols,
                                     std::vector<SymbolRef>& references,
                                     std::vector<Diagnostic>& diagnostics,
                                     const std::unordered_set<std::string>& localNames) {
    ResolvedExpression resolved;
    resolved.source = expression.toString();
    switch (expression.kind()) {
    case ast::ExpressionKind::Number:
        resolved.kind = ResolvedExpressionKind::Number;
        resolved.numberValue = expression.numberValue();
        return resolved;
    case ast::ExpressionKind::Identifier: {
        resolved.operation = expression.name();
        if (localNames.count(expression.name()) != 0) {
            resolved.kind = ResolvedExpressionKind::LocalRef;
            resolved.localName = expression.name();
            return resolved;
        }
        if (expression.name().rfind("__substrate_", 0) == 0 ||
            expression.name().rfind("__hill_active_", 0) == 0 ||
            (expression.name().rfind("__tfun_", 0) == 0 && expression.name().size() > 9 &&
             expression.name().substr(expression.name().size() - 2) == "__")) {
            resolved.kind = ResolvedExpressionKind::LocalRef;
            resolved.localName = expression.name();
            return resolved;
        }
        if (expression.name() == "time") {
            resolved.kind = ResolvedExpressionKind::TimeRef;
            resolved.operation = expression.name();
            resolved.builtin = BuiltinFunction::Time;
            return resolved;
        }
        if (expression.name() == "_PI") {
            resolved.kind = ResolvedExpressionKind::Number;
            resolved.numberValue = 3.141592653589793238462643383279502884;
            return resolved;
        }
        if (expression.name() == "_e") {
            resolved.kind = ResolvedExpressionKind::Number;
            resolved.numberValue = 2.718281828459045235360287471352662498;
            return resolved;
        }
        if (expression.name().size() == 10 &&
            expression.name().compare(0, 9, "reactant_") == 0 &&
            expression.name().back() >= '1' && expression.name().back() <= '9') {
            resolved.kind = ResolvedExpressionKind::ReactantCountRef;
            resolved.reactantIndex = static_cast<std::size_t>(expression.name().back() - '1');
            resolved.localName = expression.name();
            return resolved;
        }
        if (const auto parameter = symbols.resolveParameter(expression.name())) {
            resolved.kind = ResolvedExpressionKind::ParameterRef;
            resolved.symbol = SymbolRef{SymbolKind::Parameter, parameter->value()};
        } else if (const auto observable = symbols.resolveObservable(expression.name())) {
            resolved.kind = ResolvedExpressionKind::ObservableRef;
            resolved.symbol = SymbolRef{SymbolKind::Observable, observable->value()};
        } else if (const auto function = symbols.resolveFunction(expression.name())) {
            resolved.kind = ResolvedExpressionKind::FunctionRef;
            resolved.symbol = SymbolRef{SymbolKind::Function, function->value()};
        } else if (expression.name() == "t") {
            resolved.kind = ResolvedExpressionKind::TimeRef;
            resolved.operation = expression.name();
            resolved.builtin = BuiltinFunction::Time;
            return resolved;
        } else if (expression.name() == "_Na") {
            resolved.kind = ResolvedExpressionKind::Number;
            resolved.numberValue = 6.02214076e23;
            // Preserve the source token for the NFsim text boundary when the
            // model does not declare _Na as an overriding parameter.
            resolved.operation = expression.name();
            return resolved;
        } else {
            resolved.kind = ResolvedExpressionKind::Unresolved;
            unresolved(diagnostics, expression.name());
        }
        if (resolved.symbol.has_value()) addReference(references, *resolved.symbol);
        return resolved;
    }
    case ast::ExpressionKind::Function: {
        // NFsim exposes reactant_N() as a mapping-local count placeholder.
        // It is commonly written with call syntax in legacy function/rate
        // sections even though it is not a user-defined model function.
        if (expression.args().empty() && isReactantCountName(expression.name())) {
            resolved.kind = ResolvedExpressionKind::ReactantCountRef;
            resolved.reactantIndex =
                static_cast<std::size_t>(expression.name().back() - '1');
            resolved.localName = expression.name();
            return resolved;
        }
        // A declared model function must win over a builtin of the same
        // (lowercased) spelling.  The parser lowercases function names, so a
        // model function named ``E()`` otherwise resolves to the builtin
        // ``e`` (Euler's constant) before the symbol table is consulted, and
        // its dynamic value is silently replaced by a constant.  The
        // ObservableRef path below already gives declared functions priority;
        // keep the call path consistent.
        resolved.operation = expression.name();
        resolved.call = true;
        if (const auto function = symbols.resolveFunction(expression.name())) {
            resolved.kind = ResolvedExpressionKind::FunctionRef;
            addReference(references, SymbolRef{SymbolKind::Function, function->value()});
            resolved.symbol = SymbolRef{SymbolKind::Function, function->value()};
        } else {
            const auto builtin = builtinFunction(expression.name());
            if (builtin != BuiltinFunction::Unknown) {
                resolved.kind = ResolvedExpressionKind::BuiltinCall;
                resolved.builtin = builtin;
            } else if (expression.args().empty()) {
                if (const auto parameter = symbols.resolveParameter(expression.name())) {
                    // BNG2 parity: zero-argument call syntax param() references
                    // a declared parameter (common in PySB-exported models).
                    resolved.kind = ResolvedExpressionKind::ParameterRef;
                    resolved.call = false;
                    addReference(references, SymbolRef{SymbolKind::Parameter, parameter->value()});
                    resolved.symbol = SymbolRef{SymbolKind::Parameter, parameter->value()};
                } else {
                    unresolved(diagnostics, expression.name());
                    resolved.kind = ResolvedExpressionKind::Unresolved;
                }
            } else {
                unresolved(diagnostics, expression.name());
                resolved.kind = ResolvedExpressionKind::Unresolved;
            }
        }
        for (const auto& argument : expression.args()) {
            resolved.arguments.push_back(
                resolveExpression(argument, symbols, references, diagnostics, localNames));
        }
        return resolved;
    }
    case ast::ExpressionKind::ObservableRef: {
        if (expression.args().empty() && isReactantCountName(expression.name())) {
            resolved.kind = ResolvedExpressionKind::ReactantCountRef;
            resolved.reactantIndex =
                static_cast<std::size_t>(expression.name().back() - '1');
            resolved.localName = expression.name();
            return resolved;
        }
        resolved.operation = expression.name();
        resolved.call = true;
        if (const auto observable = symbols.resolveObservable(expression.name())) {
            resolved.kind = ResolvedExpressionKind::ObservableRef;
            addReference(references, SymbolRef{SymbolKind::Observable, observable->value()});
            resolved.symbol = SymbolRef{SymbolKind::Observable, observable->value()};
        } else if (const auto function = symbols.resolveFunction(expression.name())) {
            // The parser uses ObservableRef for the legacy zero-argument and
            // function-shaped spelling of named model functions. Resolve the
            // declaration kind from the symbol table instead of treating the
            // AST node kind as semantic truth.
            resolved.kind = ResolvedExpressionKind::FunctionRef;
            addReference(references, SymbolRef{SymbolKind::Function, function->value()});
            resolved.symbol = SymbolRef{SymbolKind::Function, function->value()};
        } else if (expression.args().empty() &&
                   symbols.resolveParameter(expression.name()).has_value()) {
            // BNG2 parity: zero-argument call syntax param() references a
            // declared parameter (used by PySB-exported models such as Fröhlich 2023).
            const auto parameter = symbols.resolveParameter(expression.name());
            resolved.kind = ResolvedExpressionKind::ParameterRef;
            resolved.call = false;
            addReference(references, SymbolRef{SymbolKind::Parameter, parameter->value()});
            resolved.symbol = SymbolRef{SymbolKind::Parameter, parameter->value()};
        } else {
            const auto builtin = builtinFunction(expression.name());
            if (builtin != BuiltinFunction::Unknown) {
                resolved.kind = ResolvedExpressionKind::BuiltinCall;
                resolved.builtin = builtin;
            } else {
                unresolved(diagnostics, expression.name());
                resolved.kind = ResolvedExpressionKind::Unresolved;
            }
        }
        for (const auto& argument : expression.args()) {
            resolved.arguments.push_back(
                resolveExpression(argument, symbols, references, diagnostics, localNames));
        }
        return resolved;
    }
    case ast::ExpressionKind::Unary:
    case ast::ExpressionKind::Binary: {
        resolved.kind = expression.kind() == ast::ExpressionKind::Unary
                            ? ResolvedExpressionKind::Unary
                            : ResolvedExpressionKind::Binary;
        resolved.operation = expression.name();
        if (expression.kind() == ast::ExpressionKind::Unary) {
            resolved.unaryOp = unaryOperator(expression.name());
        } else {
            resolved.binaryOp = binaryOperator(expression.name());
        }
        for (const auto& argument : expression.args()) {
            resolved.arguments.push_back(
                resolveExpression(argument, symbols, references, diagnostics, localNames));
        }
        return resolved;
    }
    case ast::ExpressionKind::TableFunction:
        resolved.kind = ResolvedExpressionKind::TableFunction;
        resolved.operation = expression.tableMethod();
        resolved.builtin = BuiltinFunction::TableFunction;
        resolved.tableX = expression.tableXValues();
        resolved.tableY = expression.tableYValues();
        resolved.tableFile = expression.tableFilePath();
        resolved.tableMethod = expression.tableMethod();
        for (const auto& argument : expression.args()) {
            resolved.arguments.push_back(
                resolveExpression(argument, symbols, references, diagnostics, localNames));
        }
        return resolved;
    }
    return resolved;
}

void collectDependencies(const ResolvedExpression& expression,
                         RateDependencySummary& dependencies) {
    switch (expression.kind) {
    case ResolvedExpressionKind::ParameterRef:
        dependencies.parameter = true;
        break;
    case ResolvedExpressionKind::ObservableRef:
        dependencies.observable = true;
        break;
    case ResolvedExpressionKind::FunctionRef:
        dependencies.function = true;
        break;
    case ResolvedExpressionKind::LocalRef:
        dependencies.local = true;
        if (expression.localName.rfind("__substrate_", 0) == 0 ||
            expression.localName.rfind("__hill_active_", 0) == 0) {
            dependencies.reactantCount = true;
        } else if (expression.localName.rfind("__tfun_", 0) == 0) {
            dependencies.tableFunction = true;
            if (expression.localName.find("_AT_") == std::string::npos) {
                dependencies.time = true;
            }
        }
        break;
    case ResolvedExpressionKind::ReactantCountRef:
        dependencies.reactantCount = true;
        break;
    case ResolvedExpressionKind::TimeRef:
        dependencies.time = true;
        break;
    case ResolvedExpressionKind::TableFunction:
        dependencies.tableFunction = true;
        break;
    case ResolvedExpressionKind::BuiltinCall:
        if (expression.builtin == BuiltinFunction::Time) {
            dependencies.time = true;
        }
        if (expression.builtin == BuiltinFunction::Delay) {
            dependencies.time = true;
            dependencies.observable = true;
            dependencies.delay = true;
        }
        if (expression.builtin == BuiltinFunction::TableFunction) {
            dependencies.tableFunction = true;
        }
        break;
    case ResolvedExpressionKind::Unresolved:
        dependencies.unresolved = true;
        break;
    case ResolvedExpressionKind::Number:
    case ResolvedExpressionKind::Unary:
    case ResolvedExpressionKind::Binary:
        break;
    }

    for (const auto& argument : expression.arguments) {
        collectDependencies(argument, dependencies);
    }
}

std::string tableFileKey(const std::string& tableFile, const std::string& tableMethod) {
    const std::string base = "file_hex_" + encodeHex(tableFile);
    const std::string method = lower(tableMethod);
    if (method.empty() || method == "linear") {
        return base;
    }
    return base + "_" + encodeHex(method);
}

std::optional<ast::Expression> expandZeroArgArrhenius(
    const ast::Expression& expression,
    const SymbolTable& symbols,
    const std::unordered_set<std::string>& localNames,
    const std::vector<ast::Function>& functions) {
    if (functions.empty()) return std::nullopt;
    std::unordered_set<std::string> visited;
    const ast::Expression* current = &expression;
    while (true) {
        if (current->kind() != ast::ExpressionKind::Function &&
            current->kind() != ast::ExpressionKind::ObservableRef &&
            current->kind() != ast::ExpressionKind::Identifier) {
            return std::nullopt;
        }
        if (!current->args().empty()) return std::nullopt;
        const std::string& name = current->name();
        if (localNames.count(name) != 0) return std::nullopt;
        if (current->kind() == ast::ExpressionKind::Identifier &&
            symbols.resolveParameter(name).has_value()) {
            return std::nullopt;
        }
        if (symbols.resolveObservable(name).has_value()) return std::nullopt;
        if (!visited.insert(name).second) return std::nullopt;

        const auto fnIt = std::find_if(
            functions.begin(), functions.end(), [&](const ast::Function& fn) {
                return fn.getName() == name && fn.getArgs().empty();
            });
        if (fnIt == functions.end()) return std::nullopt;
        const auto& body = fnIt->getExpression();
        if ((body.kind() == ast::ExpressionKind::Function ||
             body.kind() == ast::ExpressionKind::ObservableRef) &&
            classifyFunction(body.name()) == RateLawKind::ArrheniusEnergy &&
            !symbols.resolveFunction(body.name()).has_value() &&
            !symbols.resolveObservable(body.name()).has_value()) {
            return body;
        }
        current = &body;
    }
}

} // namespace


bool ResolvedExpression::fullyResolved() const noexcept {
    if (kind == ResolvedExpressionKind::Unresolved) return false;
    if (kind == ResolvedExpressionKind::Unary &&
        (!unaryOp.has_value() || *unaryOp == UnaryOp::Unknown)) return false;
    if (kind == ResolvedExpressionKind::Binary &&
        (!binaryOp.has_value() || *binaryOp == BinaryOp::Unknown)) return false;
    if (kind == ResolvedExpressionKind::BuiltinCall &&
        (!builtin.has_value() || *builtin == BuiltinFunction::Unknown)) return false;
    return std::all_of(arguments.begin(), arguments.end(),
                       [](const ResolvedExpression& argument) {
                           return argument.fullyResolved();
                       });
}

CompiledRateLaw CompiledRateLaw::compile(const ast::Expression& expression) {
    const auto simplified = ast::partialEvaluate(expression);
    CompiledRateLaw compiled;
    compiled.sourceExpression = expression.toString();
    if (simplified.kind() == ast::ExpressionKind::Function ||
        simplified.kind() == ast::ExpressionKind::ObservableRef) {
        compiled.kind = classifyFunction(simplified.name());
        compiled.arguments = simplified.args();
    }
    // This overload has no symbol table, so it cannot make a dependency
    // summary safe for backend classification.
    compiled.dependencies_.unresolved = true;
    return compiled;
}

CompiledRateLaw CompiledRateLaw::compile(const ast::Expression& expression,
                                         const SymbolTable& symbols) {
    return compile(expression, symbols, {});
}

CompiledRateLaw CompiledRateLaw::compile(
    const ast::Expression& expression,
    const SymbolTable& symbols,
    const std::vector<std::string>& localNames) {
    return compile(expression, symbols, localNames,
                   std::vector<ast::Function>{});
}

CompiledRateLaw CompiledRateLaw::compile(
    const ast::Expression& expression,
    const SymbolTable& symbols,
    const std::vector<std::string>& localNames,
    const std::vector<ast::Function>& functions) {
    const std::unordered_set<std::string> lexicalNames(
        localNames.begin(), localNames.end());
    auto simplified = ast::partialEvaluate(expression, functions);
    if (const auto expandedArrhenius =
            expandZeroArgArrhenius(simplified, symbols, lexicalNames, functions);
        expandedArrhenius.has_value()) {
        simplified = ast::partialEvaluate(*expandedArrhenius, functions);
    }
    auto compiled = compile(simplified);
    compiled.sourceExpression = expression.toString();
    compiled.dependencies_ = {};
    compiled.resolved_ = resolveExpression(
        simplified, symbols, compiled.references_, compiled.diagnostics_, lexicalNames);
    collectDependencies(compiled.resolved_, compiled.dependencies_);
    compiled.dependencies_.unresolved =
        compiled.dependencies_.unresolved || !compiled.resolved_.fullyResolved();
    return compiled;
}

bool isBuiltinFunctionName(std::string_view name) {
    return builtinFunction(std::string(name)) != BuiltinFunction::Unknown;
}

double ResolvedExpression::evaluate(const RateEvaluationContext& context) const {
    switch (kind) {
    case ResolvedExpressionKind::Number:
        return numberValue;

    case ResolvedExpressionKind::TimeRef:
        return context.time;

    case ResolvedExpressionKind::ParameterRef: {
        const std::string& name = !operation.empty() ? operation : source;
        if (context.resolveParameter && symbol.has_value() &&
            symbol->kind == SymbolKind::Parameter) {
            return context.resolveParameter(symbol->index, name);
        }
        if (context.resolveIdentifier) {
            return context.resolveIdentifier(name);
        }
        return numberValue;
    }

    case ResolvedExpressionKind::ObservableRef: {
        const std::string& name = !operation.empty() ? operation : source;
        if (context.resolveObservable && symbol.has_value() &&
            symbol->kind == SymbolKind::Observable) {
            return context.resolveObservable(symbol->index, name);
        }
        if (context.resolveIdentifier) {
            return context.resolveIdentifier(name);
        }
        return 0.0;
    }

    case ResolvedExpressionKind::ReactantCountRef: {
        if (context.resolveReactantCount) {
            return context.resolveReactantCount(reactantIndex);
        }
        if (context.resolveIdentifier) {
            return context.resolveIdentifier("reactant_" + std::to_string(reactantIndex + 1));
        }
        return 0.0;
    }

    case ResolvedExpressionKind::LocalRef: {
        if (context.resolveLocal) {
            return context.resolveLocal(localName);
        }
        if (context.resolveIdentifier) {
            return context.resolveIdentifier(localName);
        }
        return 0.0;
    }

    case ResolvedExpressionKind::Unary: {
        if (arguments.empty()) return 0.0;
        const double val = arguments[0].evaluate(context);
        if (!unaryOp.has_value()) return val;
        switch (*unaryOp) {
        case UnaryOp::Plus: return val;
        case UnaryOp::Negate: return -val;
        case UnaryOp::LogicalNot: return !isTruthy(val) ? 1.0 : 0.0;
        default: return val;
        }
    }

    case ResolvedExpressionKind::Binary: {
        if (arguments.size() < 2) return 0.0;
        if (!binaryOp.has_value()) return 0.0;
        const double lhs = arguments[0].evaluate(context);
        if (*binaryOp == BinaryOp::LogicalAnd) {
            if (!isTruthy(lhs)) return 0.0;
            return isTruthy(arguments[1].evaluate(context)) ? 1.0 : 0.0;
        }
        if (*binaryOp == BinaryOp::LogicalOr) {
            if (isTruthy(lhs)) return 1.0;
            return isTruthy(arguments[1].evaluate(context)) ? 1.0 : 0.0;
        }
        const double rhs = arguments[1].evaluate(context);
        switch (*binaryOp) {
        case BinaryOp::Add: return lhs + rhs;
        case BinaryOp::Subtract: return lhs - rhs;
        case BinaryOp::Multiply: return lhs * rhs;
        case BinaryOp::Divide: return lhs / rhs;
        case BinaryOp::Modulo: return std::fmod(lhs, rhs);
        case BinaryOp::Power: return std::pow(lhs, rhs);
        case BinaryOp::Less: return (lhs < rhs) ? 1.0 : 0.0;
        case BinaryOp::LessEqual: return (lhs <= rhs) ? 1.0 : 0.0;
        case BinaryOp::Greater: return (lhs > rhs) ? 1.0 : 0.0;
        case BinaryOp::GreaterEqual: return (lhs >= rhs) ? 1.0 : 0.0;
        case BinaryOp::Equal: return (lhs == rhs) ? 1.0 : 0.0;
        case BinaryOp::NotEqual: return (lhs != rhs) ? 1.0 : 0.0;
        case BinaryOp::LogicalXor: return (isTruthy(lhs) != isTruthy(rhs)) ? 1.0 : 0.0;
        default: return 0.0;
        }
    }

    case ResolvedExpressionKind::BuiltinCall: {
        if (!builtin.has_value()) return 0.0;
        const auto evalArg = [&](std::size_t idx) -> double {
            return (idx < arguments.size()) ? arguments[idx].evaluate(context) : 0.0;
        };

        switch (*builtin) {
        case BuiltinFunction::Time:
            return context.time;
        case BuiltinFunction::Abs:
            return std::abs(evalArg(0));
        case BuiltinFunction::Acos:
            return std::acos(evalArg(0));
        case BuiltinFunction::Acosh:
            return std::acosh(evalArg(0));
        case BuiltinFunction::Asin:
            return std::asin(evalArg(0));
        case BuiltinFunction::Asinh:
            return std::asinh(evalArg(0));
        case BuiltinFunction::Atan:
            return std::atan(evalArg(0));
        case BuiltinFunction::Atanh:
            return std::atanh(evalArg(0));
        case BuiltinFunction::Ceil:
            return std::ceil(evalArg(0));
        case BuiltinFunction::Cos:
            return std::cos(evalArg(0));
        case BuiltinFunction::Cosh:
            return std::cosh(evalArg(0));
        case BuiltinFunction::E:
            return 2.718281828459045235360287471352662498;
        case BuiltinFunction::Exp:
            return std::exp(evalArg(0));
        case BuiltinFunction::Floor:
            return std::floor(evalArg(0));
        case BuiltinFunction::Factorial: {
            if (arguments.size() != 1) {
                throw std::runtime_error("Function 'factorial' expects 1 argument(s)");
            }
            const double val = evalArg(0);
            if (!std::isfinite(val) || val < 0.0 || std::floor(val) != val) {
                throw std::domain_error("Function 'factorial' expects a non-negative integer");
            }
            if (val > 170.0) {
                throw std::overflow_error("Function 'factorial' overflows double precision");
            }
            double res = 1.0;
            for (double i = 2.0; i <= val; i += 1.0) res *= i;
            return res;
        }
        case BuiltinFunction::If:
            return isTruthy(evalArg(0)) ? evalArg(1) : evalArg(2);
        case BuiltinFunction::Ln:
            return std::log(evalArg(0));
        case BuiltinFunction::Log10:
            return std::log10(evalArg(0));
        case BuiltinFunction::Log2:
            return std::log2(evalArg(0));
        case BuiltinFunction::Max: {
            if (arguments.empty()) {
                throw std::runtime_error("Function 'max' expects at least one argument");
            }
            double m = evalArg(0);
            for (std::size_t i = 1; i < arguments.size(); ++i) {
                const double next = evalArg(i);
                m = (std::isnan(m) || std::isnan(next))
                    ? std::numeric_limits<double>::quiet_NaN()
                    : std::max(m, next);
            }
            return m;
        }
        case BuiltinFunction::Min: {
            if (arguments.empty()) {
                throw std::runtime_error("Function 'min' expects at least one argument");
            }
            double m = evalArg(0);
            for (std::size_t i = 1; i < arguments.size(); ++i) {
                const double next = evalArg(i);
                m = (std::isnan(m) || std::isnan(next))
                    ? std::numeric_limits<double>::quiet_NaN()
                    : std::min(m, next);
            }
            return m;
        }
        case BuiltinFunction::MRatio:
            return bng::ast::builtins::evaluateMratio(
                evalArg(0), evalArg(1), evalArg(2));
        case BuiltinFunction::Pi:
            return 3.141592653589793238462643383279502884;
        case BuiltinFunction::PiecewiseUndefined:
            throw std::runtime_error(bng::ast::builtins::kPiecewiseUndefinedMessage);
        case BuiltinFunction::Quotient:
            return bng::ast::builtins::evaluateQuotient(evalArg(0), evalArg(1));
        case BuiltinFunction::Rem:
            return bng::ast::builtins::evaluateRemainder(evalArg(0), evalArg(1));
        case BuiltinFunction::Rint:
            return std::floor(evalArg(0) + 0.5);
        case BuiltinFunction::Sign: {
            const double val = evalArg(0);
            if (std::isnan(val)) return val;
            return (val > 0.0) ? 1.0 : ((val < 0.0) ? -1.0 : 0.0);
        }
        case BuiltinFunction::Sin:
            return std::sin(evalArg(0));
        case BuiltinFunction::Sinh:
            return std::sinh(evalArg(0));
        case BuiltinFunction::Sqrt:
            return std::sqrt(evalArg(0));
        case BuiltinFunction::Sum: {
            double s = 0.0;
            for (std::size_t i = 0; i < arguments.size(); ++i) s += evalArg(i);
            return s;
        }
        case BuiltinFunction::Avg: {
            if (arguments.empty()) return 0.0;
            const double count = static_cast<double>(arguments.size());
            std::vector<double> values;
            values.reserve(arguments.size());
            double sum = 0.0;
            bool allFinite = true;
            for (std::size_t i = 0; i < arguments.size(); ++i) {
                const double v = evalArg(i);
                if (!std::isfinite(v)) allFinite = false;
                values.push_back(v);
                sum += v;
            }
            if (!std::isfinite(sum)) {
                double halfScaledSum = 0.0;
                for (const double v : values) {
                    halfScaledSum += (v * 0.5) / count;
                }
                const double result = halfScaledSum * 2.0;
                if (allFinite && !std::isfinite(result)) {
                    return std::copysign(
                        std::numeric_limits<double>::max(), halfScaledSum);
                }
                return result;
            }
            return sum / count;
        }
        case BuiltinFunction::Tan:
            return std::tan(evalArg(0));
        case BuiltinFunction::Tanh:
            return std::tanh(evalArg(0));
        case BuiltinFunction::Delay: {
            if (arguments.size() != 2) {
                throw std::runtime_error("Function 'delay' expects 2 argument(s)");
            }
            const double tau = evalArg(1);
            if (!std::isfinite(tau) || tau < 0.0) {
                throw std::runtime_error(
                    "delay duration must be finite and nonnegative");
            }
            if (tau == 0.0) return evalArg(0);
            if (!context.resolveDelay) {
                throw std::runtime_error(
                    "delay(expr, tau) requires a historical-state evaluator");
            }
            return context.resolveDelay(arguments[0], context.time - tau);
        }
        case BuiltinFunction::Saturation: {
            if (arguments.size() != 3) {
                throw std::runtime_error("Function 'Sat' expects 3 argument(s)");
            }
            return bng::ast::builtins::evaluateSaturation(
                evalArg(0), evalArg(1), evalArg(2));
        }
        case BuiltinFunction::MichaelisMenten: {
            if (arguments.size() == 4) {
                return bng::ast::builtins::evaluateMichaelisMenten4(
                    evalArg(0), evalArg(1), evalArg(2), evalArg(3));
            }
            if (arguments.size() != 3) {
                throw std::runtime_error("Function 'MM' expects 3 argument(s)");
            }
            return bng::ast::builtins::evaluateSaturation(
                evalArg(0), evalArg(1), evalArg(2));
        }
        case BuiltinFunction::Hill: {
            if (arguments.size() != 4) {
                throw std::runtime_error("Function 'Hill' expects 4 argument(s)");
            }
            const double Vmax = evalArg(0);
            const double Kh = evalArg(1);
            const double n = evalArg(2);
            const double S = evalArg(3);
            return ast::builtins::evaluateHillRate(Vmax, Kh, n, S);
        }
        case BuiltinFunction::Arrhenius: {
            if (arguments.size() >= 2) {
                const double phi = evalArg(0);
                const double Ea = evalArg(1);
                // Energies in BNGL are expressed in dimensionless RT units
                // (RT = 1.0 by default, consistent with NetWriter); with dG=0
                // the scalar Arrhenius rate is exp(-Ea).
                if (std::isnan(phi)) return phi;
                return std::exp(-Ea);
            }
            return 0.0;
        }
        case BuiltinFunction::FunctionProduct: {
            double prod = 1.0;
            for (std::size_t i = 0; i < arguments.size(); ++i) prod *= evalArg(i);
            return prod;
        }
        case BuiltinFunction::TableFunction: {
            const double counter =
                (!arguments.empty()) ? evalArg(0) : context.time;
            if (!tableX.empty() && tableX.size() == tableY.size()) {
                if (std::isnan(counter)) return counter;
                if (tableX.size() == 1) return tableY.front();
                if (counter < tableX.front()) return tableY.front();
                if (counter >= tableX.back()) return tableY.back();
                const auto upper = std::upper_bound(tableX.begin(), tableX.end(), counter);
                if (upper == tableX.begin()) return tableY.front();
                if (upper == tableX.end()) return tableY.back();
                const std::size_t right = static_cast<std::size_t>(upper - tableX.begin());
                const std::size_t left = right - 1;
                if (tableMethod == "step" || tableX[right] == tableX[left]) return tableY[left];
                const double x0 = tableX[left];
                const double x1 = tableX[right];
                const double dx = x1 - x0;
                const double fraction = std::isfinite(dx)
                    ? ((counter - x0) / dx)
                    : ((counter * 0.5 - x0 * 0.5) / (x1 * 0.5 - x0 * 0.5));
                if (fraction <= 0.0 || tableY[left] == tableY[right]) return tableY[left];
                if (fraction >= 1.0) return tableY[right];
                return (1.0 - fraction) * tableY[left] + fraction * tableY[right];
            }
            if (!tableFile.empty()) {
                const std::string key = tableFileKey(tableFile, tableMethod);
                if (context.resolveTable) {
                    return context.resolveTable(key, counter);
                }
                if (context.resolveIdentifier) {
                    std::ostringstream val;
                    val << std::scientific << std::setprecision(17) << counter;
                    return context.resolveIdentifier(
                        "__tfun_" + key + "_AT_" + val.str() + "__");
                }
            }
            return 0.0;
        }
        case BuiltinFunction::Hybrid:
        case BuiltinFunction::DistribBernoulli:
        case BuiltinFunction::DistribBinomial:
        case BuiltinFunction::DistribCauchy:
        case BuiltinFunction::DistribChisquare:
        case BuiltinFunction::DistribExponential:
        case BuiltinFunction::DistribGamma:
        case BuiltinFunction::DistribLaplace:
        case BuiltinFunction::DistribLognormal:
        case BuiltinFunction::DistribNormal:
        case BuiltinFunction::DistribPoisson:
        case BuiltinFunction::DistribRayleigh:
        case BuiltinFunction::DistribUniform:
        case BuiltinFunction::Unknown:
        default:
            throw std::runtime_error(
                "Unsupported function '" +
                (!operation.empty() ? operation : source) + "' in expression");
        }
    }

    case ResolvedExpressionKind::FunctionRef: {
        if (context.resolveFunction) {
            std::vector<double> args;
            args.reserve(arguments.size());
            for (const auto& arg : arguments) {
                args.push_back(arg.evaluate(context));
            }
            return context.resolveFunction(operation, args);
        }
        if (arguments.empty() && context.resolveIdentifier) {
            return context.resolveIdentifier(operation);
        }
        return 0.0;
    }

    case ResolvedExpressionKind::TableFunction: {
        const double counter =
            (!arguments.empty()) ? arguments[0].evaluate(context) : context.time;
        if (!tableX.empty() && tableX.size() == tableY.size()) {
            if (std::isnan(counter)) return counter;
            if (tableX.size() == 1) return tableY.front();
            if (counter < tableX.front()) return tableY.front();
            if (counter >= tableX.back()) return tableY.back();
            const auto upper = std::upper_bound(tableX.begin(), tableX.end(), counter);
            if (upper == tableX.begin()) return tableY.front();
            if (upper == tableX.end()) return tableY.back();
            const std::size_t right = static_cast<std::size_t>(upper - tableX.begin());
            const std::size_t left = right - 1;
            if (tableMethod == "step" || tableX[right] == tableX[left]) return tableY[left];
            const double x0 = tableX[left];
            const double x1 = tableX[right];
            const double dx = x1 - x0;
            const double fraction = std::isfinite(dx)
                ? ((counter - x0) / dx)
                : ((counter * 0.5 - x0 * 0.5) / (x1 * 0.5 - x0 * 0.5));
            if (fraction <= 0.0 || tableY[left] == tableY[right]) return tableY[left];
            if (fraction >= 1.0) return tableY[right];
            return (1.0 - fraction) * tableY[left] + fraction * tableY[right];
        }
        if (!tableFile.empty()) {
            const std::string key = tableFileKey(tableFile, tableMethod);
            if (context.resolveTable) {
                return context.resolveTable(key, counter);
            }
            if (context.resolveIdentifier) {
                std::ostringstream val;
                val << std::scientific << std::setprecision(17) << counter;
                return context.resolveIdentifier(
                    "__tfun_" + key + "_AT_" + val.str() + "__");
            }
        }
        return 0.0;
    }

    case ResolvedExpressionKind::Unresolved:
        if (context.resolveIdentifier && !source.empty()) {
            return context.resolveIdentifier(source);
        }
        return 0.0;
    }
    return 0.0;
}

double CompiledRateLaw::evaluate(const RateEvaluationContext& context) const {
    return resolved_.evaluate(context);
}

double CompiledRateLaw::evaluate(
    const std::function<double(const std::string&)>& resolver,
    double time) const {
    RateEvaluationContext context;
    context.time = time;
    context.resolveIdentifier = resolver;
    return resolved_.evaluate(context);
}

bool CompiledRateLaw::dependsOnParameter(std::size_t parameterIndex) const noexcept {
    if (!dependencies_.parameter) return false;
    return std::any_of(references_.begin(), references_.end(),
                       [parameterIndex](const SymbolRef& ref) {
                           return ref.kind == SymbolKind::Parameter && ref.index == parameterIndex;
                       });
}

bool CompiledRateLaw::dependsOnParameter(const std::string& name) const noexcept {
    if (!dependencies_.parameter) return false;
    std::function<bool(const ResolvedExpression&)> checkExpr;
    checkExpr = [&](const ResolvedExpression& expr) -> bool {
        if (expr.kind == ResolvedExpressionKind::ParameterRef &&
            (expr.operation == name || expr.source == name)) {
            return true;
        }
        for (const auto& arg : expr.arguments) {
            if (checkExpr(arg)) return true;
        }
        return false;
    };
    return checkExpr(resolved_);
}

bool CompiledRateLaw::dependsOnObservable(std::size_t observableIndex) const noexcept {
    if (!dependencies_.observable) return false;
    return std::any_of(references_.begin(), references_.end(),
                       [observableIndex](const SymbolRef& ref) {
                           return ref.kind == SymbolKind::Observable && ref.index == observableIndex;
                       });
}

bool CompiledRateLaw::dependsOnObservable(const std::string& name) const noexcept {
    if (!dependencies_.observable) return false;
    std::function<bool(const ResolvedExpression&)> checkExpr;
    checkExpr = [&](const ResolvedExpression& expr) -> bool {
        if (expr.kind == ResolvedExpressionKind::ObservableRef &&
            (expr.operation == name || expr.source == name)) {
            return true;
        }
        for (const auto& arg : expr.arguments) {
            if (checkExpr(arg)) return true;
        }
        return false;
    };
    return checkExpr(resolved_);
}

bool CompiledRateLaw::isInvalidatedBy(
    bool timeChanged,
    const std::vector<std::size_t>& changedParameterIndices,
    const std::vector<std::size_t>& changedObservableIndices) const noexcept {
    if (timeChanged && dependencies_.time) return true;
    for (const auto paramIdx : changedParameterIndices) {
        if (dependsOnParameter(paramIdx)) return true;
    }
    for (const auto obsIdx : changedObservableIndices) {
        if (dependsOnObservable(obsIdx)) return true;
    }
    return false;
}

bool CompiledRateLaw::isInvalidatedBy(
    bool timeChanged,
    const std::vector<std::string>& changedParameterNames,
    const std::vector<std::string>& changedObservableNames) const noexcept {
    if (timeChanged && dependencies_.time) return true;
    for (const auto& paramName : changedParameterNames) {
        if (dependsOnParameter(paramName)) return true;
    }
    for (const auto& obsName : changedObservableNames) {
        if (dependsOnObservable(obsName)) return true;
    }
    return false;
}

double evaluateRateString(
    const std::string& rateStr,
    const std::function<double(const std::string&)>& resolver) {
    std::string s = rateStr;
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first != std::string::npos) s.erase(0, first);
    else s.clear();
    if (!s.empty()) {
        const auto last = s.find_last_not_of(" \t\r\n");
        s.erase(last + 1);
    }
    if (s.empty()) return 0.0;
    try {
        size_t idx = 0;
        double val = std::stod(s, &idx);
        if (idx == s.size()) return val;
    } catch (...) {}
    if (s.front() == '(' && s.back() == ')') {
        int depth = 0;
        bool outermost = true;
        for (size_t i = 0; i < s.size() - 1; ++i) {
            if (s[i] == '(') depth++;
            else if (s[i] == ')') depth--;
            if (depth == 0) { outermost = false; break; }
        }
        if (outermost) return evaluateRateString(s.substr(1, s.size() - 2), resolver);
    }
    const auto isScientificExponentSign = [&](size_t idx) -> bool {
        if (idx < 2 || idx + 1 >= s.size()) return false;
        if (s[idx - 1] != 'e' && s[idx - 1] != 'E') return false;
        if (!std::isdigit(static_cast<unsigned char>(s[idx + 1]))) return false;
        size_t pos = idx - 1;
        bool hasDigit = false;
        bool hasDot = false;
        while (pos > 0) {
            const char prev = s[pos - 1];
            if (std::isdigit(static_cast<unsigned char>(prev))) {
                hasDigit = true;
                --pos;
            } else if (prev == '.' && !hasDot) {
                hasDot = true;
                --pos;
            } else {
                break;
            }
        }
        if (!hasDigit) return false;
        if (pos > 0) {
            const unsigned char before = static_cast<unsigned char>(s[pos - 1]);
            if (std::isalnum(before) || before == '_') return false;
        }
        return true;
    };
    const auto prevNonSpace = [&](size_t idx) -> char {
        while (idx > 0) {
            --idx;
            if (!std::isspace(static_cast<unsigned char>(s[idx]))) return s[idx];
        }
        return '\0';
    };
    const auto isUnarySign = [&](size_t idx) -> bool {
        const char prev = prevNonSpace(idx);
        return prev == '\0' || prev == '+' || prev == '-' || prev == '*' ||
               prev == '/' || prev == '^' || prev == '(' || prev == ',';
    };
    int depth = 0;
    int lastAddSub = -1;
    int lastMulDiv = -1;
    int lastPower = -1;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == '(') depth++;
        else if (s[i] == ')') depth--;
        else if (depth == 0) {
            if (s[i] == '+' || s[i] == '-') {
                if (!isUnarySign(i) && !isScientificExponentSign(i)) {
                    lastAddSub = static_cast<int>(i);
                }
            } else if (s[i] == '*' || s[i] == '/') {
                if (i + 1 < s.size() && s[i] == '*' && s[i + 1] == '*') {
                    lastPower = static_cast<int>(i);
                    ++i;
                } else {
                    lastMulDiv = static_cast<int>(i);
                }
            } else if (s[i] == '^') {
                lastPower = static_cast<int>(i);
            }
        }
    }
    if (lastAddSub >= 0) {
        double l = evaluateRateString(s.substr(0, lastAddSub), resolver);
        double r = evaluateRateString(s.substr(lastAddSub + 1), resolver);
        return (s[lastAddSub] == '+') ? (l + r) : (l - r);
    }
    if (lastMulDiv >= 0) {
        double l = evaluateRateString(s.substr(0, lastMulDiv), resolver);
        double r = evaluateRateString(s.substr(lastMulDiv + 1), resolver);
        return (s[lastMulDiv] == '*') ? (l * r) : (l / r);
    }
    if (lastPower >= 0) {
        const size_t opLen = (s[lastPower] == '*' && lastPower + 1 < static_cast<int>(s.size()) && s[lastPower + 1] == '*') ? 2 : 1;
        double l = evaluateRateString(s.substr(0, lastPower), resolver);
        double r = evaluateRateString(s.substr(lastPower + opLen), resolver);
        return std::pow(l, r);
    }
    if (s.front() == '-') return -evaluateRateString(s.substr(1), resolver);
    if (s.front() == '+') return evaluateRateString(s.substr(1), resolver);

    const auto openParen = s.find('(');
    if (openParen != std::string::npos && s.back() == ')') {
        const std::string func = lower(s.substr(0, openParen));
        const std::string inside = s.substr(openParen + 1, s.size() - openParen - 2);
        if (func == "exp") return std::exp(evaluateRateString(inside, resolver));
        if (func == "sqrt") return std::sqrt(evaluateRateString(inside, resolver));
        if (func == "abs") return std::abs(evaluateRateString(inside, resolver));
        if (func == "ln") return std::log(evaluateRateString(inside, resolver));
        if (func == "log10") return std::log10(evaluateRateString(inside, resolver));
        if (func == "log2") return std::log2(evaluateRateString(inside, resolver));
        if (func == "sin") return std::sin(evaluateRateString(inside, resolver));
        if (func == "cos") return std::cos(evaluateRateString(inside, resolver));
        if (func == "tan") return std::tan(evaluateRateString(inside, resolver));
        if (func == "asin") return std::asin(evaluateRateString(inside, resolver));
        if (func == "acos") return std::acos(evaluateRateString(inside, resolver));
        if (func == "atan") return std::atan(evaluateRateString(inside, resolver));
        if (func == "sinh") return std::sinh(evaluateRateString(inside, resolver));
        if (func == "cosh") return std::cosh(evaluateRateString(inside, resolver));
        if (func == "tanh") return std::tanh(evaluateRateString(inside, resolver));
        if (func == "asinh") return std::asinh(evaluateRateString(inside, resolver));
        if (func == "acosh") return std::acosh(evaluateRateString(inside, resolver));
        if (func == "atanh") return std::atanh(evaluateRateString(inside, resolver));
        if (func == "floor") return std::floor(evaluateRateString(inside, resolver));
        if (func == "ceil") return std::ceil(evaluateRateString(inside, resolver));
        if (func == "rint") return ast::builtins::evaluateRintHalfUp(evaluateRateString(inside, resolver));
        if (func == "sign") {
            const double val = evaluateRateString(inside, resolver);
            if (std::isnan(val)) return val;
            return (val > 0.0) ? 1.0 : ((val < 0.0) ? -1.0 : 0.0);
        }
    }
    return resolver ? resolver(s) : 0.0;
}

double evaluateQuotient(double a, double b) {
    return ast::builtins::evaluateQuotient(a, b);
}

double evaluateRemainder(double a, double b) {
    return ast::builtins::evaluateRemainder(a, b);
}

double evaluateRintHalfUp(double x) {
    return ast::builtins::evaluateRintHalfUp(x);
}

double evaluateMratio(double a, double b, double z) {
    return ast::builtins::evaluateMratio(a, b, z);
}

double evaluateFactorial(double x) {
    if (!std::isfinite(x) || x < 0.0 || std::floor(x) != x) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (x > 170.0) {
        return std::numeric_limits<double>::infinity();
    }
    double result = 1.0;
    for (double i = 2.0; i <= x; i += 1.0) {
        result *= i;
    }
    return result;
}

const char* piecewiseUndefinedMessage() noexcept {
    return ast::builtins::kPiecewiseUndefinedMessage;
}

} // namespace bng::compile
