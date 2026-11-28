#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "ast/Expression.hpp"
#include "ast/Function.hpp"
#include "ast/Model.hpp"
#include "ast/Rxn.hpp"
#include "compile/TotalRate.hpp"
#include "engine/NetworkGenerator.hpp"
#include "parser/BNGAstVisitor.hpp"

namespace bng::io::detail {

inline std::string toLowerAscii(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return s;
}

inline ast::Expression substituteExprArgs(
    const ast::Expression& expr,
    const std::unordered_map<std::string, ast::Expression>& argMap) {
    using Kind = ast::ExpressionKind;
    switch (expr.kind()) {
    case Kind::Number:
    case Kind::TableFunction:
        return expr;
    case Kind::Identifier: {
        if (auto it = argMap.find(expr.name()); it != argMap.end()) {
            return it->second;
        }
        return expr;
    }
    case Kind::Unary:
        return ast::Expression::unary(
            expr.name(), substituteExprArgs(expr.args().front(), argMap));
    case Kind::Binary:
        return ast::Expression::binary(
            expr.name(),
            substituteExprArgs(expr.args()[0], argMap),
            substituteExprArgs(expr.args()[1], argMap));
    case Kind::Function:
    case Kind::ObservableRef: {
        if (expr.args().empty()) {
            if (auto it = argMap.find(expr.name()); it != argMap.end()) {
                return it->second;
            }
        }
        std::vector<ast::Expression> args;
        args.reserve(expr.args().size());
        for (const auto& a : expr.args()) {
            args.push_back(substituteExprArgs(a, argMap));
        }
        return expr.kind() == Kind::Function
            ? ast::Expression::function(expr.name(), std::move(args))
            : ast::Expression::observableRef(expr.name(), std::move(args));
    }
    }
    return expr;
}

inline ast::Expression inlineModelFunctions(
    const ast::Expression& expr,
    const std::vector<ast::Function>& functions,
    const std::unordered_map<std::string, std::size_t>& paramIndex,
    const std::unordered_map<std::string, std::size_t>& obsIndex,
    int depth = 0) {
    if (depth >= 32) return expr;
    auto findFn = [&](const std::string& name, std::size_t arity) -> const ast::Function* {
        for (const auto& fn : functions) {
            if (fn.getName() == name && fn.getArgs().size() == arity) {
                return &fn;
            }
        }
        return nullptr;
    };
    using Kind = ast::ExpressionKind;
    switch (expr.kind()) {
    case Kind::Number:
    case Kind::TableFunction:
        return expr;
    case Kind::Identifier: {
        if (paramIndex.find(expr.name()) == paramIndex.end() &&
            obsIndex.find(expr.name()) == obsIndex.end()) {
            if (const auto* fn = findFn(expr.name(), 0)) {
                return inlineModelFunctions(fn->getExpression(), functions, paramIndex, obsIndex, depth + 1);
            }
        }
        return expr;
    }
    case Kind::Unary:
        return ast::Expression::unary(
            expr.name(),
            inlineModelFunctions(expr.args().front(), functions, paramIndex, obsIndex, depth));
    case Kind::Binary:
        return ast::Expression::binary(
            expr.name(),
            inlineModelFunctions(expr.args()[0], functions, paramIndex, obsIndex, depth),
            inlineModelFunctions(expr.args()[1], functions, paramIndex, obsIndex, depth));
    case Kind::Function:
    case Kind::ObservableRef: {
        std::vector<ast::Expression> inlinedArgs;
        inlinedArgs.reserve(expr.args().size());
        for (const auto& a : expr.args()) {
            inlinedArgs.push_back(inlineModelFunctions(a, functions, paramIndex, obsIndex, depth));
        }
        const bool shadowedBySymbol =
            inlinedArgs.empty() &&
            (obsIndex.find(expr.name()) != obsIndex.end() ||
             paramIndex.find(expr.name()) != paramIndex.end());
        if (!shadowedBySymbol) {
            if (const auto* fn = findFn(expr.name(), inlinedArgs.size())) {
                std::unordered_map<std::string, ast::Expression> argMap;
                for (std::size_t i = 0; i < fn->getArgs().size(); ++i) {
                    argMap.emplace(fn->getArgs()[i], inlinedArgs[i]);
                }
                const auto body = substituteExprArgs(fn->getExpression(), argMap);
                return inlineModelFunctions(body, functions, paramIndex, obsIndex, depth + 1);
            }
        }
        return expr.kind() == Kind::Function
            ? ast::Expression::function(expr.name(), std::move(inlinedArgs))
            : ast::Expression::observableRef(expr.name(), std::move(inlinedArgs));
    }
    }
    return expr;
}

inline std::optional<ast::Expression> parseRateLawExpression(
    const std::string& rawRate, double& leadingFactor) {
    leadingFactor = 1.0;
    auto first = rawRate.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return std::nullopt;
    auto last = rawRate.find_last_not_of(" \t\r\n");
    std::string trimmed = rawRate.substr(first, last - first + 1);

    // Strip optional leading numeric multipliers before space-separated special
    // rate laws (e.g. "0.125*Sat k1 k2", "0.25*MM kcat Km", "0.5*Hill V Kh n").
    {
        std::string work = trimmed;
        double accum = 1.0;
        bool parsedAny = false;
        while (true) {
            char* endPtr = nullptr;
            const double val = std::strtod(work.c_str(), &endPtr);
            if (endPtr == work.c_str() || !std::isfinite(val)) break;
            const char* p = endPtr;
            while (*p == ' ' || *p == '\t') ++p;
            if (*p != '*') break;
            ++p;
            while (*p == ' ' || *p == '\t') ++p;
            accum *= val;
            parsedAny = true;
            work = std::string(p);
        }
        if (parsedAny) {
            const std::string wLower = toLowerAscii(work);
            for (const char* kw : {"sat", "mm", "hill"}) {
                const std::size_t kwLen = std::char_traits<char>::length(kw);
                if (wLower.rfind(kw, 0) == 0 && work.size() > kwLen &&
                    (std::isspace(static_cast<unsigned char>(work[kwLen])) != 0 ||
                     work[kwLen] == '(')) {
                    leadingFactor = accum;
                    trimmed = std::move(work);
                    break;
                }
            }
        }
    }

    // Support .net space-separated special rate laws: "Sat k1 k2", "MM kcat Km", "Hill Vmax Kh n"
    std::string lower = toLowerAscii(trimmed);
    for (const char* kw : {"sat", "mm", "hill"}) {
        const std::size_t kwLen = std::char_traits<char>::length(kw);
        if (lower.rfind(kw, 0) == 0 && trimmed.size() > kwLen &&
            std::isspace(static_cast<unsigned char>(trimmed[kwLen])) != 0) {
            std::istringstream iss(trimmed.substr(kwLen));
            std::string tok;
            std::vector<std::string> toks;
            while (iss >> tok) toks.push_back(tok);
            if (!toks.empty() && toks.front().front() != '(') {
                std::ostringstream norm;
                norm << trimmed.substr(0, kwLen) << "(";
                for (std::size_t i = 0; i < toks.size(); ++i) {
                    if (i > 0) norm << ", ";
                    norm << toks[i];
                }
                norm << ")";
                trimmed = norm.str();
            }
            break;
        }
    }

    try {
        return bng::parser::parseExpression(trimmed);
    } catch (...) {
        return std::nullopt;
    }
}

inline ast::Expression makeSpeciesRef(std::size_t idx) {
    return ast::Expression::identifier("__bng_sp_" + std::to_string(idx));
}

inline ast::Expression multiplyByReactants(
    ast::Expression expr, const std::vector<std::size_t>& reactants) {
    for (const auto idx : reactants) {
        expr = ast::Expression::binary("*", std::move(expr), makeSpeciesRef(idx));
    }
    return expr;
}

inline bool isImplicitSaturatingMacro(
    const ast::Expression& expr, const std::vector<std::size_t>& reactants) {
    if (expr.kind() != ast::ExpressionKind::Function || expr.args().empty()) {
        return false;
    }
    const std::string lower = toLowerAscii(expr.name());
    const std::size_t nargs = expr.args().size();
    if (lower == "sat") {
        return nargs == 1 || (!reactants.empty() && nargs >= 2 && nargs <= reactants.size() + 1);
    }
    if (lower == "mm") {
        return nargs == 2 && !reactants.empty();
    }
    if (lower == "hill") {
        return (nargs == 2 || nargs == 3) && !reactants.empty();
    }
    return false;
}

inline bool containsImplicitSaturatingMacro(
    const ast::Expression& expr, const std::vector<std::size_t>& reactants) {
    if (isImplicitSaturatingMacro(expr, reactants)) return true;
    for (const auto& child : expr.args()) {
        if (containsImplicitSaturatingMacro(child, reactants)) return true;
    }
    return false;
}

inline std::optional<ast::Expression> expandSingleSaturatingMacro(
    const ast::Expression& macroExpr,
    const std::vector<std::size_t>& reactants,
    bool allowExplicitSubstrateTopLevel,
    bool& consumedReactants) {
    if (macroExpr.kind() != ast::ExpressionKind::Function || macroExpr.args().empty()) {
        return std::nullopt;
    }
    const std::string lower = toLowerAscii(macroExpr.name());
    const auto& args = macroExpr.args();
    if (lower == "sat") {
        if (args.size() == 1) {
            consumedReactants = true;
            return args[0];
        }
        if (!reactants.empty() &&
            (allowExplicitSubstrateTopLevel || args.size() <= reactants.size() + 1)) {
            consumedReactants = true;
            const std::size_t nDenom = std::min(args.size() - 1, reactants.size());
            ast::Expression res = ast::Expression::function(
                "Sat", {args[0], args[1], makeSpeciesRef(reactants[0])});
            for (std::size_t ri = 1; ri < nDenom; ++ri) {
                auto denom = ast::Expression::binary("+", args[ri + 1], makeSpeciesRef(reactants[ri]));
                res = ast::Expression::binary(
                    "*", std::move(res),
                    ast::Expression::binary("/", makeSpeciesRef(reactants[ri]), std::move(denom)));
            }
            for (std::size_t ri = nDenom; ri < reactants.size(); ++ri) {
                res = ast::Expression::binary("*", std::move(res), makeSpeciesRef(reactants[ri]));
            }
            return res;
        }
        return std::nullopt;
    }
    if (lower == "mm" && args.size() >= 2 &&
        (!reactants.empty() || (allowExplicitSubstrateTopLevel && args.size() >= 3))) {
        if (!allowExplicitSubstrateTopLevel && args.size() >= 3) {
            return std::nullopt;
        }
        consumedReactants = true;
        if (args.size() >= 3) {
            ast::Expression res = ast::Expression::function("Sat", {args[0], args[1], args[2]});
            for (std::size_t ri = 1; ri < reactants.size(); ++ri) {
                res = ast::Expression::binary("*", std::move(res), makeSpeciesRef(reactants[ri]));
            }
            return res;
        }
        if (reactants.size() >= 2) {
            ast::Expression etExpr = makeSpeciesRef(reactants[1]);
            for (std::size_t ri = 2; ri < reactants.size(); ++ri) {
                etExpr = ast::Expression::binary("+", std::move(etExpr), makeSpeciesRef(reactants[ri]));
            }
            return ast::Expression::function(
                "MM", {args[0], args[1], makeSpeciesRef(reactants[0]), std::move(etExpr)});
        }
        return ast::Expression::function("Sat", {args[0], args[1], makeSpeciesRef(reactants[0])});
    }
    if (lower == "hill" && args.size() >= 2 &&
        (!reactants.empty() || (allowExplicitSubstrateTopLevel && args.size() >= 4))) {
        if (!allowExplicitSubstrateTopLevel && args.size() >= 4) {
            return std::nullopt;
        }
        consumedReactants = true;
        const auto nExpr = (args.size() >= 3) ? args[2] : ast::Expression::number(1.0);
        const auto sExpr = (args.size() >= 4) ? args[3] : makeSpeciesRef(reactants[0]);
        ast::Expression res = ast::Expression::function(
            "Hill", {args[0], args[1], nExpr, sExpr});
        for (std::size_t ri = 1; ri < reactants.size(); ++ri) {
            res = ast::Expression::binary("*", std::move(res), makeSpeciesRef(reactants[ri]));
        }
        return res;
    }
    return std::nullopt;
}

inline ast::Expression lowerCompoundSaturatingMacros(
    const ast::Expression& expr,
    const std::vector<std::size_t>& reactants,
    bool& consumedReactants) {
    using Kind = ast::ExpressionKind;
    if (!containsImplicitSaturatingMacro(expr, reactants)) {
        consumedReactants = false;
        return expr;
    }
    if (isImplicitSaturatingMacro(expr, reactants)) {
        auto expanded = expandSingleSaturatingMacro(expr, reactants, false, consumedReactants);
        if (expanded.has_value()) return *expanded;
    }
    if (expr.kind() == Kind::Unary && (expr.name() == "-" || expr.name() == "+")) {
        return ast::Expression::unary(
            expr.name(),
            lowerCompoundSaturatingMacros(expr.args().front(), reactants, consumedReactants));
    }
    if (expr.kind() == Kind::Binary && expr.args().size() == 2) {
        const auto& op = expr.name();
        const auto& lhs = expr.args()[0];
        const auto& rhs = expr.args()[1];
        const bool lhsMacro = containsImplicitSaturatingMacro(lhs, reactants);
        const bool rhsMacro = containsImplicitSaturatingMacro(rhs, reactants);
        if (op == "*") {
            if (lhsMacro && !rhsMacro) {
                return ast::Expression::binary(
                    "*", lowerCompoundSaturatingMacros(lhs, reactants, consumedReactants), rhs);
            }
            if (rhsMacro && !lhsMacro) {
                return ast::Expression::binary(
                    "*", lhs, lowerCompoundSaturatingMacros(rhs, reactants, consumedReactants));
            }
            throw std::runtime_error(
                "Unsupported product of multiple implicit-reactant Sat/MM/Hill expressions");
        }
        if (op == "/") {
            if (lhsMacro && !rhsMacro) {
                return ast::Expression::binary(
                    "/", lowerCompoundSaturatingMacros(lhs, reactants, consumedReactants), rhs);
            }
            throw std::runtime_error(
                "Unsupported implicit-reactant Sat/MM/Hill expression in divisor");
        }
        if (op == "+" || op == "-") {
            bool lhsConsumed = false;
            bool rhsConsumed = false;
            ast::Expression loweredLhs = lhsMacro
                ? lowerCompoundSaturatingMacros(lhs, reactants, lhsConsumed)
                : lhs;
            ast::Expression loweredRhs = rhsMacro
                ? lowerCompoundSaturatingMacros(rhs, reactants, rhsConsumed)
                : rhs;
            if (!lhsConsumed) loweredLhs = multiplyByReactants(std::move(loweredLhs), reactants);
            if (!rhsConsumed) loweredRhs = multiplyByReactants(std::move(loweredRhs), reactants);
            consumedReactants = true;
            return ast::Expression::binary(op, std::move(loweredLhs), std::move(loweredRhs));
        }
    }
    if (expr.kind() == Kind::Function && expr.name() == "if" && expr.args().size() == 3) {
        if (!containsImplicitSaturatingMacro(expr.args()[0], reactants)) {
            bool tConsumed = false;
            bool fConsumed = false;
            ast::Expression tBranch = lowerCompoundSaturatingMacros(
                expr.args()[1], reactants, tConsumed);
            ast::Expression fBranch = lowerCompoundSaturatingMacros(
                expr.args()[2], reactants, fConsumed);
            if (!tConsumed) tBranch = multiplyByReactants(std::move(tBranch), reactants);
            if (!fConsumed) fBranch = multiplyByReactants(std::move(fBranch), reactants);
            consumedReactants = true;
            return ast::Expression::function(
                "if", {expr.args()[0], std::move(tBranch), std::move(fBranch)});
        }
    }
    throw std::runtime_error(
        "Unsupported compound rate expression containing implicit-reactant Sat/MM/Hill");
}

inline ast::Expression expandTopLevelRateExpression(
    const ast::Expression& rawExpr,
    const ast::Rxn& rxn,
    const std::vector<ast::Function>& functions,
    const std::unordered_map<std::string, std::size_t>& paramIndex,
    const std::unordered_map<std::string, std::size_t>& obsIndex,
    bool& consumedReactants) {
    consumedReactants = false;
    const ast::Expression inlined = inlineModelFunctions(
        rawExpr, functions, paramIndex, obsIndex);
    if (auto topExpanded = expandSingleSaturatingMacro(
            inlined, rxn.getReactants(), true, consumedReactants);
        topExpanded.has_value()) {
        return *topExpanded;
    }
    return lowerCompoundSaturatingMacros(inlined, rxn.getReactants(), consumedReactants);
}

struct ParticleReactionSpec {
    bool skip = false;
    std::vector<std::size_t> reactants;
    std::vector<std::size_t> products;
    std::string rateText;
};

inline bool expressionUsesUnsupportedParticleRateFeature(
    const ast::Expression& expr, const ast::Model& model) {
    using Kind = ast::ExpressionKind;
    if (expr.kind() == Kind::TableFunction) return true;
    if (expr.kind() == Kind::Identifier || expr.kind() == Kind::Function ||
        expr.kind() == Kind::ObservableRef) {
        const auto& name = expr.name();
        const std::string lower = toLowerAscii(name);
        if (expr.kind() == Kind::Function &&
            (lower == "sat" || lower == "mm" || lower == "hill" ||
             lower == "arrhenius" || lower == "delay" || lower == "mratio")) {
            return true;
        }
        if ((name == "time" || (name == "t" && !model.getParameters().contains("t"))) &&
            expr.args().empty()) {
            return true;
        }
        if (!model.getParameters().contains(name)) {
            for (const auto& obs : model.getObservables()) {
                if (obs.getName() == name) return true;
            }
        }
    }
    for (const auto& child : expr.args()) {
        if (expressionUsesUnsupportedParticleRateFeature(child, model)) return true;
    }
    return false;
}

inline ParticleReactionSpec lowerParticleReaction(
    const ast::Rxn& rxn,
    const ast::Model& model,
    const engine::GeneratedNetwork& network,
    std::optional<double> unitFactor,
    const std::string& formatName) {
    const bool absoluteFlux = compile::isAbsoluteFluxReaction(model, rxn);
    const bool totalRate =
        compile::isTotalRateReaction(model, rxn.getOriginRuleName()) ||
        absoluteFlux;
    if (totalRate) {
        throw std::runtime_error(
            formatName + " export does not support TotalRate or absolute-flux reactions");
    }

    const std::string& rateLaw = rxn.getRateLaw();
    if (rateLaw.find("|local:") != std::string::npos) {
        throw std::runtime_error(
            formatName + " export does not support local functional rate laws");
    }

    double statFactor = rxn.getFactor();
    if (unitFactor.has_value()) {
        statFactor *= *unitFactor;
    }

    ParticleReactionSpec spec;
    for (const auto idx : rxn.getReactants()) {
        const auto& sp = network.species.get(idx);
        if (sp.isConstant()) {
            statFactor *= sp.getAmount();
        } else {
            spec.reactants.push_back(idx);
        }
    }
    for (const auto idx : rxn.getProducts()) {
        if (!network.species.get(idx).isConstant()) {
            spec.products.push_back(idx);
        }
    }
    if (spec.reactants.empty() && spec.products.empty()) {
        spec.skip = true;
        return spec;
    }

    std::optional<ast::Expression> rateExpr = rxn.getRateExpression();
    if (!rateExpr.has_value()) {
        try {
            rateExpr = bng::parser::parseExpression(rateLaw);
        } catch (...) {
            throw std::runtime_error(
                formatName + " export could not parse reaction rate expression '" + rateLaw + "'");
        }
    }
    if (expressionUsesUnsupportedParticleRateFeature(*rateExpr, model)) {
        throw std::runtime_error(
            formatName + " export does not support non-constant, observable-dependent, "
            "or special functional rate law '" + rateLaw + "'");
    }

    const ast::Expression expanded = ast::partialEvaluate(*rateExpr, model.getFunctions());
    if (expressionUsesUnsupportedParticleRateFeature(expanded, model)) {
        throw std::runtime_error(
            formatName + " export does not support non-constant or observable-dependent rate law '" +
            rateLaw + "'");
    }
    double rateVal = 0.0;
    try {
        rateVal = expanded.evaluate([&](const std::string& name) {
            return model.getParameters().evaluate(name);
        }, 0.0);
    } catch (const std::exception& err) {
        throw std::runtime_error(
            formatName + " export cannot statically evaluate rate law '" + rateLaw +
            "': " + err.what());
    }
    if (!std::isfinite(rateVal)) {
        throw std::runtime_error(
            formatName + " export encountered non-finite rate law '" + rateLaw + "'");
    }

    // Preserve bare parameter identifier when unscaled (e.g. "k_tr")
    const bool isBareParam =
        rateExpr->kind() == ast::ExpressionKind::Identifier &&
        model.getParameters().contains(rateExpr->name());
    if (isBareParam && std::abs(statFactor - 1.0) <= 1e-12) {
        spec.rateText = rateExpr->name();
    } else {
        std::ostringstream oss;
        oss << std::setprecision(15) << (statFactor * rateVal);
        spec.rateText = oss.str();
    }
    return spec;
}

} // namespace bng::io::detail
