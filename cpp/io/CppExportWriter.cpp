#include "CppExportWriter.hpp"

#include "EnergyExportGuard.hpp"
#include "NetWriter.hpp"
#include "TfunReader.hpp"
#include "engine/DelayedSemanticsGuard.hpp"

#include <sstream>
#include <iomanip>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <unordered_map>

#include "ast/Model.hpp"
#include "compile/CompiledModel.hpp"
#include "compile/TotalRate.hpp"
#include "engine/ObservableProjection.hpp"
#include "parser/BNGAstVisitor.hpp"

namespace bng::io {

namespace {

std::string toLowerAscii(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return s;
}

std::string sanitizeCBlockComment(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (char c : text) {
        if (c == '\r' || c == '\n') out += ' ';
        else out += c;
    }
    std::size_t pos = 0;
    while ((pos = out.find("*/", pos)) != std::string::npos) {
        out.replace(pos, 2, "* /");
        pos += 3;
    }
    return out;
}

bool isBalancedOuterParen(const std::string& s) {
    if (s.size() < 2 || s.front() != '(' || s.back() != ')') return false;
    int depth = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (s[i] == '(') ++depth;
        else if (s[i] == ')') --depth;
        if (depth == 0 && i + 1 < s.size()) return false;
    }
    return depth == 0;
}

bool needsOuterParens(const std::string& s) {
    if (s.empty() || isBalancedOuterParen(s)) return false;
    int parenDepth = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
        const char c = s[i];
        if (c == '(') { ++parenDepth; continue; }
        if (c == ')') { --parenDepth; continue; }
        if (parenDepth == 0) {
            if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '.')) {
                return true;
            }
        }
    }
    return false;
}

std::string wrapIfNeeded(const std::string& s) {
    return needsOuterParens(s) ? ("(" + s + ")") : s;
}

ast::Expression substituteExprArgs(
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

ast::Expression inlineModelFunctions(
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

std::optional<ast::Expression> parseRateLawExpression(const std::string& rawRate,
                                                      double& leadingFactor) {
    leadingFactor = 1.0;
    auto first = rawRate.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return std::nullopt;
    auto last = rawRate.find_last_not_of(" \t\r\n");
    std::string trimmed = rawRate.substr(first, last - first + 1);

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

ast::Expression expandTopLevelRateExpression(
    const ast::Expression& rawExpr,
    const ast::Rxn& rxn,
    const std::vector<ast::Function>& functions,
    const std::unordered_map<std::string, std::size_t>& paramIndex,
    const std::unordered_map<std::string, std::size_t>& obsIndex,
    bool& consumedReactants) {
    consumedReactants = false;
    if (rawExpr.kind() == ast::ExpressionKind::Function) {
        const std::string lower = toLowerAscii(rawExpr.name());
        const auto& reactants = rxn.getReactants();
        auto spRef = [](std::size_t idx) {
            return ast::Expression::identifier("__bng_sp_" + std::to_string(idx));
        };
        if ((lower == "sat" || lower == "mm" || lower == "hill") && !rawExpr.args().empty()) {
            std::vector<ast::Expression> args;
            args.reserve(rawExpr.args().size());
            for (const auto& a : rawExpr.args()) {
                args.push_back(inlineModelFunctions(a, functions, paramIndex, obsIndex));
            }
            if (lower == "sat") {
                if (args.size() == 1) {
                    consumedReactants = true;
                    return args[0];
                }
                if (!reactants.empty()) {
                    consumedReactants = true;
                    const std::size_t nDenom = std::min(args.size() - 1, reactants.size());
                    ast::Expression res = ast::Expression::function("Sat", {args[0], args[1], spRef(reactants[0])});
                    for (std::size_t ri = 1; ri < nDenom; ++ri) {
                        auto denom = ast::Expression::binary("+", args[ri + 1], spRef(reactants[ri]));
                        res = ast::Expression::binary(
                            "*", std::move(res),
                            ast::Expression::binary("/", spRef(reactants[ri]), std::move(denom)));
                    }
                    for (std::size_t ri = nDenom; ri < reactants.size(); ++ri) {
                        res = ast::Expression::binary("*", std::move(res), spRef(reactants[ri]));
                    }
                    return res;
                }
            } else if (lower == "mm" && args.size() >= 2 && (!reactants.empty() || args.size() >= 3)) {
                consumedReactants = true;
                if (args.size() >= 3) {
                    ast::Expression res = ast::Expression::function("Sat", {args[0], args[1], args[2]});
                    for (std::size_t ri = 1; ri < reactants.size(); ++ri) {
                        res = ast::Expression::binary("*", std::move(res), spRef(reactants[ri]));
                    }
                    return res;
                }
                if (reactants.size() >= 2) {
                    ast::Expression etExpr = spRef(reactants[1]);
                    for (std::size_t ri = 2; ri < reactants.size(); ++ri) {
                        etExpr = ast::Expression::binary("+", std::move(etExpr), spRef(reactants[ri]));
                    }
                    return ast::Expression::function(
                        "MM", {args[0], args[1], spRef(reactants[0]), std::move(etExpr)});
                }
                return ast::Expression::function("Sat", {args[0], args[1], spRef(reactants[0])});
            } else if (lower == "hill" && args.size() >= 2 && (!reactants.empty() || args.size() >= 4)) {
                consumedReactants = true;
                const auto nExpr = (args.size() >= 3) ? args[2] : ast::Expression::number(1.0);
                const auto sExpr = (args.size() >= 4) ? args[3] : spRef(reactants[0]);
                ast::Expression res = ast::Expression::function(
                    "Hill", {args[0], args[1], nExpr, sExpr});
                for (std::size_t ri = 1; ri < reactants.size(); ++ri) {
                    res = ast::Expression::binary("*", std::move(res), spRef(reactants[ri]));
                }
                return res;
            }
        }
    }
    return inlineModelFunctions(rawExpr, functions, paramIndex, obsIndex);
}

struct CppExportHelpers {
    bool needMratio = false;
    std::vector<std::pair<std::vector<double>, std::vector<double>>> tfunTables;
};

std::string renderExprToCVode(
    const ast::Expression& expr,
    const std::unordered_map<std::string, std::size_t>& paramIndex,
    const std::unordered_map<std::string, std::size_t>& obsIndex,
    CppExportHelpers& helpers) {
    using Kind = ast::ExpressionKind;
    switch (expr.kind()) {
    case Kind::Number: {
        std::ostringstream out;
        out << std::setprecision(17) << expr.numberValue();
        return out.str();
    }
    case Kind::Identifier: {
        const auto& name = expr.name();
        if (name.rfind("__bng_sp_", 0) == 0) {
            return "NV_Ith_S(species," + name.substr(9) + ")";
        }
        if (auto it = paramIndex.find(name); it != paramIndex.end()) {
            return "NV_Ith_S(expressions," + std::to_string(it->second) + ")";
        }
        if (auto it = obsIndex.find(name); it != obsIndex.end()) {
            return "NV_Ith_S(observables," + std::to_string(it->second) + ")";
        }
        if (name == "time") return "t";
        if (name == "_pi" || name == "pi" || name == "_PI") return "M_PI";
        if (name == "_e" || name == "e") return "M_E";
        return name;
    }
    case Kind::Unary: {
        const auto arg = renderExprToCVode(expr.args().front(), paramIndex, obsIndex, helpers);
        if (expr.name() == "-" || expr.name() == "+") {
            return "(" + expr.name() + "(" + arg + "))";
        }
        if (expr.name() == "!" || expr.name() == "~") {
            return "((" + arg + ") == 0.0 ? 1.0 : 0.0)";
        }
        return arg;
    }
    case Kind::Binary: {
        const auto lhs = renderExprToCVode(expr.args()[0], paramIndex, obsIndex, helpers);
        const auto rhs = renderExprToCVode(expr.args()[1], paramIndex, obsIndex, helpers);
        const auto& op = expr.name();
        if (op == "^" || op == "**") {
            return "pow(" + lhs + ", " + rhs + ")";
        }
        if (op == "%") {
            return "fmod(" + lhs + ", " + rhs + ")";
        }
        if (op == "~=") {
            return "(" + lhs + " != " + rhs + ")";
        }
        if (op == "^^") {
            return "(((" + lhs + ") != 0.0) != ((" + rhs + ") != 0.0) ? 1.0 : 0.0)";
        }
        return "(" + lhs + " " + op + " " + rhs + ")";
    }
    case Kind::Function:
    case Kind::ObservableRef: {
        const auto& name = expr.name();
        if (expr.args().empty()) {
            if (auto it = obsIndex.find(name); it != obsIndex.end()) {
                return "NV_Ith_S(observables," + std::to_string(it->second) + ")";
            }
            if (auto it = paramIndex.find(name); it != paramIndex.end()) {
                return "NV_Ith_S(expressions," + std::to_string(it->second) + ")";
            }
            if (name == "time") return "t";
        }
        std::vector<std::string> rendered;
        rendered.reserve(expr.args().size());
        for (const auto& a : expr.args()) {
            rendered.push_back(renderExprToCVode(a, paramIndex, obsIndex, helpers));
        }
        const std::string lowerName = toLowerAscii(name);
        if ((lowerName == "sat" || lowerName == "mm") && rendered.size() == 3) {
            return "((" + rendered[0] + ") * (" + rendered[2] + ") / ((" + rendered[1] + ") + (" + rendered[2] + ")))";
        }
        if (lowerName == "mm" && rendered.size() == 4) {
            const auto& kcat = rendered[0];
            const auto& km = rendered[1];
            const auto& st = rendered[2];
            const auto& et = rendered[3];
            return "(2.0 * (" + kcat + ") * (" + st + ") * (" + et + ") / (((" + st + ") + (" + km + ") + (" + et +
                   ")) + sqrt(pow((" + st + ") - (" + km + ") - (" + et + "), 2.0) + 4.0 * (" + st + ") * (" + km + "))))";
        }
        if (lowerName == "hill" && rendered.size() == 4) {
            const auto& vmax = rendered[0];
            const auto& kh = rendered[1];
            const auto& n = rendered[2];
            const auto& s = rendered[3];
            return "((" + vmax + ") * pow(" + s + ", " + n + ") / (pow(" + kh + ", " + n + ") + pow(" + s + ", " + n + ")))";
        }
        if (lowerName == "mratio" && rendered.size() == 3) {
            helpers.needMratio = true;
            return "bng_mratio(" + rendered[0] + ", " + rendered[1] + ", " + rendered[2] + ")";
        }
        if (name == "if" && rendered.size() == 3) {
            return "((" + rendered[0] + ") != 0.0 ? (" + rendered[1] + ") : (" + rendered[2] + "))";
        }
        if (name == "ln" && rendered.size() == 1) return "log(" + rendered[0] + ")";
        if (name == "abs" && rendered.size() == 1) return "fabs(" + rendered[0] + ")";
        if (name == "rint" && rendered.size() == 1) return "floor((" + rendered[0] + ") + 0.5)";
        if (name == "sign" && rendered.size() == 1) {
            return "((" + rendered[0] + ") > 0.0 ? 1.0 : ((" + rendered[0] + ") < 0.0 ? -1.0 : 0.0))";
        }
        if ((name == "min" || name == "max") && !rendered.empty()) {
            const std::string fn = (name == "min") ? "fmin" : "fmax";
            std::string acc = rendered[0];
            for (std::size_t i = 1; i < rendered.size(); ++i) {
                acc = fn + "(" + acc + ", " + rendered[i] + ")";
            }
            return acc;
        }
        if (name == "sum") {
            if (rendered.empty()) return "0.0";
            std::string acc = "(" + rendered[0];
            for (std::size_t i = 1; i < rendered.size(); ++i) acc += " + " + rendered[i];
            return acc + ")";
        }
        if (name == "avg" && !rendered.empty()) {
            std::string acc = "((" + rendered[0];
            for (std::size_t i = 1; i < rendered.size(); ++i) acc += " + " + rendered[i];
            return acc + ") / " + std::to_string(rendered.size()) + ".0)";
        }
        std::string cName = name;
        if (name == "ceiling") cName = "ceil";
        std::ostringstream call;
        call << cName << "(";
        for (std::size_t i = 0; i < rendered.size(); ++i) {
            if (i > 0) call << ", ";
            call << rendered[i];
        }
        call << ")";
        return call.str();
    }
    case Kind::TableFunction: {
        std::vector<double> xs = expr.tableXValues();
        std::vector<double> ys = expr.tableYValues();
        if (xs.empty() && !expr.tableFilePath().empty()) {
            const auto table = TfunReader::read(expr.tableFilePath());
            xs = table.times;
            ys = table.values;
        }
        if (xs.empty() || xs.size() != ys.size() || expr.args().size() != 1) {
            throw std::invalid_argument("C++ export cannot lower malformed table function");
        }
        const std::size_t tableId = helpers.tfunTables.size();
        const std::size_t tableSize = xs.size();
        helpers.tfunTables.emplace_back(std::move(xs), std::move(ys));
        const std::string counter = renderExprToCVode(expr.args().front(), paramIndex, obsIndex, helpers);
        return "bng_tfun(bng_tfun_x_" + std::to_string(tableId) + ", bng_tfun_y_" +
               std::to_string(tableId) + ", " + std::to_string(tableSize) + ", " +
               counter + ", " + (expr.tableMethod() == "step" ? "1" : "0") + ")";
    }
    }
    return expr.toString();
}

std::string rewritePowOperatorToCVode(std::string text) {
    while (true) {
        std::size_t opPos = std::string::npos;
        std::size_t opLen = 0;
        for (std::size_t i = 0; i < text.size(); ++i) {
            if (text[i] == '^') {
                opPos = i;
                opLen = 1;
                break;
            }
            if (i + 1 < text.size() && text[i] == '*' && text[i + 1] == '*') {
                opPos = i;
                opLen = 2;
                break;
            }
        }
        if (opPos == std::string::npos) break;

        std::size_t lhsEnd = opPos;
        while (lhsEnd > 0 && std::isspace(static_cast<unsigned char>(text[lhsEnd - 1])) != 0) {
            --lhsEnd;
        }
        std::size_t lhsStart = lhsEnd;
        if (lhsStart > 0 && text[lhsStart - 1] == ')') {
            int depth = 0;
            do {
                --lhsStart;
                if (text[lhsStart] == ')') ++depth;
                else if (text[lhsStart] == '(') --depth;
            } while (lhsStart > 0 && depth > 0);
            while (lhsStart > 0 &&
                   (std::isalnum(static_cast<unsigned char>(text[lhsStart - 1])) != 0 ||
                    text[lhsStart - 1] == '_')) {
                --lhsStart;
            }
        } else {
            while (lhsStart > 0 &&
                   (std::isalnum(static_cast<unsigned char>(text[lhsStart - 1])) != 0 ||
                    text[lhsStart - 1] == '_' || text[lhsStart - 1] == '.')) {
                --lhsStart;
            }
        }

        std::size_t rhsStart = opPos + opLen;
        while (rhsStart < text.size() && std::isspace(static_cast<unsigned char>(text[rhsStart])) != 0) {
            ++rhsStart;
        }
        std::size_t rhsEnd = rhsStart;
        if (rhsEnd < text.size() && (text[rhsEnd] == '-' || text[rhsEnd] == '+')) {
            ++rhsEnd;
        }
        if (rhsEnd < text.size() && text[rhsEnd] == '(') {
            int depth = 0;
            do {
                if (text[rhsEnd] == '(') ++depth;
                else if (text[rhsEnd] == ')') --depth;
                ++rhsEnd;
            } while (rhsEnd < text.size() && depth > 0);
        } else {
            while (rhsEnd < text.size()) {
                const char c = text[rhsEnd];
                if (c == '(') {
                    int depth = 0;
                    do {
                        if (text[rhsEnd] == '(') ++depth;
                        else if (text[rhsEnd] == ')') --depth;
                        ++rhsEnd;
                    } while (rhsEnd < text.size() && depth > 0);
                    break;
                }
                if (std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_' || c == '.') {
                    ++rhsEnd;
                } else {
                    break;
                }
            }
        }

        if (lhsStart >= lhsEnd || rhsStart >= rhsEnd) break;
        const std::string lhs = text.substr(lhsStart, lhsEnd - lhsStart);
        const std::string rhs = text.substr(rhsStart, rhsEnd - rhsStart);
        text.replace(lhsStart, rhsEnd - lhsStart, "pow(" + lhs + ", " + rhs + ")");
    }
    return text;
}

} // namespace

std::string CppExportWriter::write(const ast::Model& model, const engine::GeneratedNetwork& network) {
    Options opts;
    return write(model, network, opts);
}

std::string CppExportWriter::write(const ast::Model& model, const engine::GeneratedNetwork& network, const Options& opts) {
    engine::requireNoDelayedSemantics(model, network, "C++ export");
    requireNoEnergySemantics(model, "C++ export");
    compile::requireNoNativeEvents(model, "C++ export");
    std::ostringstream out;

    const std::string modelName = model.getModelName();
    const std::size_t nSpecies = network.species.size();
    const std::size_t nRxns = network.reactions.size();

    // Compute observable groups and stoichiometry
    auto groups = computeObservableGroups(model, network);
    auto stoich = computeStoichiometry(network, nSpecies);

    // Collect parameter info
    std::vector<std::string> paramNames;
    std::vector<double> paramValues;
    for (const auto& param : model.getParameters().all()) {
        paramNames.push_back(param.getName());
        paramValues.push_back(param.getValue());
    }
    const std::size_t nParams = paramNames.size();

    // Detect fixed species
    std::vector<bool> fixedSpecies(nSpecies, false);
    for (std::size_t i = 0; i < nSpecies; ++i) {
        fixedSpecies[i] = network.species.get(i).isConstant();
    }

    // CVODE solver settings
    std::string linearMultistep = opts.stiff ? "CV_BDF" : "CV_ADAMS";
    std::string solverSetup;
    if (!opts.stiff) {
        solverSetup =
            "    resources.nonlinear = SUNNonlinSol_FixedPoint(species, 0, resources.context);\n"
            "    if (!resources.nonlinear) return failure();\n"
            "    flag = CVodeSetNonlinearSolver(cvode_mem, resources.nonlinear);\n";
    } else if (opts.sparse) {
        solverSetup =
            "    resources.linear = SUNLinSol_SPGMR(species, SUN_PREC_NONE, 0, resources.context);\n"
            "    if (!resources.linear) return failure();\n"
            "    flag = CVodeSetLinearSolver(cvode_mem, resources.linear, nullptr);\n";
    } else {
        solverSetup =
            "    resources.matrix = SUNDenseMatrix(__N_SPECIES__, __N_SPECIES__, resources.context);\n"
            "    if (!resources.matrix) return failure();\n"
            "    resources.linear = SUNLinSol_Dense(species, resources.matrix, resources.context);\n"
            "    if (!resources.linear) return failure();\n"
            "    flag = CVodeSetLinearSolver(cvode_mem, resources.linear, resources.matrix);\n";
    }

    // ===== Header comment =====
    const std::string safeModelName = sanitizeCBlockComment(modelName);
    out << "/*\n";
    out << "**   " << safeModelName << "_cvode.h\n";
    out << "**\n";
    out << "**   Cvode-C++ implementation of BioNetGen model '" << safeModelName << "'.\n";
    out << "**\n";
    out << "**   Code Adapted from templates provided by Mathworks and Sundials.\n";
    out << "**\n";
    out << "**   Requires the CVODE libraries:  sundials_cvode and sundials_nvecserial.\n";
    out << "**   https://computation.llnl.gov/casc/sundials/main.html\n";
    out << "**\n";
    out << "**-----------------------------------------------------------------------------\n";
    out << "**\n";
    out << "**   Compilation notes:\n";
    out << "**\n";
    out << "**   include the model in your C++ file with\n";
    out << "**\n";
    out << "**   #include <" << safeModelName << ".h>\n";
    out << "**\n";
    out << "**   and compile with\n";
    out << "**\n";
    out << "**   g++ -I/path/to/" << safeModelName << ".h -c your_script.cpp\n";
    out << "**   g++  your_script.o -L/path/to/sundials/lib -lsundials_cvode -lsundials_nvecserial -o run_model\n";
    out << "**   ./run_model\n";
    out << "**\n";
    out << "**   note1: if cvode is in your library path, you can omit path specifications.\n";
    out << "**\n";
    out << "**-----------------------------------------------------------------------------\n";
    out << "**\n";
    out << "**   Usage in C++ :\n";
    out << "**\n";
    out << "**   Result result;\n";
    out << "**   vector<double> time_points;\n";
    out << "**   vector<double> species_initial_values;\n";
    out << "**   vector<double> parameters;\n";
    out << "**   result = simulate(timepoints, species_initial_values, parameters);\n";
    out << "**\n";
    out << "**   result.status: is the simulation status\n";
    out << "**   result.species: is the time series for each species, result.species[N][t]\n";
    out << "**      is the value of species N at time t\n";
    out << "**   result.observables: is the time series for each observable, result.observables[N][t]\n";
    out << "**      is the value of observable N at time t\n";
    out << "*/\n\n";

    // ===== Library headers =====
    out << "/* Library headers */\n";
    out << "#include <stdlib.h>\n";
    out << "#include <math.h>\n";
    out << "#include <iostream>\n";
    out << "#include <vector>\n\n";
    out << R"(#include <cvode/cvode.h>             /* prototypes for CVODE  */
#include <nvector/nvector_serial.h>  /* serial N_Vector       */
#include <sundials/sundials_iterative.h>
#include <sundials/sundials_linearsolver.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunlinsol/sunlinsol_spgmr.h>

#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>

using namespace std;

)";

    // ===== Problem dimensions =====
    out << "/* Problem Dimensions */\n";
    out << "#define __N_PARAMETERS__   " << nParams << "\n";
    out << "#define __N_EXPRESSIONS__  " << nParams << "\n";
    out << "#define __N_OBSERVABLES__  " << groups.size() << "\n";
    out << "#define __N_RATELAWS__     " << nRxns << "\n";
    out << "#define __N_SPECIES__      " << nSpecies << "\n\n";

    std::unordered_map<std::string, std::size_t> paramIndex;
    for (std::size_t i = 0; i < nParams; ++i) {
        paramIndex[paramNames[i]] = i;
    }
    std::unordered_map<std::string, std::size_t> obsIndex;
    for (std::size_t g = 0; g < groups.size(); ++g) {
        obsIndex[groups[g].name] = g;
    }

    // ===== calc_expressions, calc_observables, calc_ratelaws =====
    const auto derivedRateParams = NetWriter::buildDerivedRateParams(model, network);
    CppExportHelpers helpers;
    std::ostringstream funcsOut;

    funcsOut << "/* Calculate expressions */\n";
    funcsOut << "void\n";
    funcsOut << "calc_expressions ( N_Vector expressions, double * parameters )\n";
    funcsOut << "{\n";
    {
        const auto& allParams = model.getParameters().all();
        std::vector<int> state(nParams, 0);
        std::vector<std::size_t> order;
        std::function<void(std::size_t)> visit = [&](std::size_t idx) {
            if (state[idx] != 0) return;
            state[idx] = 1;
            for (const auto& dep : allParams[idx].getExpression().getDependencies()) {
                auto it = paramIndex.find(dep);
                if (it != paramIndex.end()) visit(it->second);
            }
            state[idx] = 2;
            order.push_back(idx);
        };
        for (std::size_t i = 0; i < nParams; ++i) visit(i);
        for (const std::size_t i : order) {
            const auto& expr = allParams[i].getExpression();
            const auto deps = expr.getDependencies();
            bool allKnown = !deps.empty();
            for (const auto& dep : deps) {
                if (paramIndex.find(dep) == paramIndex.end()) {
                    allKnown = false;
                    break;
                }
            }
            if (allKnown) {
                const auto expandedParam = inlineModelFunctions(
                    expr, model.getFunctions(), paramIndex, obsIndex);
                funcsOut << "    NV_Ith_S(expressions," << i << ") = "
                         << renderExprToCVode(expandedParam, paramIndex, obsIndex, helpers) << ";";
            } else {
                funcsOut << "    NV_Ith_S(expressions," << i << ") = parameters[" << i << "];";
            }
            funcsOut << "   /* " << sanitizeCBlockComment(paramNames[i]) << " */\n";
        }
    }
    funcsOut << "}\n\n";

    // ===== calc_observables =====
    funcsOut << "/* Calculate observables */\n";
    funcsOut << "void\n";
    funcsOut << "calc_observables ( N_Vector observables, N_Vector species, N_Vector expressions )\n";
    funcsOut << "{\n";
    for (std::size_t g = 0; g < groups.size(); ++g) {
        if (groups[g].entries.empty()) {
            funcsOut << "    NV_Ith_S(observables," << g << ") = 0;";
        } else {
            funcsOut << "    NV_Ith_S(observables," << g << ") = ";
            bool first = true;
            for (const auto& [specIdx, weight] : groups[g].entries) {
                if (!first) funcsOut << " + ";
                if (weight > 1) {
                    funcsOut << weight << "*";
                }
                funcsOut << "NV_Ith_S(species," << specIdx << ")";
                first = false;
            }
            funcsOut << ";";
        }
        funcsOut << "   /* " << sanitizeCBlockComment(groups[g].name) << " */\n";
    }
    funcsOut << "}\n\n";

    // ===== calc_ratelaws =====
    funcsOut << "/* Calculate ratelaws */\n";
    funcsOut << "void\n";
    funcsOut << "calc_ratelaws ( N_Vector ratelaws, N_Vector species, N_Vector expressions, N_Vector observables, double t = 0.0 )\n";
    funcsOut << "{\n";
    funcsOut << "    (void)t;\n";
    for (std::size_t r = 0; r < nRxns; ++r) {
        const auto& rxn = network.reactions.all()[r];
        funcsOut << "    NV_Ith_S(ratelaws," << r << ") = ";

        const std::string& rateLaw = rxn.getRateLaw();
        std::string cleanRate = rateLaw;
        auto localPos = cleanRate.find("|local:");
        if (localPos != std::string::npos) {
            cleanRate = cleanRate.substr(0, localPos);
        }

        const bool absoluteFlux = compile::isAbsoluteFluxReaction(model, rxn);
        const bool totalRate =
            compile::isTotalRateReaction(model, rxn.getOriginRuleName()) ||
            absoluteFlux;
        double statFactor = totalRate ? 1.0 : rxn.getFactor();
        if (!totalRate && !absoluteFlux) {
            if (const auto unitFactor = NetWriter::computeUnitConversionFactor(rxn, model, network);
                unitFactor.has_value()) {
                statFactor *= *unitFactor;
            }
        }

        bool consumedReactants = false;
        std::optional<ast::Expression> parsedRate;
        if (const auto dIt = derivedRateParams.find(rxn.getOriginRuleName());
            dIt != derivedRateParams.end() &&
            (dIt->second.isLocalFunction || dIt->second.isPerReactionLocalFunction)) {
            if (const auto fnIt = dIt->second.perReactionRateFunctions.find(r);
                fnIt != dIt->second.perReactionRateFunctions.end()) {
                parsedRate = fnIt->second.second;
            } else if (const auto rxnIt = dIt->second.perReactionRates.find(r);
                       rxnIt != dIt->second.perReactionRates.end()) {
                parsedRate = ast::Expression::number(rxnIt->second.second);
            } else if (!rxn.getReactants().empty()) {
                if (const auto spIt = dIt->second.perSpeciesRates.find(rxn.getReactants()[0]);
                    spIt != dIt->second.perSpeciesRates.end()) {
                    parsedRate = ast::Expression::number(spIt->second.second);
                }
            }
        }
        if (!parsedRate.has_value()) {
            parsedRate = rxn.getRateExpression();
        }
        if (!parsedRate.has_value()) {
            double leadingFactor = 1.0;
            parsedRate = parseRateLawExpression(cleanRate, leadingFactor);
            statFactor *= leadingFactor;
        }

        if (parsedRate.has_value()) {
            const auto expanded = ast::partialEvaluate(
                expandTopLevelRateExpression(
                    *parsedRate, rxn, model.getFunctions(), paramIndex, obsIndex, consumedReactants),
                model.getFunctions());
            if (expanded.kind() == ast::ExpressionKind::Number) {
                funcsOut << std::setprecision(17) << (statFactor * expanded.numberValue());
            } else {
                const std::string rateRef = renderExprToCVode(expanded, paramIndex, obsIndex, helpers);
                const bool willMultiply =
                    (std::abs(statFactor - 1.0) > 1e-12) ||
                    (!absoluteFlux && !consumedReactants && !rxn.getReactants().empty());
                const std::string safeRef = willMultiply ? wrapIfNeeded(rateRef) : rateRef;
                if (std::abs(statFactor - 1.0) > 1e-12) {
                    funcsOut << std::setprecision(17) << statFactor << "*" << safeRef;
                } else {
                    funcsOut << safeRef;
                }
            }
        } else {
            bool isNumeric = false;
            double rateVal = 0.0;
            try {
                std::size_t pos = 0;
                rateVal = std::stod(cleanRate, &pos);
                if (pos == cleanRate.size()) isNumeric = true;
            } catch (...) {}

            if (isNumeric) {
                double combined = statFactor * rateVal;
                funcsOut << std::setprecision(17) << combined;
            } else {
                std::string rateRef = convertRateToCVode(cleanRate, paramNames);
                const bool willMultiply =
                    (std::abs(statFactor - 1.0) > 1e-12) ||
                    (!absoluteFlux && !consumedReactants && !rxn.getReactants().empty());
                const std::string safeRef = willMultiply ? wrapIfNeeded(rateRef) : rateRef;
                if (std::abs(statFactor - 1.0) > 1e-12) {
                    funcsOut << std::setprecision(17) << statFactor << "*" << safeRef;
                } else {
                    funcsOut << safeRef;
                }
            }
        }

        // Multiply by reactant concentrations (unless absoluteFlux or special rate law already includes them)
        if (!absoluteFlux && !consumedReactants) {
            for (const auto idx : rxn.getReactants()) {
                funcsOut << "*NV_Ith_S(species," << idx << ")";
            }
        }

        funcsOut << ";\n";
    }
    funcsOut << "}\n\n\n";

    if (helpers.needMratio) {
        out << "static inline double bng_mratio(double a, double b, double z) {\n"
            << "    if (!isfinite(a) || !isfinite(b) || !isfinite(z)) return NAN;\n"
            << "    const double eps = 1e-16, tiny = 1e-32;\n"
            << "    double f_save = tiny, c_save = tiny, d_save = 0.0, err = 1.0 + eps, f = tiny;\n"
            << "    int i_odd = 0, i_even = 0;\n"
            << "    for (int j = 1; err > eps && j <= 1000000; ++j) {\n"
            << "        double p = 1.0;\n"
            << "        if (j > 1) {\n"
            << "            double den = (b + (double)(j - 2)) * (b + (double)(j - 1));\n"
            << "            if (den == 0.0) return NAN;\n"
            << "            double num = ((j % 2) != 0) ? (z * (a + (double)(++i_odd)))\n"
            << "                                        : (z * (a - (b + (double)((++i_even) - 1))));\n"
            << "            p = num / den;\n"
            << "        }\n"
            << "        double d = 1.0 + p * d_save; if (fabs(d) < tiny) d = tiny;\n"
            << "        double c = 1.0 + p / c_save; if (fabs(c) < tiny) c = tiny;\n"
            << "        d = 1.0 / d;\n"
            << "        double delta = c * d;\n"
            << "        f = delta * f_save;\n"
            << "        if (!isfinite(f)) return NAN;\n"
            << "        err = fabs(delta - 1.0);\n"
            << "        f_save = f; c_save = c; d_save = d;\n"
            << "    }\n"
            << "    return f;\n"
            << "}\n\n";
    }
    if (!helpers.tfunTables.empty()) {
        for (std::size_t ti = 0; ti < helpers.tfunTables.size(); ++ti) {
            const auto& [xs, ys] = helpers.tfunTables[ti];
            out << std::setprecision(17) << "static const double bng_tfun_x_" << ti << "[] = {";
            for (std::size_t i = 0; i < xs.size(); ++i) {
                if (i > 0) out << ", ";
                out << xs[i];
            }
            out << "};\n";
            out << std::setprecision(17) << "static const double bng_tfun_y_" << ti << "[] = {";
            for (std::size_t i = 0; i < ys.size(); ++i) {
                if (i > 0) out << ", ";
                out << ys[i];
            }
            out << "};\n";
        }
        out << "static inline double bng_tfun(const double *xs, const double *ys, int n, double x, int is_step) {\n"
            << "    if (n <= 0) return 0.0;\n"
            << "    if (isnan(x)) return NAN;\n"
            << "    if (n == 1 || x < xs[0]) return ys[0];\n"
            << "    if (x >= xs[n - 1]) return ys[n - 1];\n"
            << "    int lo = 0, hi = n;\n"
            << "    while (lo < hi) {\n"
            << "        int mid = lo + (hi - lo) / 2;\n"
            << "        if (xs[mid] <= x) lo = mid + 1;\n"
            << "        else hi = mid;\n"
            << "    }\n"
            << "    if (lo <= 0) return ys[0];\n"
            << "    if (lo >= n) return ys[n - 1];\n"
            << "    int i = lo - 1;\n"
            << "    if (is_step || xs[lo] == xs[i]) return ys[i];\n"
            << "    return ys[i] + ((x - xs[i]) / (xs[lo] - xs[i])) * (ys[lo] - ys[i]);\n"
            << "}\n\n";
    }
    out << funcsOut.str();

    // ===== calc_species_deriv =====
    out << "/* Calculate species derivatives */\n";
    out << "int\n";
    out << "calc_species_deriv ( sunrealtype time, N_Vector species, N_Vector Dspecies, void * f_data )\n";
    out << "{\n";
    out << "    int         return_val;\n";
    out << "    N_Vector *  temp_data;\n";
    out << "\n";
    out << "    N_Vector    expressions;\n";
    out << "    N_Vector    observables;\n";
    out << "    N_Vector    ratelaws;\n";
    out << "\n";
    out << "    /* cast temp_data */\n";
    out << "    temp_data = (N_Vector*)f_data;\n";
    out << "\n";
    out << "    /* sget ratelaws Vector */\n";
    out << "    expressions = temp_data[0];\n";
    out << "    observables = temp_data[1];\n";
    out << "    ratelaws    = temp_data[2];\n";
    out << "\n";
    out << "    /* calculate observables */\n";
    out << "    calc_observables( observables, species, expressions );\n";
    out << "\n";
    out << "    /* calculate ratelaws */\n";
    out << "    calc_ratelaws( ratelaws, species, expressions, observables, time );\n";
    out << "\n";
    out << "    /* calculate derivatives */\n";

    // Build derivative expressions from stoichiometry
    // First initialize all to zero
    for (std::size_t i = 0; i < nSpecies; ++i) {
        out << "    NV_Ith_S(Dspecies," << i << ") = ";
        if (fixedSpecies[i]) {
            out << "0; /* fixed species */\n";
            continue;
        }

        // Find stoich entry for this species
        bool found = false;
        for (const auto& entry : stoich) {
            if (entry.speciesIndex == i) {
                found = true;
                bool first = true;
                for (const auto& [rxnIdx, coeff] : entry.rxnCoeffs) {
                    if (first) {
                        if (coeff == 1) {
                            out << "NV_Ith_S(ratelaws," << rxnIdx << ")";
                        } else if (coeff == -1) {
                            out << "-NV_Ith_S(ratelaws," << rxnIdx << ")";
                        } else {
                            out << coeff << "*NV_Ith_S(ratelaws," << rxnIdx << ")";
                        }
                    } else {
                        if (coeff == 1) {
                            out << " + NV_Ith_S(ratelaws," << rxnIdx << ")";
                        } else if (coeff == -1) {
                            out << " - NV_Ith_S(ratelaws," << rxnIdx << ")";
                        } else if (coeff > 0) {
                            out << " + " << coeff << "*NV_Ith_S(ratelaws," << rxnIdx << ")";
                        } else {
                            out << " - " << (-coeff) << "*NV_Ith_S(ratelaws," << rxnIdx << ")";
                        }
                    }
                    first = false;
                }
                break;
            }
        }
        if (!found) {
            out << "0";
        }
        out << ";\n";
    }

    out << "\n";
    out << "    return(0);\n";
    out << "}\n\n";

    // ===== check_flag =====
    out << "/*  Check function return value...\n";
    out << " *   opt == 0 means SUNDIALS function allocates memory so check if\n";
    out << " *            returned NULL pointer\n";
    out << " *   opt == 1 means SUNDIALS function returns a flag so check if\n";
    out << " *            flag >= 0\n";
    out << " *   opt == 2 means function allocates memory so check if returned\n";
    out << " *            NULL pointer\n";
    out << " */\n";
    out << "int check_flag(void *flagvalue, char *funcname, int opt)\n";
    out << "{\n";
    out << "    int *errflag;\n";
    out << "\n";
    out << "    /* Check if SUNDIALS function returned NULL pointer - no memory allocated */\n";
    out << "    if (opt == 0 && flagvalue == NULL)\n";
    out << "    {\n";
    out << "        cout << \"\\nSUNDIALS_ERROR: \" << funcname << \"() failed - returned NULL pointer\" << endl;\n";
    out << "        return(1);\n";
    out << "    }\n";
    out << "\n";
    out << "    /* Check if flag < 0 */\n";
    out << "    else if (opt == 1)\n";
    out << "    {\n";
    out << "        errflag = (int *) flagvalue;\n";
    out << "        if (*errflag < 0)\n";
    out << "        {\n";
    out << "            cout << \"\\nSUNDIALS_ERROR: \" << funcname << \"() failed with flag = \" << errflag << endl;\n";
    out << "            return(1);\n";
    out << "        }\n";
    out << "    }\n";
    out << "\n";
    out << "    /* Check if function returned NULL pointer - no memory allocated */\n";
    out << "    else if (opt == 2 && flagvalue == NULL)\n";
    out << "    {\n";
    out << "        cout << \"\\nMEMORY_ERROR: \" << funcname << \"() failed - returned NULL pointer\" << endl;\n";
    out << "        return(1);\n";
    out << "    }\n";
    out << "\n";
    out << "    return(0);\n";
    out << "}\n\n";

    // ===== Result struct =====
    out << "/*\n";
    out << "**   ========\n";
    out << "**   result structure\n";
    out << "**   ========\n";
    out << "*/\n\n";
    out << "struct Result {\n";
    out << "    int status;\n";
    out << "    vector< vector<double> > species;\n";
    out << "    vector< vector<double> > observables;\n";
    out << "};\n\n";

    // ===== simulate function =====
    out << "/*\n";
    out << "**   ========\n";
    out << "**   main simulate command\n";
    out << "**   ========\n";
    out << "*/\n";
    out << "Result simulate( vector<double> timepoints, vector<double> species_init, vector<double> parameters)\n";
    out << "{\n";
    out << "    int       n_timepoints;\n";
    out << "    size_t    i;\n";
    out << "    size_t    j;\n";
    out << "\n";
    out << R"(    struct SolverResources {
        SUNContext context = nullptr;
        SUNMatrix matrix = nullptr;
        SUNLinearSolver linear = nullptr;
        SUNNonlinearSolver nonlinear = nullptr;
        void* cvode = nullptr;
        N_Vector expressions = nullptr;
        N_Vector observables = nullptr;
        N_Vector ratelaws = nullptr;
        N_Vector species = nullptr;

        ~SolverResources() {
            if (cvode) CVodeFree(&cvode);
            if (nonlinear) SUNNonlinSolFree(nonlinear);
            if (linear) SUNLinSolFree(linear);
            if (matrix) SUNMatDestroy(matrix);
            if (species) N_VDestroy(species);
            if (ratelaws) N_VDestroy(ratelaws);
            if (observables) N_VDestroy(observables);
            if (expressions) N_VDestroy(expressions);
            if (context) SUNContext_Free(&context);
        }
    } resources;
    auto& expressions = resources.expressions;
    auto& observables = resources.observables;
    auto& ratelaws = resources.ratelaws;
    auto& species = resources.species;
    auto& cvode_mem = resources.cvode;
    N_Vector temp_data[3];
    sunrealtype reltol, abstol, time;
    int flag;

)";

    out << "    /* make sure timepoints has correct dimensions */\n";
    out << "    if ( (timepoints.size() < 2) )\n";
    out << "    {  cout << \"TIMEPOINTS must be a vector with 2 or more elements.\" <<endl;  }\n";
    out << "\n";
    out << "    /* make sure species_init has correct dimensions */\n";
    out << "    if ( (species_init.size() != __N_SPECIES__) )\n";
    out << "    {  cout << \"SPECIES_INIT must be a vector with " << nSpecies << " elements.\" << endl;  }\n";
    out << "\n";
    out << "    /* make sure params has correct dimensions */\n";
    out << "    if ( (parameters.size() != __N_PARAMETERS__) )\n";
    out << "    {  cout << \"PARAMS must be a column vector with " << nParams << " elements.\" << endl;  }\n";
    out << "\n";
    out << "    /* get number of timepoints */\n";
    out << "    n_timepoints = timepoints.size();\n";
    out << "\n";
    out << "    /* Create output arrays */\n";
    out << "    vector< vector<double> > species_out( __N_SPECIES__ , vector<double> (n_timepoints, 0));\n";
    out << "    vector< vector<double> > observables_out( __N_OBSERVABLES__ , vector<double> (n_timepoints, 0));\n";
    out << "\n";
    out << "    double * ptr_parameters = parameters.data();\n";
    out << "\n";

    out << R"(    const auto failure = [&] {
        return Result {1, species_out, observables_out};
    };
    flag = SUNContext_Create(SUN_COMM_NULL, &resources.context);
    if (flag != SUN_SUCCESS) return failure();

    expressions = N_VNew_Serial(__N_EXPRESSIONS__, resources.context);
    observables = N_VNew_Serial(__N_OBSERVABLES__, resources.context);
    ratelaws = N_VNew_Serial(__N_RATELAWS__, resources.context);
    species = N_VNew_Serial(__N_SPECIES__, resources.context);
    if (!expressions || !observables || !ratelaws || !species) return failure();

)";
    out << "    temp_data[0] = expressions;\n";
    out << "    temp_data[1] = observables;\n";
    out << "    temp_data[2] = ratelaws;\n";
    out << "\n";
    out << "    /* calculate expressions (expressions are constant, so only do this once!) */\n";
    out << "    calc_expressions( expressions, ptr_parameters );\n";
    out << "\n";
    out << "    /* SOLVE model equations! */\n";
    out << "\n";
    out << "    /* Set the scalar relative tolerance */\n";
    out << "    reltol = " << std::scientific << opts.rtol << ";\n";
    out << "    abstol = " << std::scientific << opts.atol << ";\n";
    out << std::defaultfloat;
    out << "\n";
    out << "    /* Initialize the species vector */\n";
    out << "    for ( i = 0; i < __N_SPECIES__; i++ )\n";
    out << "    {   NV_Ith_S(species,i) = species_init[i];   }\n";
    out << "\n";
    out << "    /* write initial species populations into species_out */\n";
    out << "    for ( i = 0; i < __N_SPECIES__; i++ )\n";
    out << "    {   species_out[i][0] = species_init[i];   }\n";
    out << "\n";
    out << "    /* write initial observables populations into species_out */\n";
    out << "    calc_observables( observables, species, expressions );\n";
    out << "    for ( i = 0; i < __N_OBSERVABLES__; i++ )\n";
    out << "    {   observables_out[i][0] = NV_Ith_S(observables,i);   }\n";
    out << "\n";

    // CVodeCreate
    out << "    /*   Call CVodeCreate to create the solver memory:\n";
    out << "     *   CV_ADAMS or CV_BDF is the linear multistep method\n";
    out << "     *   A pointer to the integrator problem memory is returned and stored in cvode_mem.\n";
    out << "     */\n";
    out << "    cvode_mem = CVodeCreate(" << linearMultistep << ", resources.context);\n";
    out << "    if (check_flag((void *)cvode_mem, \"CVodeCreate\", 0))\n";
    out << "        return failure();\n\n";

    // CVodeInit
    out << "    /*   Call CVodeInit to initialize the integrator memory:\n";
    out << "     *   cvode_mem is the pointer to the integrator memory returned by CVodeCreate\n";
    out << "     *   rhs_func  is the user's right hand side function in y'=f(t,y)\n";
    out << "     *   T0        is the initial time\n";
    out << "     *   y         is the initial dependent variable vector\n";
    out << "     */\n";
    out << "    flag = CVodeInit(cvode_mem, calc_species_deriv, timepoints[0], species);\n";
    out << "    if (check_flag(&flag, \"CVodeInit\", 1))\n";
    out << "        return failure();\n\n";

    // Tolerances
    out << "    /* Set scalar relative and absolute tolerances */\n";
    out << "    flag = CVodeSStolerances(cvode_mem, reltol, abstol);\n";
    out << "    if (check_flag(&flag, \"CVodeSStolerances\", 1))\n";
    out << "        return failure();\n\n";

    // User data
    out << "    /* pass params to rhs_func */\n";
    out << "    flag = CVodeSetUserData(cvode_mem, &temp_data);\n";
    out << "    if (check_flag(&flag, \"CVodeSetFdata\", 1))\n";
    out << "        return failure();\n\n";

    // CVODE v7 uses explicit solver objects. Adams uses fixed-point
    // iteration and sparse BDF uses matrix-free SPGMR.
    out << solverSetup;
    out << "    if (check_flag(&flag, \"CVODE solver setup\", 1))\n";
    out << "        return failure();\n\n";

    // Solver options
    out << "    flag = CVodeSetMaxNumSteps(cvode_mem, " << opts.maxNumSteps << ");\n";
    out << "    if (check_flag(&flag, \"CVodeSetMaxNumSteps\", 1))\n";
    out << "        return failure();\n\n";

    out << "    flag = CVodeSetMaxErrTestFails(cvode_mem, " << opts.maxErrTestFails << ");\n";
    out << "    if (check_flag(&flag, \"CVodeSetMaxErrTestFails\", 1))\n";
    out << "        return failure();\n\n";

    out << "    flag = CVodeSetMaxConvFails(cvode_mem, " << opts.maxConvFails << ");\n";
    out << "    if (check_flag(&flag, \"CVodeSetMaxConvFails\", 1))\n";
    out << "        return failure();\n\n";

    out << "    flag = CVodeSetMaxStep(cvode_mem, " << opts.maxStep << ");\n";
    out << "    if (check_flag(&flag, \"CVodeSetMaxStep\", 1))\n";
    out << "        return failure();\n\n";

    // Integration loop
    out << "    /* integrate to each timepoint */\n";
    out << "    for ( i=1;  i < n_timepoints;  i++ )\n";
    out << "    {\n";
    out << "        flag = CVode(cvode_mem, timepoints[i], species, &time, CV_NORMAL);\n";
    out << "        if (check_flag(&flag, \"CVode\", 1)) return failure();\n";
    out << "        for ( j = 0; j < __N_SPECIES__; j++ )\n";
    out << "        {   species_out[j][i] = NV_Ith_S(species,j);   }\n";
    out << "\n";
    out << "        /* copy observables output from nvector to output array */\n";
    out << "        calc_observables( observables, species, expressions );\n";
    out << "        for ( j = 0; j < __N_OBSERVABLES__; j++ )\n";
    out << "        {   observables_out[j][i] = NV_Ith_S(observables,j);   }\n";
    out << "    }\n\n";

    out << "    return Result {0, species_out, observables_out};\n";
    out << "}\n";

    return out.str();
}

std::string CppExportWriter::convertRateToCVode(const std::string& rate, const std::vector<std::string>& paramNames) {
    std::string result = rate;

    // Replace parameter names with NV_Ith_S(expressions,i) - longer names first
    std::vector<std::pair<std::size_t, std::string>> sorted;
    for (std::size_t i = 0; i < paramNames.size(); ++i) {
        sorted.push_back({i, paramNames[i]});
    }
    std::sort(sorted.begin(), sorted.end(), [](const auto& a, const auto& b) {
        return a.second.size() > b.second.size();
    });

    for (const auto& [idx, name] : sorted) {
        std::string paramRef = "NV_Ith_S(expressions," + std::to_string(idx) + ")";
        std::size_t pos = 0;
        while ((pos = result.find(name, pos)) != std::string::npos) {
            bool validStart = (pos == 0 || (!std::isalnum(static_cast<unsigned char>(result[pos - 1])) && result[pos - 1] != '_'));
            bool validEnd = (pos + name.length() >= result.length() ||
                           (!std::isalnum(static_cast<unsigned char>(result[pos + name.length()])) && result[pos + name.length()] != '_'));
            if (validStart && validEnd) {
                result.replace(pos, name.length(), paramRef);
                pos += paramRef.length();
            } else {
                pos += name.length();
            }
        }
    }

    // Translate BNGL math syntax (`^`/`**`, `ln`, `abs`) to C/C++ `<math.h>`
    {
        std::size_t pos = 0;
        while ((pos = result.find("ln(", pos)) != std::string::npos) {
            const bool validStart = (pos == 0 || (!std::isalnum(static_cast<unsigned char>(result[pos - 1])) && result[pos - 1] != '_'));
            if (validStart) {
                result.replace(pos, 2, "log");
                pos += 4;
            } else {
                pos += 3;
            }
        }
    }
    {
        std::size_t pos = 0;
        while ((pos = result.find("abs(", pos)) != std::string::npos) {
            const bool validStart = (pos == 0 || (!std::isalnum(static_cast<unsigned char>(result[pos - 1])) && result[pos - 1] != '_'));
            if (validStart) {
                result.replace(pos, 3, "fabs");
                pos += 5;
            } else {
                pos += 4;
            }
        }
    }
    result = rewritePowOperatorToCVode(std::move(result));

    return result;
}

std::vector<CppExportWriter::ObservableGroup> CppExportWriter::computeObservableGroups(
    const ast::Model& model, const engine::GeneratedNetwork& network) {
    std::vector<ObservableGroup> groups;
    std::unique_ptr<compile::CompiledModel> compiledModel;
    std::unique_ptr<engine::ObservableProjection> projection;
    const auto ensureProjection = [&]() {
        if (!projection) {
            compiledModel = std::make_unique<compile::CompiledModel>(model);
            projection = std::make_unique<engine::ObservableProjection>(*compiledModel);
        }
    };

    const auto& observables = model.getObservables();
    groups.reserve(observables.size());

    for (std::size_t observableIndex = 0; observableIndex < observables.size(); ++observableIndex) {
        const auto& observable = observables[observableIndex];
        ObservableGroup group;
        group.name = observable.getName();
        group.type = observable.getType();

        if (const auto& indexed = observable.getIndexedSpeciesWeights(); indexed.has_value()) {
            for (const auto& [speciesIndex, rawWeight] : *indexed) {
                if (speciesIndex < network.species.size() && rawWeight > 0.0) {
                    const auto w = static_cast<std::size_t>(std::llround(rawWeight));
                    if (w > 0) {
                        group.entries.push_back({speciesIndex, w});
                    }
                }
            }
            groups.push_back(std::move(group));
            continue;
        }

        ensureProjection();
        for (std::size_t speciesIndex = 0; speciesIndex < network.species.size(); ++speciesIndex) {
            const auto& species = network.species.get(speciesIndex);
            const auto weight = projection->weight(
                observableIndex,
                species.getSpeciesGraph().getGraph(),
                species.getCompartment());
            if (weight > 0) {
                group.entries.push_back(
                    {speciesIndex, static_cast<std::size_t>(weight)});
            }
        }

        groups.push_back(std::move(group));
    }

    return groups;
}

std::vector<CppExportWriter::StoichEntry> CppExportWriter::computeStoichiometry(
    const engine::GeneratedNetwork& network, std::size_t nSpecies) {
    std::map<std::size_t, std::map<std::size_t, int>> stoichMap;

    for (std::size_t r = 0; r < network.reactions.size(); ++r) {
        const auto& rxn = network.reactions.all()[r];
        for (const auto idx : rxn.getReactants()) {
            stoichMap[idx][r] -= 1;
        }
        for (const auto idx : rxn.getProducts()) {
            stoichMap[idx][r] += 1;
        }
    }

    std::vector<StoichEntry> result;
    for (auto& [specIdx, rxnMap] : stoichMap) {
        StoichEntry entry;
        entry.speciesIndex = specIdx;
        for (auto& [rxnIdx, coeff] : rxnMap) {
            if (coeff != 0) {
                entry.rxnCoeffs.push_back({rxnIdx, coeff});
            }
        }
        if (!entry.rxnCoeffs.empty()) {
            result.push_back(std::move(entry));
        }
    }

    return result;
}

} // namespace bng::io
