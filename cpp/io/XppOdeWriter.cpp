#include "io/XppOdeWriter.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "ast/Expression.hpp"
#include "compile/CompiledModel.hpp"
#include "compile/TotalRate.hpp"
#include "engine/ObservableProjection.hpp"
#include "io/EnergyExportGuard.hpp"
#include "io/NetWriter.hpp"

namespace bng::io {

namespace {

std::string fmtNum(double v) {
    if (!std::isfinite(v)) return "0";
    std::ostringstream oss;
    oss << std::setprecision(15) << v;
    return oss.str();
}

std::string speciesVar(std::size_t idx) {
    return "S" + std::to_string(idx + 1);
}

std::string renderExprToXpp(
    const ast::Expression& expr,
    const std::unordered_map<std::string, std::size_t>& paramIndex,
    const std::unordered_map<std::string, std::size_t>& obsIndex,
    const std::unordered_map<std::string, const ast::Function*>& funcMap,
    const std::unordered_set<std::string>& localArgs,
    std::set<std::string>& usedObservables,
    std::set<std::string>& usedFunctions,
    bool& timeDependent) {
    using Kind = ast::ExpressionKind;
    switch (expr.kind()) {
        case Kind::Number:
            return fmtNum(expr.numberValue());
        case Kind::Identifier: {
            const auto& name = expr.name();
            if (name.rfind("__bng_sp_", 0) == 0) {
                const std::size_t idx = std::stoull(name.substr(9));
                return speciesVar(idx);
            }
            if (localArgs.count(name) != 0) {
                return name;
            }
            if (obsIndex.count(name) != 0) {
                usedObservables.insert(name);
                return name;
            }
            if (paramIndex.count(name) != 0) {
                return name;
            }
            if (name == "time" || name == "t") {
                timeDependent = true;
                return "t";
            }
            if (name == "_pi" || name == "pi" || name == "_PI") return "pi";
            if (name == "_e" || name == "e") return "exp(1)";
            return name;
        }
        case Kind::Unary: {
            const auto arg = renderExprToXpp(
                expr.args().front(), paramIndex, obsIndex, funcMap, localArgs,
                usedObservables, usedFunctions, timeDependent);
            if (expr.name() == "-" || expr.name() == "+") {
                return "(" + expr.name() + arg + ")";
            }
            if (expr.name() == "!" || expr.name() == "~") {
                return "(if(" + arg + "==0)then(1)else(0))";
            }
            return arg;
        }
        case Kind::Binary: {
            const auto lhs = renderExprToXpp(
                expr.args()[0], paramIndex, obsIndex, funcMap, localArgs,
                usedObservables, usedFunctions, timeDependent);
            const auto rhs = renderExprToXpp(
                expr.args()[1], paramIndex, obsIndex, funcMap, localArgs,
                usedObservables, usedFunctions, timeDependent);
            const auto& op = expr.name();
            if (op == "^" || op == "**") {
                return "(" + lhs + "^" + rhs + ")";
            }
            if (op == "%") {
                return "mod(" + lhs + "," + rhs + ")";
            }
            if (op == "!=" || op == "~=") {
                return "(if(" + lhs + "~=" + rhs + ")then(1)else(0))";
            }
            if (op == "==" || op == "&&" || op == "||" ||
                op == "<" || op == "<=" || op == ">" || op == ">=") {
                std::string xppOp = op;
                if (op == "&&") xppOp = "&";
                else if (op == "||") xppOp = "|";
                return "(if(" + lhs + xppOp + rhs + ")then(1)else(0))";
            }
            return "(" + lhs + op + rhs + ")";
        }
        case Kind::Function: {
            const auto& fname = expr.name();
            const std::string lower = detail::toLowerAscii(fname);
            std::vector<std::string> renderedArgs;
            renderedArgs.reserve(expr.args().size());
            for (const auto& a : expr.args()) {
                renderedArgs.push_back(renderExprToXpp(
                    a, paramIndex, obsIndex, funcMap, localArgs,
                    usedObservables, usedFunctions, timeDependent));
            }
            auto joinArgs = [&]() {
                std::string s;
                for (std::size_t i = 0; i < renderedArgs.size(); ++i) {
                    if (i > 0) s += ",";
                    s += renderedArgs[i];
                }
                return s;
            };
            if (lower == "ln") return "log(" + joinArgs() + ")";
            if (lower == "log2" && renderedArgs.size() == 1) {
                return "(log(" + renderedArgs[0] + ")/log(2))";
            }
            if (lower == "log10" && renderedArgs.size() == 1) {
                return "log10(" + renderedArgs[0] + ")";
            }
            if (lower == "rint" && renderedArgs.size() == 1) {
                return "flr(" + renderedArgs[0] + "+0.5)";
            }
            if (lower == "if" && renderedArgs.size() == 3) {
                return "(if(" + renderedArgs[0] + ">0)then(" + renderedArgs[1] + ")else(" + renderedArgs[2] + "))";
            }
            if ((lower == "min" || lower == "max") && renderedArgs.size() == 2) {
                return lower + "(" + renderedArgs[0] + "," + renderedArgs[1] + ")";
            }
            if (lower == "sin" || lower == "cos" || lower == "tan" ||
                lower == "asin" || lower == "acos" || lower == "atan" ||
                lower == "atan2" || lower == "sinh" || lower == "cosh" ||
                lower == "tanh" || lower == "exp" || lower == "log" ||
                lower == "sqrt" || lower == "abs" || lower == "floor" ||
                lower == "ceil" || lower == "heav" || lower == "sign" ||
                lower == "erf" || lower == "erfc" || lower == "pow") {
                return lower + "(" + joinArgs() + ")";
            }
            if (auto it = funcMap.find(fname); it != funcMap.end()) {
                const auto* fn = it->second;
                if (fn->getArgs().empty()) {
                    // Inline zero-arg functions directly since XPP has no 0-arg user functions
                    return "(" + renderExprToXpp(
                        fn->getExpression(), paramIndex, obsIndex, funcMap, {},
                        usedObservables, usedFunctions, timeDependent) + ")";
                }
                usedFunctions.insert(fname);
                return fname + "(" + joinArgs() + ")";
            }
            if (renderedArgs.empty() && obsIndex.count(fname) != 0) {
                usedObservables.insert(fname);
                return fname;
            }
            return fname + "(" + joinArgs() + ")";
        }
        case Kind::ObservableRef: {
            usedObservables.insert(expr.name());
            return expr.name();
        }
        case Kind::TableFunction: {
#ifdef BNG3_HOSTED_PROFILE
            if (expr.tableXValues().empty() && !expr.tableFilePath().empty()) {
                throw std::runtime_error(
                    "HOST_FS_UNSUPPORTED: XppOdeWriter cannot load file-backed tfun('" +
                    expr.tableFilePath() + "') in hosted profile");
            }
#endif
            const auto& x = expr.tableXValues();
            const auto& y = expr.tableYValues();
            if (x.empty() || x.size() != y.size() || expr.args().empty()) {
                return "0";
            }
            const std::string argStr = renderExprToXpp(
                expr.args().front(), paramIndex, obsIndex, funcMap, localArgs,
                usedObservables, usedFunctions, timeDependent);
            if (x.size() == 1) return fmtNum(y.front());
            std::ostringstream oss;
            oss << fmtNum(y.front());
            for (std::size_t i = 1; i < x.size(); ++i) {
                oss << "+(" << fmtNum(y[i] - y[i - 1]) << ")*heav(" << argStr << "-" << fmtNum(x[i]) << ")";
            }
            return "(" + oss.str() + ")";
        }
    }
    return "0";
}

} // namespace

std::string XppOdeWriter::write(
    const ast::Model& model,
    const engine::GeneratedNetwork& network,
    const XppOdeOptions& options) {
    requireNoEnergySemantics(model, "XPP ODE export");
    compile::requireNoNativeEvents(model, "XPP ODE export");
    const compile::CompiledModel compiled(model);
    const engine::ObservableProjection projection(compiled);

    const std::string modelName = !options.modelName.empty()
        ? options.modelName
        : (!model.getModelName().empty() ? model.getModelName() : "model");

    const std::size_t nSpecies = network.species.size();
    std::unordered_map<std::string, std::size_t> paramIndex;
    const auto& params = model.getParameters().all();
    for (std::size_t i = 0; i < params.size(); ++i) {
        paramIndex[params[i].getName()] = i;
    }

    std::unordered_map<std::string, std::size_t> obsIndex;
    for (std::size_t i = 0; i < projection.size(); ++i) {
        obsIndex[projection.name(i)] = i;
    }

    std::unordered_map<std::string, const ast::Function*> funcMap;
    for (const auto& fn : model.getFunctions()) {
        funcMap[fn.getName()] = &fn;
    }

    std::set<std::string> usedObservables;
    std::set<std::string> usedFunctions;
    bool timeDependent = false;

    struct RhsTerm {
        double coeff = 0.0;
        std::string velocity;
    };
    std::vector<std::vector<RhsTerm>> rhsTerms(nSpecies);

    for (const auto& rxn : network.reactions.all()) {
        if (rxn.getDelayExpression().has_value()) {
            throw std::runtime_error("XPP ODE export does not support delayed reactions");
        }
        const bool isAbsFlux = compile::isAbsoluteFluxReaction(model, rxn);
        double factor = rxn.getFactor();
        if (!network.ratesIncludeUnitConversion) {
            if (auto unitFactor = NetWriter::computeUnitConversionFactor(rxn, model, network);
                unitFactor.has_value()) {
                factor *= *unitFactor;
            }
        }

        // Net stoichiometry map
        std::map<std::size_t, double> netStoich;
        for (const auto idx : rxn.getReactants()) {
            netStoich[idx] -= 1.0;
        }
        for (const auto idx : rxn.getProducts()) {
            netStoich[idx] += 1.0;
        }

        std::string rateStr;
        if (rxn.getRateExpression().has_value()) {
            bool consumedReactants = false;
            const ast::Expression expanded = detail::expandTopLevelRateExpression(
                *rxn.getRateExpression(), rxn, model.getFunctions(),
                paramIndex, obsIndex, consumedReactants);
            rateStr = renderExprToXpp(
                expanded, paramIndex, obsIndex, funcMap, {},
                usedObservables, usedFunctions, timeDependent);
            if (!consumedReactants && !isAbsFlux && !rxn.getReactants().empty()) {
                std::ostringstream vel;
                vel << "(" << rateStr << ")";
                for (const auto rIdx : rxn.getReactants()) {
                    vel << "*" << speciesVar(rIdx);
                }
                rateStr = vel.str();
            }
        } else {
            double leading = 1.0;
            if (auto parsed = detail::parseRateLawExpression(rxn.getRateLaw(), leading);
                parsed.has_value()) {
                bool consumedReactants = false;
                const ast::Expression expanded = detail::expandTopLevelRateExpression(
                    *parsed, rxn, model.getFunctions(),
                    paramIndex, obsIndex, consumedReactants);
                rateStr = renderExprToXpp(
                    expanded, paramIndex, obsIndex, funcMap, {},
                    usedObservables, usedFunctions, timeDependent);
                factor *= leading;
                if (!consumedReactants && !isAbsFlux && !rxn.getReactants().empty()) {
                    std::ostringstream vel;
                    vel << "(" << rateStr << ")";
                    for (const auto rIdx : rxn.getReactants()) {
                        vel << "*" << speciesVar(rIdx);
                    }
                    rateStr = vel.str();
                }
            } else {
                rateStr = rxn.getRateLaw();
                if (!isAbsFlux && !rxn.getReactants().empty()) {
                    std::ostringstream vel;
                    vel << "(" << rateStr << ")";
                    for (const auto rIdx : rxn.getReactants()) {
                        vel << "*" << speciesVar(rIdx);
                    }
                    rateStr = vel.str();
                }
            }
        }

        for (const auto& [spIdx, stoich] : netStoich) {
            if (spIdx >= nSpecies) continue;
            if (network.species.get(spIdx).isConstant()) continue; // fixed ($) species: dS/dt = 0
            const double coeff = stoich * factor;
            if (coeff != 0.0) {
                rhsTerms[spIdx].push_back(RhsTerm{coeff, rateStr});
            }
        }
    }

    // Transitively collect functions/observables referenced inside multi-arg functions
    std::vector<std::string> emittedFunctions;
    std::set<std::string> visitedFns;
    std::vector<std::string> fnQueue(usedFunctions.begin(), usedFunctions.end());
    std::map<std::string, std::string> renderedFunctionBodies;
    while (!fnQueue.empty()) {
        const std::string fname = fnQueue.back();
        fnQueue.pop_back();
        if (!visitedFns.insert(fname).second) continue;
        auto it = funcMap.find(fname);
        if (it == funcMap.end() || it->second->getArgs().empty()) continue;
        std::unordered_set<std::string> localArgs(it->second->getArgs().begin(), it->second->getArgs().end());
        std::set<std::string> nestedFns;
        const std::string body = renderExprToXpp(
            it->second->getExpression(), paramIndex, obsIndex, funcMap, localArgs,
            usedObservables, nestedFns, timeDependent);
        renderedFunctionBodies[fname] = body;
        emittedFunctions.push_back(fname);
        for (const auto& nf : nestedFns) {
            if (visitedFns.count(nf) == 0) fnQueue.push_back(nf);
        }
    }
    std::sort(emittedFunctions.begin(), emittedFunctions.end());

    // Build observable definitions for any referenced observable
    std::vector<std::string> obsDefs;
    if (!usedObservables.empty()) {
        std::vector<std::map<std::size_t, int>> obsWeights(projection.size());
        for (std::size_t s = 0; s < nSpecies; ++s) {
            const auto& sp = network.species.get(s);
            const auto weights = projection.weights(sp.getSpeciesGraph().getGraph(), sp.getCompartment());
            for (std::size_t o = 0; o < weights.size(); ++o) {
                if (weights[o] != 0) obsWeights[o][s] = weights[o];
            }
        }
        for (const auto& obsName : usedObservables) {
            auto it = obsIndex.find(obsName);
            if (it == obsIndex.end()) continue;
            const auto& wmap = obsWeights[it->second];
            std::ostringstream rhs;
            if (wmap.empty()) {
                rhs << "0";
            } else {
                bool first = true;
                for (const auto& [spIdx, w] : wmap) {
                    if (!first) rhs << "+";
                    first = false;
                    if (w == 1) rhs << speciesVar(spIdx);
                    else rhs << w << "*" << speciesVar(spIdx);
                }
            }
            obsDefs.push_back(obsName + "=" + rhs.str());
        }
    }

    std::ostringstream ode;
    ode << "# " << modelName << ".ode\n";
    ode << "# ODE system exported by BioNetGen 3 (XPPAUT format)\n";
    if (timeDependent) {
        ode << "# Note: time-dependent expressions reference XPP independent variable t.\n";
    }
    ode << "#\n";
    ode << "# ---- Species legend ----\n";
    for (std::size_t i = 0; i < nSpecies; ++i) {
        const auto& sp = network.species.get(i);
        ode << "#   " << speciesVar(i) << " = " << sp.canonicalName();
        if (sp.isConstant()) ode << " (fixed)";
        ode << "\n";
    }
    ode << "\n";

    ode << "# ---- Parameters ----\n";
    if (params.empty()) {
        ode << "# (no named parameters)\n";
    } else {
        for (const auto& param : params) {
            double val = 0.0;
            try {
                val = model.getParameters().evaluate(param.getName(), 0.0);
            } catch (...) {
                val = param.getValue();
            }
            ode << "par " << param.getName() << "=" << fmtNum(val) << "\n";
        }
    }
    ode << "\n";

    if (!obsDefs.empty()) {
        ode << "# ---- Observables ----\n";
        for (const auto& def : obsDefs) {
            ode << def << "\n";
        }
        ode << "\n";
    }

    if (!emittedFunctions.empty()) {
        ode << "# ---- Functions ----\n";
        for (const auto& fname : emittedFunctions) {
            const auto* fn = funcMap.at(fname);
            ode << fname << "(";
            for (std::size_t i = 0; i < fn->getArgs().size(); ++i) {
                if (i > 0) ode << ",";
                ode << fn->getArgs()[i];
            }
            ode << ")=" << renderedFunctionBodies.at(fname) << "\n";
        }
        ode << "\n";
    }

    ode << "# ---- Initial conditions ----\n";
    for (std::size_t i = 0; i < nSpecies; ++i) {
        ode << "init " << speciesVar(i) << "=" << fmtNum(network.species.get(i).getAmount()) << "\n";
    }
    ode << "\n";

    ode << "# ---- ODEs ----\n";
    for (std::size_t i = 0; i < nSpecies; ++i) {
        ode << "d" << speciesVar(i) << "/dt=";
        const auto& terms = rhsTerms[i];
        if (terms.empty()) {
            ode << "0\n";
            continue;
        }
        std::string line;
        for (const auto& term : terms) {
            const double mag = std::abs(term.coeff);
            const char sign = term.coeff < 0.0 ? '-' : '+';
            line.push_back(sign);
            if (std::abs(mag - 1.0) > 1e-12) {
                line += fmtNum(mag) + "*";
            }
            line += "(" + term.velocity + ")";
        }
        if (!line.empty() && line.front() == '+') {
            line.erase(line.begin());
        }
        ode << line << "\n";
    }
    ode << "\n";
    ode << "done\n";

    return ode.str();
}

} // namespace bng::io
