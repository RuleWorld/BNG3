#include "analysis/BifurcationAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "engine/OdeIntegrator.hpp"
#include "io/JsonUtils.hpp"

namespace bng::analysis {

namespace {

DenseMatrix finiteDiffJacobian(
    const std::function<void(const std::vector<double>&, std::vector<double>&)>& fn,
    const std::vector<double>& x,
    double step) {
    const std::size_t n = x.size();
    DenseMatrix J(n, n, 0.0);
    std::vector<double> xPert = x;
    std::vector<double> fPlus(n, 0.0), fMinus(n, 0.0);
    for (std::size_t c = 0; c < n; ++c) {
        const double h = std::max(1e-8, step * std::max(1.0, std::abs(x[c])));
        const double orig = xPert[c];
        xPert[c] = orig + h;
        fn(xPert, fPlus);
        xPert[c] = orig - h;
        fn(xPert, fMinus);
        xPert[c] = orig;
        for (std::size_t r = 0; r < n; ++r) {
            J(r, c) = (fPlus[r] - fMinus[r]) / (2.0 * h);
        }
    }
    return J;
}

bool dampedNewtonSolve(
    const std::function<void(const std::vector<double>&, std::vector<double>&)>& fn,
    std::vector<double>& x,
    double tol,
    int maxIter,
    double jacStep,
    double& outNorm,
    DenseMatrix& outJac) {
    const std::size_t n = x.size();
    std::vector<double> f(n, 0.0), trial(n, 0.0), fTrial(n, 0.0);

    const auto infNorm = [](const std::vector<double>& v) {
        double m = 0.0;
        for (const double val : v) m = std::max(m, std::abs(val));
        return m;
    };

    fn(x, f);
    outNorm = infNorm(f);

    for (int iter = 0; iter < maxIter; ++iter) {
        outJac = finiteDiffJacobian(fn, x, jacStep);
        if (outNorm < tol) {
            return true;
        }
        std::vector<double> negF(n);
        for (std::size_t i = 0; i < n; ++i) negF[i] = -f[i];
        std::vector<double> dx;
        if (!DenseLinAlg::trySolveLU(outJac, negF, dx)) {
            return false;
        }

        double alpha = 1.0;
        bool accepted = false;
        for (int ls = 0; ls < 12; ++ls) {
            for (std::size_t i = 0; i < n; ++i) {
                trial[i] = x[i] + alpha * dx[i];
            }
            fn(trial, fTrial);
            const double trialNorm = infNorm(fTrial);
            if (trialNorm < outNorm || trialNorm < tol) {
                x = trial;
                f = fTrial;
                outNorm = trialNorm;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted) {
            return outNorm < tol * 1e2;
        }
    }
    outJac = finiteDiffJacobian(fn, x, jacStep);
    return outNorm < tol * 10.0;
}

void detectBranchBifurcations(
    const std::vector<ContinuationPoint>& branch,
    const std::string& branchName,
    const BifurcationOptions& opts,
    std::vector<BifurcationEvent>& outEvents,
    bool& outHasHopf,
    bool& outHasSaddleNode) {
    if (branch.size() < 2) return;

    const auto dominantRealPair = [&](const ContinuationPoint& pt) -> std::pair<double, double> {
        // Returns (maxReal, imagOfMaxReal)
        if (pt.eigenvalues.empty()) return {0.0, 0.0};
        std::size_t best = 0;
        for (std::size_t i = 1; i < pt.eigenvalues.size(); ++i) {
            if (pt.eigenvalues[i].real() > pt.eigenvalues[best].real()) {
                best = i;
            }
        }
        return {pt.eigenvalues[best].real(), std::abs(pt.eigenvalues[best].imag())};
    };

    for (std::size_t i = 1; i < branch.size(); ++i) {
        const auto& prev = branch[i - 1];
        const auto& curr = branch[i];
        if (!prev.converged || !curr.converged || prev.eigenvalues.empty() || curr.eigenvalues.empty()) {
            continue;
        }
        const auto [rPrev, imPrev] = dominantRealPair(prev);
        const auto [rCurr, imCurr] = dominantRealPair(curr);

        // Stability change across zero real part
        if ((rPrev < -opts.stabilityTol && rCurr > opts.stabilityTol) ||
            (rPrev > opts.stabilityTol && rCurr < -opts.stabilityTol) ||
            (rPrev * rCurr < 0.0 && (std::abs(rPrev) > opts.stabilityTol || std::abs(rCurr) > opts.stabilityTol))) {
            const double t = std::abs(rPrev) / (std::abs(rPrev) + std::abs(rCurr) + 1e-30);
            const double pCrit = prev.paramValue + t * (curr.paramValue - prev.paramValue);
            const double imCrit = 0.5 * (imPrev + imCurr);
            BifurcationEvent ev;
            ev.branch = branchName;
            ev.paramValue = pCrit;
            ev.pointIndex = i;
            if (imCrit > opts.hopfImagTol) {
                ev.type = "HOPF";
                ev.frequency = imCrit;
                outHasHopf = true;
            } else {
                ev.type = "SADDLE_NODE";
                outHasSaddleNode = true;
            }
            outEvents.push_back(std::move(ev));
            continue;
        }

        // Also detect sudden fold-jump discontinuity along continuation branch
        double jumpSq = 0.0;
        double refNormSq = 0.0;
        for (std::size_t s = 0; s < prev.state.size() && s < curr.state.size(); ++s) {
            const double diff = curr.state[s] - prev.state[s];
            jumpSq += diff * diff;
            refNormSq += prev.state[s] * prev.state[s];
        }
        const double relJump = std::sqrt(jumpSq) / std::max(1.0, std::sqrt(refNormSq));
        if (relJump > 0.25 && branch.size() >= 10) {
            BifurcationEvent ev;
            ev.type = "SADDLE_NODE";
            ev.branch = branchName;
            ev.paramValue = 0.5 * (prev.paramValue + curr.paramValue);
            ev.pointIndex = i;
            outHasSaddleNode = true;
            outEvents.push_back(std::move(ev));
        }
    }
}

void detectHysteresis(
    const std::vector<ContinuationPoint>& fwd,
    const std::vector<ContinuationPoint>& bwd,
    const BifurcationOptions& opts,
    BifurcationResult& res) {
    if (fwd.empty() || bwd.empty()) return;
    // bwd runs max->min, reverse index pairs match fwd[i].paramValue
    for (std::size_t i = 0; i < fwd.size() && i < bwd.size(); ++i) {
        const auto& f = fwd[i];
        const auto& b = bwd[bwd.size() - 1 - i];
        if (!f.converged || !b.converged || f.state.size() != b.state.size()) continue;
        double maxDiff = 0.0;
        for (std::size_t s = 0; s < f.state.size(); ++s) {
            maxDiff = std::max(maxDiff, std::abs(f.state[s] - b.state[s]));
        }
        if (maxDiff > opts.hysteresisJumpTol) {
            res.hasBistability = true;
            res.hasSaddleNode = true;
            BifurcationEvent ev;
            ev.type = "HYSTERESIS";
            ev.branch = "bidirectional";
            ev.paramValue = f.paramValue;
            ev.pointIndex = i;
            res.bifurcations.push_back(std::move(ev));
            break;
        }
    }
}

} // namespace

BifurcationResult BifurcationAnalyzer::analyze(
    ast::Model& model,
    const engine::GeneratedNetwork& network,
    const BifurcationOptions& options) {
    if (options.parameterName.empty() || !model.getParameters().contains(options.parameterName)) {
        throw std::runtime_error("BifurcationAnalyzer: unknown parameter '" + options.parameterName + "'");
    }
    const std::size_t nS = network.species.size();
    const std::size_t nSteps = std::max<std::size_t>(2, options.numSteps);

    const ast::Parameter origParam = model.getParameters().get(options.parameterName);
    struct ParamGuard {
        ast::Model& m;
        const ast::Parameter& param;
        ~ParamGuard() {
            m.getParameters().add(param);
            m.getParameters().evaluateAll();
            m.refreshParameterDependentCompartments();
        }
    } guard{model, origParam};

    // Determine stoichiometric conserved subspace
    engine::OdeIntegrator baseInteg(model, network);
    const auto& compiledRxns = baseInteg.getCompiledReactions();
    const auto& fixedSpecies = baseInteg.getFixedSpecies();
    DenseMatrix N(nS, compiledRxns.size(), 0.0);
    for (std::size_t r = 0; r < compiledRxns.size(); ++r) {
        for (const std::size_t ri : compiledRxns[r].reactantIndices) {
            if (ri < nS) N(ri, r) -= 1.0;
        }
        for (const std::size_t pi : compiledRxns[r].productIndices) {
            if (pi < nS) N(pi, r) += 1.0;
        }
    }
    const auto sub = DenseLinAlg::conservedSubspace(N, fixedSpecies, options.conservationTol);
    const std::size_t rDim = sub.reducedDim;

    std::vector<double> yRef(nS, 0.0);
    for (std::size_t i = 0; i < nS; ++i) {
        yRef[i] = network.species.get(i).getAmount();
    }
    std::vector<double> yIRef(rDim, 0.0);
    for (std::size_t i = 0; i < rDim; ++i) {
        yIRef[i] = yRef[sub.independentIndices[i]];
    }

    const auto liftFromReduced = [&](const std::vector<double>& yI) -> std::vector<double> {
        std::vector<double> dI(rDim, 0.0);
        for (std::size_t i = 0; i < rDim; ++i) dI[i] = yI[i] - yIRef[i];
        const auto dFull = sub.L.matvec(dI);
        std::vector<double> yFull = yRef;
        for (std::size_t s = 0; s < nS; ++s) {
            yFull[s] += dFull[s];
        }
        return yFull;
    };

    BifurcationResult res;
    res.parameterName = options.parameterName;
    res.speciesNames.resize(nS);
    for (std::size_t s = 0; s < nS; ++s) {
        res.speciesNames[s] = network.species.get(s).canonicalName();
    }

    const auto runSweep = [&](bool forward) -> std::vector<ContinuationPoint> {
        std::vector<ContinuationPoint> pts;
        pts.reserve(nSteps);

        std::vector<double> yICurrent;
        bool hasWarmStart = false;

        for (std::size_t step = 0; step < nSteps; ++step) {
            const double frac = static_cast<double>(step) / static_cast<double>(nSteps - 1);
            const double pVal = forward
                ? (options.paramMin + frac * (options.paramMax - options.paramMin))
                : (options.paramMax - frac * (options.paramMax - options.paramMin));

            model.getParameters().add(ast::Parameter(options.parameterName, ast::Expression::number(pVal)));
            model.getParameters().evaluateAll();
            model.refreshParameterDependentCompartments();

            engine::GeneratedNetwork netCopy = network;
            netCopy.resetSimulationSession();
            engine::OdeIntegrator integ(model, netCopy);

            // First point or fallback: integrate ODE from initial / warm-started network
            if (!hasWarmStart) {
                engine::OdeOptions odeOpts;
                odeOpts.method = "cvode";
                odeOpts.tStart = 0.0;
                odeOpts.tEnd = options.steadyStateEnd;
                odeOpts.nSteps = 100;
                odeOpts.steadyState = true;
                odeOpts.steadyStateTol = 1e-8;
                const auto odeRes = integ.integrate(odeOpts);
                yICurrent.resize(rDim);
                if (!odeRes.concentrations.empty()) {
                    const auto& lastY = odeRes.concentrations.back();
                    for (std::size_t i = 0; i < rDim; ++i) {
                        yICurrent[i] = lastY[sub.independentIndices[i]];
                    }
                } else {
                    yICurrent = yIRef;
                }
                hasWarmStart = true;
            }

            ContinuationPoint pt;
            pt.paramValue = pVal;

            if (rDim == 0) {
                pt.state = yRef;
                pt.converged = true;
                pt.isStable = true;
                pts.push_back(std::move(pt));
                continue;
            }

            std::vector<double> dydtFull(nS, 0.0);
            const auto reducedRhs = [&](const std::vector<double>& yI, std::vector<double>& fI) {
                const auto yFull = liftFromReduced(yI);
                integ.derivs(0.0, yFull.data(), dydtFull.data());
                fI.resize(rDim);
                for (std::size_t i = 0; i < rDim; ++i) {
                    fI[i] = dydtFull[sub.independentIndices[i]];
                }
            };

            DenseMatrix J_I(rDim, rDim, 0.0);
            bool ok = dampedNewtonSolve(
                reducedRhs, yICurrent, options.newtonTol, options.maxNewtonIter,
                options.jacobianStep, pt.residualNorm, J_I);

            // Check nonnegativity of lifted state; if Newton jumped negative, re-seed from ODE
            auto lifted = liftFromReduced(yICurrent);
            bool negative = std::any_of(lifted.begin(), lifted.end(), [](double v) { return v < -1e-6; });
            if (!ok || negative) {
                engine::GeneratedNetwork netSeed = network;
                netSeed.resetSimulationSession();
                engine::OdeIntegrator integSeed(model, netSeed);
                engine::OdeOptions odeOpts;
                odeOpts.method = "cvode";
                odeOpts.tStart = 0.0;
                odeOpts.tEnd = options.steadyStateEnd;
                odeOpts.nSteps = 100;
                odeOpts.steadyState = true;
                const auto odeRes = integSeed.integrate(odeOpts);
                if (!odeRes.concentrations.empty()) {
                    const auto& lastY = odeRes.concentrations.back();
                    for (std::size_t i = 0; i < rDim; ++i) {
                        yICurrent[i] = lastY[sub.independentIndices[i]];
                    }
                    ok = dampedNewtonSolve(
                        reducedRhs, yICurrent, options.newtonTol, options.maxNewtonIter,
                        options.jacobianStep, pt.residualNorm, J_I);
                    lifted = liftFromReduced(yICurrent);
                }
            }

            pt.converged = ok;
            pt.state = std::move(lifted);
            pt.eigenvalues = DenseLinAlg::francisQrEigen(J_I);
            double maxReal = -std::numeric_limits<double>::infinity();
            for (const auto& lam : pt.eigenvalues) {
                maxReal = std::max(maxReal, lam.real());
            }
            pt.maxRealEigenvalue = pt.eigenvalues.empty() ? 0.0 : maxReal;
            pt.isStable = pt.converged && (pt.maxRealEigenvalue < -options.stabilityTol);
            pts.push_back(std::move(pt));
        }
        return pts;
    };

    res.forwardBranch = runSweep(true);
    detectBranchBifurcations(
        res.forwardBranch, "forward", options, res.bifurcations, res.hasHopf, res.hasSaddleNode);

    if (options.bidirectional) {
        res.backwardBranch = runSweep(false);
        detectBranchBifurcations(
            res.backwardBranch, "backward", options, res.bifurcations, res.hasHopf, res.hasSaddleNode);
        detectHysteresis(res.forwardBranch, res.backwardBranch, options, res);
    }

    return res;
}

BifurcationResult BifurcationAnalyzer::analyzeCustomRhs(
    const RhsFn& rhs,
    const std::vector<double>& initialState,
    const std::vector<std::string>& stateNames,
    const BifurcationOptions& options) {
    const std::size_t n = initialState.size();
    const std::size_t nSteps = std::max<std::size_t>(2, options.numSteps);
    BifurcationResult res;
    res.parameterName = options.parameterName;
    res.speciesNames = stateNames;

    const auto runSweep = [&](bool forward) -> std::vector<ContinuationPoint> {
        std::vector<ContinuationPoint> pts;
        pts.reserve(nSteps);
        std::vector<double> x = initialState;
        for (std::size_t step = 0; step < nSteps; ++step) {
            const double frac = static_cast<double>(step) / static_cast<double>(nSteps - 1);
            const double pVal = forward
                ? (options.paramMin + frac * (options.paramMax - options.paramMin))
                : (options.paramMax - frac * (options.paramMax - options.paramMin));

            const auto fn = [&](const std::vector<double>& state, std::vector<double>& f) {
                f.assign(n, 0.0);
                rhs(pVal, state, f);
            };
            ContinuationPoint pt;
            pt.paramValue = pVal;
            DenseMatrix J(n, n, 0.0);
            pt.converged = dampedNewtonSolve(
                fn, x, options.newtonTol, options.maxNewtonIter,
                options.jacobianStep, pt.residualNorm, J);
            pt.state = x;
            pt.eigenvalues = DenseLinAlg::francisQrEigen(J);
            double maxReal = -std::numeric_limits<double>::infinity();
            for (const auto& lam : pt.eigenvalues) maxReal = std::max(maxReal, lam.real());
            pt.maxRealEigenvalue = pt.eigenvalues.empty() ? 0.0 : maxReal;
            pt.isStable = pt.converged && (pt.maxRealEigenvalue < -options.stabilityTol);
            pts.push_back(std::move(pt));
        }
        return pts;
    };

    res.forwardBranch = runSweep(true);
    detectBranchBifurcations(
        res.forwardBranch, "forward", options, res.bifurcations, res.hasHopf, res.hasSaddleNode);
    if (options.bidirectional) {
        res.backwardBranch = runSweep(false);
        detectBranchBifurcations(
            res.backwardBranch, "backward", options, res.bifurcations, res.hasHopf, res.hasSaddleNode);
        detectHysteresis(res.forwardBranch, res.backwardBranch, options, res);
    }
    return res;
}

std::string BifurcationResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"parameterName\": \"" << io::escapeJsonString(parameterName) << "\",\n";
    oss << "  \"hasBistability\": " << (hasBistability ? "true" : "false") << ",\n";
    oss << "  \"hasHopf\": " << (hasHopf ? "true" : "false") << ",\n";
    oss << "  \"hasSaddleNode\": " << (hasSaddleNode ? "true" : "false") << ",\n";
    oss << "  \"forwardCount\": " << forwardBranch.size() << ",\n";
    oss << "  \"backwardCount\": " << backwardBranch.size() << ",\n";
    oss << "  \"bifurcations\": [\n";
    for (std::size_t i = 0; i < bifurcations.size(); ++i) {
        const auto& b = bifurcations[i];
        oss << "    {\"type\": \"" << io::escapeJsonString(b.type) << "\""
            << ", \"branch\": \"" << io::escapeJsonString(b.branch) << "\""
            << ", \"paramValue\": " << io::formatJsonDouble(b.paramValue)
            << ", \"frequency\": " << io::formatJsonDouble(b.frequency) << "}";
        if (i + 1 < bifurcations.size()) oss << ",";
        oss << "\n";
    }
    oss << "  ]\n";
    oss << "}\n";
    return oss.str();
}

StiffnessResult BifurcationAnalyzer::analyzeStiffness(
    const ast::Model& model,
    const engine::GeneratedNetwork& network,
    const StiffnessOptions& options) {
    StiffnessResult res;
    const std::size_t nS = network.species.size();
    res.fullDim = nS;

    std::vector<double> yEval(nS, 0.0);
    if (!options.state.empty()) {
        if (options.state.size() != nS) {
            throw std::runtime_error("analyzeStiffness: state length does not match species count");
        }
        yEval = options.state;
    } else {
        for (std::size_t i = 0; i < nS; ++i) {
            yEval[i] = network.species.get(i).getAmount();
        }
        if (options.evaluateAtSteadyState && nS > 0) {
            engine::GeneratedNetwork netCopy = network;
            netCopy.resetSimulationSession();
            engine::OdeIntegrator ssInteg(model, netCopy);
            engine::OdeOptions odeOpts;
            odeOpts.method = "cvode";
            odeOpts.tStart = 0.0;
            odeOpts.tEnd = options.steadyStateEnd;
            odeOpts.nSteps = 100;
            odeOpts.steadyState = true;
            odeOpts.steadyStateTol = 1e-8;
            const auto odeRes = ssInteg.integrate(odeOpts);
            if (!odeRes.concentrations.empty() && odeRes.concentrations.back().size() == nS) {
                yEval = odeRes.concentrations.back();
            }
        }
    }
    res.evaluatedState = yEval;

    engine::OdeIntegrator integ(model, network);
    const auto& compiledRxns = integ.getCompiledReactions();
    const auto& fixedSpecies = integ.getFixedSpecies();
    const std::size_t nR = compiledRxns.size();

    // Rate-constant dynamic range and functional-rate check
    const auto coeffs = integ.evaluateRateCoefficients(0.0, yEval.data());
    std::vector<double> nonzeroRates;
    nonzeroRates.reserve(coeffs.size());
    for (std::size_t r = 0; r < nR; ++r) {
        if (compiledRxns[r].isFunctional || compiledRxns[r].isTimeDependent ||
            compiledRxns[r].isRateRuleChannel) {
            res.hasFunctionalRates = true;
        }
        const double v = (r < coeffs.size()) ? std::abs(coeffs[r]) : 0.0;
        if (v > 0.0 && std::isfinite(v)) {
            nonzeroRates.push_back(v);
        }
    }
    if (!nonzeroRates.empty()) {
        const auto [minIt, maxIt] = std::minmax_element(nonzeroRates.begin(), nonzeroRates.end());
        res.minNonzeroRateConstant = *minIt;
        res.maxRateConstant = *maxIt;
        if (nonzeroRates.size() >= 2 && *minIt > 0.0) {
            res.rateDynamicRange = *maxIt / *minIt;
        }
    }

    // Build reduced Jacobian J_I = P_I * J_full * L on independent dynamic subspace
    DenseMatrix N(nS, nR, 0.0);
    for (std::size_t r = 0; r < nR; ++r) {
        for (const std::size_t ri : compiledRxns[r].reactantIndices) {
            if (ri < nS) N(ri, r) -= 1.0;
        }
        for (const std::size_t pi : compiledRxns[r].productIndices) {
            if (pi < nS) N(pi, r) += 1.0;
        }
    }
    const ConservedSubspaceResult sub =
        DenseLinAlg::conservedSubspace(N, fixedSpecies, options.conservationTol);
    res.reducedDim = sub.reducedDim;

    if (sub.reducedDim > 0) {
        const auto fullFn = [&](const std::vector<double>& y, std::vector<double>& f) {
            f.assign(nS, 0.0);
            integ.derivs(0.0, y.data(), f.data());
        };
        const DenseMatrix Jfull = finiteDiffJacobian(fullFn, yEval, options.jacobianStep);
        DenseMatrix J_I(sub.reducedDim, sub.reducedDim, 0.0);
        for (std::size_t i = 0; i < sub.reducedDim; ++i) {
            const std::size_t rowFull = sub.independentIndices[i];
            for (std::size_t j = 0; j < sub.reducedDim; ++j) {
                double s = 0.0;
                for (std::size_t c = 0; c < nS; ++c) {
                    s += Jfull(rowFull, c) * sub.L(c, j);
                }
                J_I(i, j) = s;
            }
        }
        res.eigenvalues = DenseLinAlg::francisQrEigen(J_I);

        double maxAbsReal = 0.0;
        double minNzAbsReal = std::numeric_limits<double>::infinity();
        std::size_t nzCount = 0;
        for (const auto& lam : res.eigenvalues) {
            const double ar = std::abs(lam.real());
            if (!std::isfinite(ar)) continue;
            maxAbsReal = std::max(maxAbsReal, ar);
            if (ar > options.nonzeroEigenTol) {
                minNzAbsReal = std::min(minNzAbsReal, ar);
                ++nzCount;
            }
        }
        res.maxAbsRealEigenvalue = maxAbsReal;
        if (nzCount > 0 && std::isfinite(minNzAbsReal)) {
            res.minNonzeroAbsRealEigenvalue = minNzAbsReal;
            res.stiffnessRatio = (nzCount >= 2 && minNzAbsReal > 0.0)
                ? (maxAbsReal / minNzAbsReal)
                : 1.0;
        }
    }

    const double effectiveRatio = std::max(res.stiffnessRatio, res.rateDynamicRange);
    if (effectiveRatio < 1e3) {
        res.category = "mild";
    } else if (effectiveRatio < 1e6) {
        res.category = "moderate";
        res.features.push_back("moderate_stiffness");
    } else if (effectiveRatio < 1e9) {
        res.category = "severe";
        res.features.push_back("severe_stiffness");
    } else {
        res.category = "extreme";
        res.features.push_back("extreme_stiffness");
    }
    res.isStiff = (res.category != "mild");
    if (nonzeroRates.size() < 2 && res.reducedDim < 2) {
        res.features.push_back("single_mode");
    }
    if (res.hasFunctionalRates) {
        res.features.push_back("functional_rates");
    }
    if (nS > 100) {
        res.features.push_back("large_system");
    }
    res.recommendedSolver = "cvode";
    return res;
}

std::string StiffnessResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"fullDim\": " << fullDim << ",\n";
    oss << "  \"reducedDim\": " << reducedDim << ",\n";
    oss << "  \"stiffnessRatio\": " << io::formatJsonDouble(stiffnessRatio) << ",\n";
    oss << "  \"maxAbsRealEigenvalue\": " << io::formatJsonDouble(maxAbsRealEigenvalue) << ",\n";
    oss << "  \"minNonzeroAbsRealEigenvalue\": " << io::formatJsonDouble(minNonzeroAbsRealEigenvalue) << ",\n";
    oss << "  \"rateDynamicRange\": " << io::formatJsonDouble(rateDynamicRange) << ",\n";
    oss << "  \"maxRateConstant\": " << io::formatJsonDouble(maxRateConstant) << ",\n";
    oss << "  \"minNonzeroRateConstant\": " << io::formatJsonDouble(minNonzeroRateConstant) << ",\n";
    oss << "  \"category\": \"" << io::escapeJsonString(category) << "\",\n";
    oss << "  \"recommendedSolver\": \"" << io::escapeJsonString(recommendedSolver) << "\",\n";
    oss << "  \"isStiff\": " << (isStiff ? "true" : "false") << ",\n";
    oss << "  \"hasFunctionalRates\": " << (hasFunctionalRates ? "true" : "false") << ",\n";
    oss << "  \"features\": [";
    for (std::size_t i = 0; i < features.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << "\"" << io::escapeJsonString(features[i]) << "\"";
    }
    oss << "],\n";
    oss << "  \"eigenvalues\": [";
    for (std::size_t i = 0; i < eigenvalues.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << "{\"real\": " << io::formatJsonDouble(eigenvalues[i].real())
            << ", \"imag\": " << io::formatJsonDouble(eigenvalues[i].imag()) << "}";
    }
    oss << "]\n";
    oss << "}\n";
    return oss.str();
}

} // namespace bng::analysis
