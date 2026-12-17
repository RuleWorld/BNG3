#pragma once

#include <complex>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "analysis/DenseLinAlg.hpp"
#include "ast/Model.hpp"
#include "engine/NetworkGenerator.hpp"

namespace bng::analysis {

struct BifurcationOptions {
    std::string parameterName;
    double paramMin = 0.0;
    double paramMax = 1.0;
    std::size_t numSteps = 50;
    bool bidirectional = true; // forward (min->max) and backward (max->min) sweeps
    double steadyStateEnd = 200.0;
    double newtonTol = 1e-8;
    int maxNewtonIter = 40;
    double jacobianStep = 1e-6;
    double conservationTol = 1e-10;
    double stabilityTol = 1e-7;
    double hopfImagTol = 1e-4;
    double hysteresisJumpTol = 1e-3;
};

struct ContinuationPoint {
    double paramValue = 0.0;
    std::vector<double> state;
    std::vector<std::complex<double>> eigenvalues;
    double maxRealEigenvalue = 0.0;
    double residualNorm = 0.0;
    bool converged = false;
    bool isStable = false;
};

struct BifurcationEvent {
    std::string type; // "SADDLE_NODE", "HOPF", "HYSTERESIS"
    std::string branch; // "forward" or "backward"
    double paramValue = 0.0;
    double frequency = 0.0; // |Im(lambda)| for Hopf
    std::size_t pointIndex = 0;
};

struct BifurcationResult {
    std::string parameterName;
    std::vector<std::string> speciesNames;
    std::vector<ContinuationPoint> forwardBranch;
    std::vector<ContinuationPoint> backwardBranch;
    std::vector<BifurcationEvent> bifurcations;
    bool hasBistability = false;
    bool hasHopf = false;
    bool hasSaddleNode = false;

    std::string toJSON() const;
};

struct StiffnessOptions {
    bool evaluateAtSteadyState = false;
    double steadyStateEnd = 200.0;
    double jacobianStep = 1e-6;
    double conservationTol = 1e-10;
    double nonzeroEigenTol = 1e-12;
    std::vector<double> state;
};

struct StiffnessResult {
    std::size_t fullDim = 0;
    std::size_t reducedDim = 0;
    std::vector<double> evaluatedState;
    std::vector<std::complex<double>> eigenvalues;
    double maxAbsRealEigenvalue = 0.0;
    double minNonzeroAbsRealEigenvalue = 0.0;
    double stiffnessRatio = 1.0;
    double maxRateConstant = 0.0;
    double minNonzeroRateConstant = 0.0;
    double rateDynamicRange = 1.0;
    std::string category = "mild";
    std::string recommendedSolver = "cvode";
    bool isStiff = false;
    bool hasFunctionalRates = false;
    std::vector<std::string> features;

    std::string toJSON() const;
};

class BifurcationAnalyzer {
public:
    static BifurcationResult analyze(
        ast::Model& model,
        const engine::GeneratedNetwork& network,
        const BifurcationOptions& options);

    static StiffnessResult analyzeStiffness(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        const StiffnessOptions& options = {});

    // Generic reduced-ODE bifurcation sweep (useful for exact analytic normal forms & testing)
    using RhsFn = std::function<void(double param, const std::vector<double>& y, std::vector<double>& dydt)>;
    static BifurcationResult analyzeCustomRhs(
        const RhsFn& rhs,
        const std::vector<double>& initialState,
        const std::vector<std::string>& stateNames,
        const BifurcationOptions& options);
};

} // namespace bng::analysis
