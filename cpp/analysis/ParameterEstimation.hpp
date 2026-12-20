#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <vector>

#include "analysis/DenseLinAlg.hpp"
#include "ast/Model.hpp"
#include "engine/NetworkGenerator.hpp"
#include "engine/OdeIntegrator.hpp"

namespace bng::analysis {

using ObjectiveFn = std::function<double(const std::vector<double>&)>;

struct OptimizationResult {
    std::vector<double> bestParams;
    double bestCost = 0.0;
    std::size_t evaluations = 0;
    bool converged = false;
    std::string toJSON() const;
};

struct NelderMeadOptions {
    std::size_t maxEvaluations = 2000;
    double paramTol = 1e-7;
    double costTol = 1e-9;
    double initialStepFraction = 0.1;
};

struct LevenbergMarquardtOptions {
    std::size_t maxIterations = 100;
    double initialLambda = 1e-3;
    double lambdaUp = 10.0;
    double lambdaDown = 0.25;
    double paramTol = 1e-7;
    double costTol = 1e-9;
    double finiteDiffStep = 1e-5;
    double l1Reg = 0.0;
    double l2Reg = 0.0;
};

struct MultiStartOptions {
    std::size_t numStarts = 8;
    std::string method = "nelder_mead"; // "nelder_mead" or "levenberg_marquardt"
    bool logSpace = false;
    double l1Reg = 0.0;
    double l2Reg = 0.0;
    std::uint64_t seed = 42;
    NelderMeadOptions nelderMead;
    LevenbergMarquardtOptions lm;
};

struct DifferentialEvolutionOptions {
    std::size_t populationSize = 30;
    std::size_t maxGenerations = 120;
    double mutationFactor = 0.8;   // F
    double crossoverProb = 0.9;    // CR
    double costTol = 1e-9;
    std::uint64_t seed = 42;
};

struct ProfileLikelihoodOptions {
    std::size_t numGridPoints = 15;
    double confidenceLevel = 0.95;
    NelderMeadOptions innerOptimizer;
};

struct ParameterProfile {
    std::string name;
    double mleValue = 0.0;
    double ciLow = 0.0;
    double ciHigh = 0.0;
    bool leftBounded = false;
    bool rightBounded = false;
    std::string identifiability; // "IDENTIFIABLE", "PRACTICALLY_UNIDENTIFIABLE", "STRUCTURALLY_UNIDENTIFIABLE"
    std::vector<double> gridValues;
    std::vector<double> profileChi2;
};

struct ProfileLikelihoodResult {
    double bestChi2 = 0.0;
    double chi2Threshold = 0.0;
    std::vector<ParameterProfile> profiles;
    std::string toJSON() const;
};

struct AbcSmcOptions {
    std::size_t numParticles = 200;
    std::size_t maxPopulations = 6;
    std::size_t maxEvaluationsPerPop = 10000;
    double targetEpsilon = 1e-2;
    double quantileDecay = 0.5;
    std::uint64_t seed = 42;
};

struct AbcSmcResult {
    std::vector<std::vector<double>> particles; // [particle][param]
    std::vector<double> weights;
    std::vector<double> distances;
    std::vector<double> posteriorMean;
    std::vector<double> posteriorStd;
    std::vector<double> q025;
    std::vector<double> q50;
    std::vector<double> q975;
    std::vector<double> epsilonSchedule;
    std::vector<double> essSchedule;
    std::size_t totalEvaluations = 0;
    std::string toJSON() const;
};

struct PosteriorPredictiveOptions {
    std::size_t nSamples = 200;
    double tEnd = 100.0;
    std::size_t nSteps = 100;
    std::vector<double> credibleLevels = {0.5, 0.9, 0.95};
    std::string method = "ode"; // "ode" or "ssa"
    std::size_t ssaReplicates = 1;
    std::vector<std::string> observables; // empty => all observables
    std::uint64_t seed = 12345;
    bool keepTrajectories = false;
};

struct PredictionBand {
    double level = 0.95;
    std::vector<double> lower;
    std::vector<double> upper;
};

struct ObservablePrediction {
    std::vector<double> mean;
    std::vector<double> median;
    std::vector<PredictionBand> bands;
    std::vector<std::vector<double>> trajectories;
};

struct PosteriorPredictiveResult {
    std::vector<double> times;
    std::vector<std::string> observableOrder;
    std::map<std::string, ObservablePrediction> observables;
    std::size_t nSuccessful = 0;
    std::size_t nFailed = 0;
    bool keepTrajectories = false;
    std::string toJSON() const;
};

struct SobolOptions {
    std::size_t baseSamples = 512; // N (total evals = N * (k + 2))
    std::size_t numBootstrap = 200;
    double confidenceLevel = 0.95;
    std::uint64_t seed = 42;
};

struct SobolResult {
    std::vector<std::string> parameterNames;
    std::vector<double> s1;
    std::vector<double> sT;
    std::vector<double> s1ConfLow;
    std::vector<double> s1ConfHigh;
    std::vector<double> sTConfLow;
    std::vector<double> sTConfHigh;
    double outputMean = 0.0;
    double outputVariance = 0.0;
    std::size_t totalEvaluations = 0;
    std::string toJSON() const;
};

struct FiringEvent {
    double time = 0.0;
    std::size_t ruleIndex = 0;
};

struct TemporalInfoOptions {
    std::size_t numTimeBins = 64;
    std::size_t stateQuantizationLevels = 3; // e.g., 0 / low / high
    std::size_t lagSteps = 1;
};

struct TemporalInfoResult {
    std::size_t numChannels = 0;
    std::size_t numBins = 0;
    std::vector<std::string> channelNames;
    DenseMatrix mutualInformationBits; // numChannels x numChannels
    DenseMatrix transferEntropyBits;   // TE(row -> col)
    DenseMatrix phaseLockingValue;     // PLV via discrete Hilbert analytic phase [0, 1]
    std::string toJSON() const;
};

class ParameterEstimation {
public:
    static ObjectiveFn makeBnglSseObjective(
        ast::Model& model,
        const engine::GeneratedNetwork& network,
        const std::vector<std::string>& paramNames,
        const std::vector<std::string>& observableNames,
        const std::vector<double>& timePoints,
        const DenseMatrix& observedValues); // timePoints.size() x observableNames.size()

    static OptimizationResult nelderMead(
        const ObjectiveFn& fn,
        const std::vector<double>& initialGuess,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const NelderMeadOptions& options = {});

    static OptimizationResult differentialEvolution(
        const ObjectiveFn& fn,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const DifferentialEvolutionOptions& options = {});

    // Bounded Levenberg-Marquardt nonlinear least-squares (residual vector r(theta))
    using ResidualFn = std::function<std::vector<double>(const std::vector<double>&)>;
    static OptimizationResult levenbergMarquardt(
        const ResidualFn& residualFn,
        const std::vector<double>& initialGuess,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const LevenbergMarquardtOptions& options = {});

    // Deterministic seeded multi-start optimization with optional L1/L2 regularization & log-space
    static OptimizationResult multiStartOptimize(
        const ObjectiveFn& fn,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const MultiStartOptions& options = {});

    // Native BNGL Sobol global sensitivity reusing one compiled model & network across all samples
    static SobolResult sobolAnalyzeBngl(
        ast::Model& model,
        const engine::GeneratedNetwork& network,
        const std::vector<std::string>& paramNames,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const std::string& observableName,
        double evalTime,
        const SobolOptions& options = {});

    static ProfileLikelihoodResult profileLikelihood(
        const ObjectiveFn& chi2Fn,
        const std::vector<double>& mleParams,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const std::vector<std::string>& paramNames = {},
        const ProfileLikelihoodOptions& options = {});

    // distanceFn returns distance rho(sim(theta), data) >= 0; prior uniform on [lb, ub]
    static AbcSmcResult abcSmc(
        const ObjectiveFn& distanceFn,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const AbcSmcOptions& options = {});

    // Kitagawa systematic resampling of nSamples indices from non-negative particle weights
    static std::vector<std::size_t> systematicResample(
        const std::vector<double>& weights,
        std::size_t nSamples,
        std::uint64_t seed = 12345);

    // Forward posterior predictive simulation from weighted ABC-SMC particles
    static PosteriorPredictiveResult posteriorPredictive(
        ast::Model& model,
        const engine::GeneratedNetwork& network,
        const std::vector<std::string>& paramNames,
        const std::vector<std::vector<double>>& particles,
        const std::vector<double>& weights,
        const PosteriorPredictiveOptions& options = {});

    // Saltelli sample generator: rows = N * (k + 2), cols = k
    static DenseMatrix sobolSample(
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        std::size_t baseSamples,
        std::uint64_t seed = 42);

    // Jansen (1999) Sobol S1 / ST with bootstrap confidence intervals
    static SobolResult sobolAnalyze(
        const std::function<double(const std::vector<double>&)>& modelScalarFn,
        const std::vector<double>& lowerBounds,
        const std::vector<double>& upperBounds,
        const std::vector<std::string>& paramNames = {},
        const SobolOptions& options = {});

    static TemporalInfoResult analyzeFiringLog(
        const std::vector<FiringEvent>& events,
        const std::vector<std::string>& channelNames,
        double tStart,
        double tEnd,
        const TemporalInfoOptions& options = {});

    static TemporalInfoResult analyzeTimeSeriesMatrix(
        const DenseMatrix& series, // timeBins x channels
        const std::vector<std::string>& channelNames = {},
        const TemporalInfoOptions& options = {});
};

} // namespace bng::analysis
