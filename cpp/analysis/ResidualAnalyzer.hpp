#pragma once

#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace bng::analysis {

struct ExperimentalTimePoint {
    double time = 0.0;
    std::map<std::string, double> observables;
};

struct ObservableResidualStatistics {
    double sse = 0.0;
    double mse = 0.0;
    double rmse = 0.0;
    double rSquared = 0.0;
};

struct ObservableResidualResult {
    std::string observable;
    std::vector<double> times;
    std::vector<double> observed;
    std::vector<double> simulated;
    std::vector<double> residuals;
    ObservableResidualStatistics statistics;
};

struct OverallResidualSummary {
    double sse = 0.0;
    double rmse = 0.0;
    std::size_t nPoints = 0;
};

struct ResidualDiagnostics {
    double residualMean = 0.0;
    double residualStd = 0.0;
    double skewness = 0.0;
    std::string normalityHint;
};

struct ResidualAnalysisResult {
    std::vector<std::string> observableOrder;
    std::map<std::string, ObservableResidualResult> byObservable;
    OverallResidualSummary overall;
    ResidualDiagnostics diagnostics;
    std::string interpretation;

    std::string toJSON() const;
};

class ResidualAnalyzer {
public:
    // Linearly interpolate simulated observable values directly over simTimes
    // (supporting non-uniform sample_times) and compute residual statistics,
    // distribution diagnostics, and qualitative fit interpretation.
    static ResidualAnalysisResult analyze(
        const std::vector<double>& simTimes,
        const std::map<std::string, std::vector<double>>& simObservables,
        const std::vector<ExperimentalTimePoint>& experimentalData);

    // Piecewise-linear interpolation over non-decreasing time grid with
    // endpoint clamping.
    static double interpolateLinear(
        const std::vector<double>& times,
        const std::vector<double>& values,
        double queryTime);
};

} // namespace bng::analysis
