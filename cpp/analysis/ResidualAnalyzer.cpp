#include "analysis/ResidualAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

#include "io/JsonUtils.hpp"

namespace bng::analysis {

namespace {

void appendDoubleArray(std::ostringstream& oss, const std::vector<double>& vals) {
    oss << "[";
    for (std::size_t i = 0; i < vals.size(); ++i) {
        if (i > 0) oss << ",";
        oss << bng::io::formatJsonDouble(vals[i]);
    }
    oss << "]";
}

} // namespace

double ResidualAnalyzer::interpolateLinear(
    const std::vector<double>& times,
    const std::vector<double>& values,
    double queryTime) {
    if (times.empty() || times.size() != values.size()) {
        throw std::invalid_argument(
            "ResidualAnalyzer::interpolateLinear requires non-empty equal-length times and values");
    }
    if (times.size() == 1 || queryTime <= times.front()) {
        return values.front();
    }
    if (queryTime >= times.back()) {
        return values.back();
    }

    const auto it = std::upper_bound(times.begin(), times.end(), queryTime);
    const std::size_t hi = static_cast<std::size_t>(std::distance(times.begin(), it));
    const std::size_t lo = hi - 1;
    const double t1 = times[lo];
    const double t2 = times[hi];
    if (t2 <= t1) {
        return values[lo];
    }
    const double frac = (queryTime - t1) / (t2 - t1);
    return values[lo] + frac * (values[hi] - values[lo]);
}

ResidualAnalysisResult ResidualAnalyzer::analyze(
    const std::vector<double>& simTimes,
    const std::map<std::string, std::vector<double>>& simObservables,
    const std::vector<ExperimentalTimePoint>& experimentalData) {
    if (simTimes.empty()) {
        throw std::invalid_argument("ResidualAnalyzer: simulation time array is empty");
    }
    if (experimentalData.empty()) {
        throw std::invalid_argument("ResidualAnalyzer: experimentalData is empty");
    }

    // Build sorted index order if simulation times are not already non-decreasing.
    std::vector<double> sortedTimes = simTimes;
    std::vector<std::size_t> order;
    const bool alreadySorted = std::is_sorted(simTimes.begin(), simTimes.end());
    if (!alreadySorted) {
        order.resize(simTimes.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return simTimes[a] < simTimes[b];
        });
        for (std::size_t i = 0; i < order.size(); ++i) {
            sortedTimes[i] = simTimes[order[i]];
        }
    }

    // Collect distinct observable names in first-seen order across experimentalData.
    ResidualAnalysisResult result;
    std::unordered_set<std::string> seenObs;
    for (const auto& pt : experimentalData) {
        for (const auto& [obsName, _] : pt.observables) {
            if (seenObs.insert(obsName).second) {
                result.observableOrder.push_back(obsName);
            }
        }
    }
    if (result.observableOrder.empty()) {
        throw std::invalid_argument(
            "ResidualAnalyzer: experimentalData contains no observable values");
    }

    std::vector<double> allResiduals;
    std::vector<double> allObserved;

    for (const auto& obsName : result.observableOrder) {
        const auto simIt = simObservables.find(obsName);
        if (simIt == simObservables.end()) {
            throw std::invalid_argument(
                "ResidualAnalyzer: observable '" + obsName + "' not found in simulation trajectory");
        }
        const auto& rawSeries = simIt->second;
        if (rawSeries.size() != simTimes.size()) {
            throw std::invalid_argument(
                "ResidualAnalyzer: simulation series length mismatch for observable '" + obsName + "'");
        }

        std::vector<double> sortedSeries;
        const std::vector<double>* seriesPtr = &rawSeries;
        if (!alreadySorted) {
            sortedSeries.resize(order.size());
            for (std::size_t i = 0; i < order.size(); ++i) {
                sortedSeries[i] = rawSeries[order[i]];
            }
            seriesPtr = &sortedSeries;
        }

        ObservableResidualResult obsRes;
        obsRes.observable = obsName;

        for (const auto& pt : experimentalData) {
            const auto obsIt = pt.observables.find(obsName);
            if (obsIt == pt.observables.end()) {
                continue;
            }
            const double obsVal = obsIt->second;
            const double simVal = interpolateLinear(sortedTimes, *seriesPtr, pt.time);
            const double resid = obsVal - simVal;

            obsRes.times.push_back(pt.time);
            obsRes.observed.push_back(obsVal);
            obsRes.simulated.push_back(simVal);
            obsRes.residuals.push_back(resid);

            allObserved.push_back(obsVal);
            allResiduals.push_back(resid);
        }

        const std::size_t n = obsRes.residuals.size();
        if (n > 0) {
            double sse = 0.0;
            for (double r : obsRes.residuals) {
                sse += r * r;
            }
            const double mse = sse / static_cast<double>(n);
            const double rmse = std::sqrt(mse);

            const double meanObs =
                std::accumulate(obsRes.observed.begin(), obsRes.observed.end(), 0.0) /
                static_cast<double>(n);
            double ssTot = 0.0;
            for (double v : obsRes.observed) {
                const double d = v - meanObs;
                ssTot += d * d;
            }
            const double rSquared = (ssTot > 0.0) ? (1.0 - sse / ssTot) : 0.0;

            obsRes.statistics.sse = sse;
            obsRes.statistics.mse = mse;
            obsRes.statistics.rmse = rmse;
            obsRes.statistics.rSquared = rSquared;
        }

        result.byObservable.emplace(obsName, std::move(obsRes));
    }

    const std::size_t nPoints = allResiduals.size();
    double overallSse = 0.0;
    for (double r : allResiduals) {
        overallSse += r * r;
    }
    const double overallRmse =
        (nPoints > 0) ? std::sqrt(overallSse / static_cast<double>(nPoints)) : 0.0;

    result.overall.sse = overallSse;
    result.overall.rmse = overallRmse;
    result.overall.nPoints = nPoints;

    double mean = 0.0;
    double stdDev = 0.0;
    double skewness = 0.0;
    if (nPoints > 0) {
        mean = std::accumulate(allResiduals.begin(), allResiduals.end(), 0.0) /
               static_cast<double>(nPoints);
        double varSum = 0.0;
        for (double r : allResiduals) {
            const double d = r - mean;
            varSum += d * d;
        }
        stdDev = std::sqrt(varSum / static_cast<double>(nPoints));
        if (stdDev > 0.0) {
            double m3 = 0.0;
            for (double r : allResiduals) {
                const double z = (r - mean) / stdDev;
                m3 += z * z * z;
            }
            skewness = m3 / static_cast<double>(nPoints);
        }
    }

    result.diagnostics.residualMean = mean;
    result.diagnostics.residualStd = stdDev;
    result.diagnostics.skewness = skewness;
    if (std::abs(skewness) < 0.5) {
        result.diagnostics.normalityHint = "Residuals appear approximately symmetric";
    } else if (std::abs(skewness) > 1.0) {
        result.diagnostics.normalityHint =
            "Residuals are highly skewed - consider model structure issues";
    } else {
        result.diagnostics.normalityHint = "Residuals show moderate asymmetry";
    }

    double peakObs = 0.0;
    for (double v : allObserved) {
        peakObs = std::max(peakObs, std::abs(v));
    }

    if (peakObs == 0.0) {
        result.interpretation = (overallRmse == 0.0)
            ? "Good fit - model captures experimental data well"
            : "Poor fit - model may be missing key mechanisms or have structural issues";
    } else if (overallRmse < 0.1 * peakObs) {
        result.interpretation = "Good fit - model captures experimental data well";
    } else if (overallRmse < 0.5 * peakObs) {
        result.interpretation = "Moderate fit - some model mismatch observed";
    } else {
        result.interpretation =
            "Poor fit - model may be missing key mechanisms or have structural issues";
    }

    return result;
}

std::string ResidualAnalysisResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\"by_observable\":{";
    for (std::size_t i = 0; i < observableOrder.size(); ++i) {
        const auto& name = observableOrder[i];
        const auto it = byObservable.find(name);
        if (it == byObservable.end()) continue;
        if (i > 0) oss << ",";
        const auto& entry = it->second;
        oss << "\"" << bng::io::escapeJsonString(name) << "\":{";
        oss << "\"times\":";
        appendDoubleArray(oss, entry.times);
        oss << ",\"observed\":";
        appendDoubleArray(oss, entry.observed);
        oss << ",\"simulated\":";
        appendDoubleArray(oss, entry.simulated);
        oss << ",\"residuals\":";
        appendDoubleArray(oss, entry.residuals);
        oss << ",\"statistics\":{"
            << "\"sse\":" << bng::io::formatJsonDouble(entry.statistics.sse)
            << ",\"mse\":" << bng::io::formatJsonDouble(entry.statistics.mse)
            << ",\"rmse\":" << bng::io::formatJsonDouble(entry.statistics.rmse)
            << ",\"r_squared\":" << bng::io::formatJsonDouble(entry.statistics.rSquared)
            << "}}";
    }
    oss << "},\"overall\":{"
        << "\"sse\":" << bng::io::formatJsonDouble(overall.sse)
        << ",\"rmse\":" << bng::io::formatJsonDouble(overall.rmse)
        << ",\"n_points\":" << overall.nPoints
        << "},\"diagnostics\":{"
        << "\"residual_mean\":" << bng::io::formatJsonDouble(diagnostics.residualMean)
        << ",\"residual_std\":" << bng::io::formatJsonDouble(diagnostics.residualStd)
        << ",\"skewness\":" << bng::io::formatJsonDouble(diagnostics.skewness)
        << ",\"normality_hint\":\"" << bng::io::escapeJsonString(diagnostics.normalityHint) << "\""
        << "},\"interpretation\":\"" << bng::io::escapeJsonString(interpretation) << "\"}";
    return oss.str();
}

} // namespace bng::analysis
