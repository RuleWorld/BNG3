#include "analysis/NcaAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "io/JsonUtils.hpp"

namespace bng::analysis {

namespace {

// Avoid cancellation near equality and overflow for widely separated samples.
double logDecline(double high, double low) {
    return low >= 0.5 * high ? std::log1p((high - low) / low)
                             : std::log(high) - std::log(low);
}

} // namespace

NcaResult NcaAnalyzer::analyze(
    const std::vector<double>& times,
    const std::vector<double>& concs,
    const NcaOptions& options) {
    if (times.size() != concs.size() || times.size() < 2) {
        throw std::runtime_error("NcaAnalyzer: requires >= 2 matching time/concentration points");
    }

    const std::size_t n = times.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(times[i]) || !std::isfinite(concs[i]) || concs[i] < 0.0) {
            throw std::runtime_error("NcaAnalyzer: expected finite times and finite nonnegative concentrations");
        }
        if (i > 0 && times[i] < times[i - 1]) {
            throw std::runtime_error("NcaAnalyzer: times must be non-decreasing");
        }
    }

    NcaResult res;
    res.cmax = concs[0];
    res.tmax = times[0];
    res.cmin = concs[0];
    std::size_t peakIdx = 0;

    for (std::size_t i = 0; i < n; ++i) {
        if (concs[i] > res.cmax) {
            res.cmax = concs[i];
            res.tmax = times[i];
            peakIdx = i;
        }
        if (concs[i] < res.cmin) {
            res.cmin = concs[i];
        }
    }

    std::size_t lastPositiveIdx = n - 1;
    while (lastPositiveIdx > 0 && concs[lastPositiveIdx] <= 0.0) {
        --lastPositiveIdx;
    }
    res.cLast = concs[lastPositiveIdx];
    res.tLast = times[lastPositiveIdx];

    // AUC_0_last & AUMC_0_last
    for (std::size_t i = 1; i <= lastPositiveIdx; ++i) {
        const double dt = times[i] - times[i - 1];
        if (dt <= 0.0) continue;
        const double c1 = concs[i - 1];
        const double c2 = concs[i];
        const double t1 = times[i - 1];
        const double t2 = times[i];
        if (options.linearUpLogDown && c2 > 0.0 && c2 < c1) {
            // C(t1 + u*dt) = c1 exp(-x*u). Integrate C and u*C on [0,1].
            const double x = logDecline(c1, c2);
            const double mean = (c1 - c2) / x;
            // (mean - c2) / x loses precision for nearly equal concentrations.
            const double moment = x < 1e-3
                ? c1 * (0.5 + x * (-1.0 / 3.0 + x * (0.125 - x / 30.0)))
                : (mean - c2) / x;
            res.auc0Last += dt * mean;
            res.aumc0Last += dt * (t1 * mean + dt * moment);
        } else {
            res.auc0Last += 0.5 * (c1 + c2) * dt;
            res.aumc0Last += 0.5 * (t1 * c1 + t2 * c2) * dt;
        }
    }

    // Time above MIC via linear crossing interpolation
    if (options.mic > 0.0) {
        for (std::size_t i = 1; i < n; ++i) {
            const double dt = times[i] - times[i - 1];
            const double c1 = concs[i - 1];
            const double c2 = concs[i];
            if (c1 >= options.mic && c2 >= options.mic) {
                res.timeAboveMic += dt;
            } else if (c1 > options.mic && c2 < options.mic) {
                res.timeAboveMic += dt * (c1 - options.mic) / (c1 - c2);
            } else if (c1 < options.mic && c2 > options.mic) {
                res.timeAboveMic += dt * (c2 - options.mic) / (c2 - c1);
            }
        }
    }

    // Terminal slope lambda_z: maximize adjusted R^2 over trailing points after peak
    const std::size_t minPts = std::max<std::size_t>(3, options.minTerminalPoints);
    double bestAdjR2 = -std::numeric_limits<double>::infinity();
    for (std::size_t k = minPts; k <= lastPositiveIdx + 1 - peakIdx; ++k) {
        const std::size_t startIdx = lastPositiveIdx + 1 - k;
        double sumT = 0.0, sumY = 0.0;
        bool valid = true;
        for (std::size_t i = startIdx; i <= lastPositiveIdx; ++i) {
            if (concs[i] <= 0.0) {
                valid = false;
                break;
            }
            sumT += times[i];
            sumY += std::log(concs[i]);
        }
        if (!valid) continue;
        const double meanT = sumT / static_cast<double>(k);
        const double meanY = sumY / static_cast<double>(k);
        double sxx = 0.0, sxy = 0.0, syy = 0.0;
        for (std::size_t i = startIdx; i <= lastPositiveIdx; ++i) {
            const double dt = times[i] - meanT;
            const double dy = std::log(concs[i]) - meanY;
            sxx += dt * dt;
            sxy += dt * dy;
            syy += dy * dy;
        }
        if (sxx <= 1e-30) continue;
        const double slope = sxy / sxx;
        if (slope >= 0.0) continue; // not decaying
        const double r2 = (syy > 1e-30) ? ((sxy * sxy) / (sxx * syy)) : 1.0;
        const double adjR2 = 1.0 - (1.0 - r2) * static_cast<double>(k - 1) / static_cast<double>(k - 2);
        if (adjR2 > bestAdjR2 + 1e-6 || (std::abs(adjR2 - bestAdjR2) <= 1e-6 && k > res.terminalPointsUsed)) {
            bestAdjR2 = adjR2;
            res.lambdaZ = -slope;
            res.lambdaZR2 = r2;
            res.terminalPointsUsed = k;
            res.terminalPhaseValid = true;
        }
    }

    // Fallback to 2 trailing positive points if fewer than 3 trailing declining points exist
    if (!res.terminalPhaseValid && lastPositiveIdx >= 1 &&
        concs[lastPositiveIdx] > 0.0 && concs[lastPositiveIdx - 1] > concs[lastPositiveIdx]) {
        const double dt = times[lastPositiveIdx] - times[lastPositiveIdx - 1];
        if (dt > 0.0) {
            res.lambdaZ = logDecline(concs[lastPositiveIdx - 1], concs[lastPositiveIdx]) / dt;
            res.lambdaZR2 = 1.0;
            res.terminalPointsUsed = 2;
            res.terminalPhaseValid = true;
        }
    }

    if (res.terminalPhaseValid && res.lambdaZ > 0.0) {
        res.tHalf = std::log(2.0) / res.lambdaZ;
        res.auc0Inf = res.auc0Last + res.cLast / res.lambdaZ;
        res.aucExtrapolatedPct = (res.auc0Inf > 0.0)
            ? 100.0 * (res.auc0Inf - res.auc0Last) / res.auc0Inf
            : 0.0;
        res.aumc0Inf = res.aumc0Last +
                        (res.tLast * res.cLast) / res.lambdaZ +
                        res.cLast / (res.lambdaZ * res.lambdaZ);
        res.mrt = (res.auc0Inf > 0.0) ? (res.aumc0Inf / res.auc0Inf) : 0.0;
        if (options.dose > 0.0 && res.auc0Inf > 0.0) {
            res.clF = options.dose / res.auc0Inf;
            res.vzF = res.clF / res.lambdaZ;
            res.vss = res.clF * res.mrt;
        }
        if (options.intervalTau > 0.0) {
            const double denom = -std::expm1(-res.lambdaZ * options.intervalTau);
            if (denom > 0.0) res.accumulationRatio = 1.0 / denom;
        }
    } else {
        res.auc0Inf = res.auc0Last;
        res.aumc0Inf = res.aumc0Last;
        res.mrt = (res.auc0Last > 0.0) ? (res.aumc0Last / res.auc0Last) : 0.0;
    }

    return res;
}

std::string NcaResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"cmax\": " << io::formatJsonDouble(cmax) << ",\n";
    oss << "  \"tmax\": " << io::formatJsonDouble(tmax) << ",\n";
    oss << "  \"auc0Last\": " << io::formatJsonDouble(auc0Last) << ",\n";
    oss << "  \"auc0Inf\": " << io::formatJsonDouble(auc0Inf) << ",\n";
    oss << "  \"lambdaZ\": " << io::formatJsonDouble(lambdaZ) << ",\n";
    oss << "  \"tHalf\": " << io::formatJsonDouble(tHalf) << ",\n";
    oss << "  \"mrt\": " << io::formatJsonDouble(mrt) << ",\n";
    oss << "  \"clF\": " << io::formatJsonDouble(clF) << ",\n";
    oss << "  \"vzF\": " << io::formatJsonDouble(vzF) << ",\n";
    oss << "  \"vss\": " << io::formatJsonDouble(vss) << ",\n";
    oss << "  \"timeAboveMic\": " << io::formatJsonDouble(timeAboveMic) << ",\n";
    oss << "  \"terminalPhaseValid\": " << (terminalPhaseValid ? "true" : "false") << "\n";
    oss << "}\n";
    return oss.str();
}

} // namespace bng::analysis
