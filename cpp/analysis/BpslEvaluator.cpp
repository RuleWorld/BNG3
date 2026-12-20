#include "analysis/BpslEvaluator.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

#include "io/JsonUtils.hpp"

namespace bng::analysis {

namespace {

std::vector<std::string> splitWhitespace(const std::string& line) {
    std::istringstream iss(line);
    std::vector<std::string> tokens;
    std::string tok;
    while (iss >> tok) tokens.push_back(tok);
    return tokens;
}

int findPeakIndex(const std::vector<double>& vals) {
    if (vals.empty()) return -1;
    int best = 0;
    for (std::size_t i = 1; i < vals.size(); ++i) {
        if (vals[i] > vals[static_cast<std::size_t>(best)]) {
            best = static_cast<int>(i);
        }
    }
    return best;
}

std::vector<std::size_t> findLocalPeakIndices(const std::vector<double>& vals) {
    std::vector<std::size_t> peaks;
    for (std::size_t i = 1; i + 1 < vals.size(); ++i) {
        if (vals[i] > vals[i - 1] && vals[i] > vals[i + 1]) {
            peaks.push_back(i);
        }
    }
    return peaks;
}

std::size_t closestTimeIndex(const std::vector<double>& time, double target) {
    std::size_t best = 0;
    double bestDist = std::abs(time[0] - target);
    for (std::size_t i = 1; i < time.size(); ++i) {
        const double d = std::abs(time[i] - target);
        if (d < bestDist) {
            best = i;
            bestDist = d;
        }
    }
    return best;
}

BpslConstraintResult evaluateOne(
    const BpslConstraint& c,
    const std::vector<double>& time,
    const std::unordered_map<std::string, std::vector<double>>& observables) {
    BpslConstraintResult res;
    res.constraint = c;

    auto it = observables.find(c.observable);
    if (it == observables.end() || it->second.size() != time.size() || time.empty()) {
        res.penalty = 100.0;
        res.satisfied = false;
        res.message = "Observable '" + c.observable + "' not found or mismatched length";
        return res;
    }
    const auto& vals = it->second;
    const std::size_t n = time.size();

    if (c.type == "monotone_increasing" || c.type == "monotone_decreasing") {
        const double t0 = c.args.size() >= 1 ? c.args[0] : time.front();
        const double t1 = c.args.size() >= 2 ? c.args[1] : time.back();
        const bool inc = (c.type == "monotone_increasing");
        double penalty = 0.0;
        for (std::size_t i = 1; i < n; ++i) {
            if (time[i - 1] < t0 || time[i] > t1) continue;
            const double diff = vals[i] - vals[i - 1];
            if (inc && diff < 0.0) penalty += diff * diff;
            if (!inc && diff > 0.0) penalty += diff * diff;
        }
        res.penalty = penalty;
        res.satisfied = (penalty == 0.0);
        res.message = res.satisfied ? "Satisfied" : "Monotonicity violated";
        return res;
    }

    if (c.type == "peak_before" || c.type == "peak_after" || c.type == "peak_between") {
        const int peakIdx = findPeakIndex(vals);
        if (peakIdx < 0) {
            res.penalty = 50.0;
            res.satisfied = false;
            res.message = "No peak found";
            return res;
        }
        const double peakTime = time[static_cast<std::size_t>(peakIdx)];
        if (c.type == "peak_before") {
            const double deadline = c.args.empty() ? time.back() : c.args[0];
            res.penalty = (peakTime > deadline) ? std::pow(peakTime - deadline, 2) : 0.0;
            res.satisfied = (res.penalty == 0.0);
            res.message = res.satisfied ? "Peak before deadline" : "Peak after deadline";
            return res;
        }
        if (c.type == "peak_after") {
            const double earliest = c.args.empty() ? time.front() : c.args[0];
            res.penalty = (peakTime < earliest) ? std::pow(earliest - peakTime, 2) : 0.0;
            res.satisfied = (res.penalty == 0.0);
            res.message = res.satisfied ? "Peak after earliest" : "Peak before earliest";
            return res;
        }
        const double lo = c.args.size() >= 1 ? c.args[0] : time.front();
        const double hi = c.args.size() >= 2 ? c.args[1] : time.back();
        if (peakTime < lo) res.penalty = std::pow(lo - peakTime, 2);
        else if (peakTime > hi) res.penalty = std::pow(peakTime - hi, 2);
        res.satisfied = (res.penalty == 0.0);
        res.message = res.satisfied ? "Peak within window" : "Peak outside window";
        return res;
    }

    if (c.type == "peak_order") {
        auto it2 = observables.find(c.observable2);
        if (it2 == observables.end() || it2->second.size() != n) {
            res.penalty = 100.0;
            res.satisfied = false;
            res.message = "Observable '" + c.observable2 + "' not found";
            return res;
        }
        const int p1 = findPeakIndex(vals);
        const int p2 = findPeakIndex(it2->second);
        if (p1 < 0 || p2 < 0) {
            res.penalty = 50.0;
            res.satisfied = false;
            res.message = "Cannot find peaks";
            return res;
        }
        const double t1 = time[static_cast<std::size_t>(p1)];
        const double t2 = time[static_cast<std::size_t>(p2)];
        res.penalty = (t1 > t2) ? std::pow(t1 - t2, 2) : 0.0;
        res.satisfied = (res.penalty == 0.0);
        res.message = res.satisfied ? "Peak ordering satisfied" : "Peak ordering violated";
        return res;
    }

    if (c.type == "steady_state") {
        const double tol = c.args.size() >= 1 ? c.args[0] : 0.01;
        const double tStart = c.args.size() >= 2
            ? c.args[1]
            : time[static_cast<std::size_t>(0.8 * static_cast<double>(n - 1))];
        double penalty = 0.0;
        for (std::size_t i = 1; i < n; ++i) {
            if (time[i] < tStart) continue;
            const double dt = time[i] - time[i - 1];
            if (dt <= 0.0) continue;
            const double deriv = std::abs((vals[i] - vals[i - 1]) / dt);
            if (deriv > tol) penalty += std::pow(deriv - tol, 2);
        }
        res.penalty = penalty;
        res.satisfied = (penalty == 0.0);
        res.message = res.satisfied ? "Steady state reached" : "Steady state not reached";
        return res;
    }

    if (c.type == "bounds") {
        const double vmin = c.args.size() >= 1 ? c.args[0] : -std::numeric_limits<double>::infinity();
        const double vmax = c.args.size() >= 2 ? c.args[1] : std::numeric_limits<double>::infinity();
        const double t0 = c.args.size() >= 3 ? c.args[2] : time.front();
        const double t1 = c.args.size() >= 4 ? c.args[3] : time.back();
        double penalty = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (time[i] < t0 || time[i] > t1) continue;
            if (vals[i] < vmin) penalty += std::pow(vmin - vals[i], 2);
            if (vals[i] > vmax) penalty += std::pow(vals[i] - vmax, 2);
        }
        res.penalty = penalty;
        res.satisfied = (penalty == 0.0);
        res.message = res.satisfied ? "Values within bounds" : "Bounds violated";
        return res;
    }

    if (c.type == "ratio") {
        auto it2 = observables.find(c.observable2);
        if (it2 == observables.end() || it2->second.size() != n) {
            res.penalty = 100.0;
            res.satisfied = false;
            res.message = "Observable '" + c.observable2 + "' not found";
            return res;
        }
        const double minR = c.args.size() >= 1 ? c.args[0] : 0.0;
        const double maxR = c.args.size() >= 2 ? c.args[1] : std::numeric_limits<double>::infinity();
        const std::size_t idx = (c.args.size() >= 3) ? closestTimeIndex(time, c.args[2]) : (n - 1);
        const double numer = vals[idx];
        const double denom = it2->second[idx];
        if (!std::isfinite(numer) || !std::isfinite(denom) || denom == 0.0) {
            res.penalty = 100.0;
            res.satisfied = false;
            res.message = (denom == 0.0) ? "Ratio denominator is zero" : "Ratio is non-finite";
            return res;
        }
        const double ratio = numer / denom;
        if (!std::isfinite(ratio)) {
            res.penalty = 100.0;
            res.satisfied = false;
            res.message = "Ratio is non-finite";
            return res;
        }
        if (ratio < minR) res.penalty = std::pow(minR - ratio, 2);
        else if (ratio > maxR) res.penalty = std::pow(ratio - maxR, 2);
        res.satisfied = (res.penalty == 0.0);
        res.message = res.satisfied ? "Ratio satisfied" : "Ratio violated";
        return res;
    }

    if (c.type == "oscillates") {
        const std::size_t minPeaks = (!c.args.empty() && c.args[0] >= 1.0)
            ? static_cast<std::size_t>(c.args[0]) : 2;
        const auto peaks = findLocalPeakIndices(vals);
        if (peaks.size() >= 2) {
            double sumPeriod = 0.0;
            for (std::size_t i = 1; i < peaks.size(); ++i) {
                sumPeriod += time[peaks[i]] - time[peaks[i - 1]];
            }
            res.estimatedPeriod = sumPeriod / static_cast<double>(peaks.size() - 1);
        }
        auto [minIt, maxIt] = std::minmax_element(vals.begin(), vals.end());
        res.estimatedAmplitude = 0.5 * (*maxIt - *minIt);
        res.penalty = (peaks.size() < minPeaks)
            ? static_cast<double>(minPeaks - peaks.size()) * 10.0 : 0.0;
        res.satisfied = (res.penalty == 0.0);
        res.message = "Found " + std::to_string(peaks.size()) + " peaks (need >=" +
                      std::to_string(minPeaks) + ")";
        return res;
    }

    if (c.type == "no_oscillation") {
        const auto peaks = findLocalPeakIndices(vals);
        res.penalty = (peaks.size() > 1) ? static_cast<double>(peaks.size() - 1) * 10.0 : 0.0;
        res.satisfied = (res.penalty == 0.0);
        res.message = res.satisfied ? "No oscillation" : "Oscillation detected";
        return res;
    }

    if (c.type == "final_value") {
        const double vmin = c.args.size() >= 1 ? c.args[0] : -std::numeric_limits<double>::infinity();
        const double vmax = c.args.size() >= 2 ? c.args[1] : std::numeric_limits<double>::infinity();
        const double fv = vals.back();
        if (fv < vmin) res.penalty = std::pow(vmin - fv, 2);
        else if (fv > vmax) res.penalty = std::pow(fv - vmax, 2);
        res.satisfied = (res.penalty == 0.0);
        res.message = res.satisfied ? "Final value within bounds" : "Final value outside bounds";
        return res;
    }

    if (c.type == "initial_increase") {
        if (n < 2) {
            res.penalty = 10.0;
            res.satisfied = false;
            res.message = "Not enough data points";
            return res;
        }
        res.penalty = (vals[1] > vals[0]) ? 0.0 : std::pow(vals[0] - vals[1], 2);
        res.satisfied = (res.penalty == 0.0);
        res.message = res.satisfied ? "Initial increase confirmed" : "No initial increase";
        return res;
    }

    if (c.type == "overshoot") {
        const double ssFraction = c.args.size() >= 1 ? c.args[0] : 1.2;
        const std::size_t ssStart = static_cast<std::size_t>(0.9 * static_cast<double>(n));
        double ssSum = 0.0;
        for (std::size_t i = ssStart; i < n; ++i) ssSum += vals[i];
        const double ssAvg = ssSum / static_cast<double>(n - ssStart);
        const double peakVal = *std::max_element(vals.begin(), vals.end());
        const bool ok = (ssAvg > 0.0) ? ((peakVal / ssAvg) > ssFraction) : (peakVal > 0.0);
        res.penalty = ok ? 0.0 : 10.0;
        res.satisfied = ok;
        res.message = ok ? "Overshoot detected" : "No overshoot";
        return res;
    }

    if (c.type == "adaptation") {
        // Perfect/partial adaptation: transient excursion >= minSensitivity above baseline,
        // then returns within precisionTol of initial baseline at final time.
        const double minExcursion = c.args.size() >= 1 ? c.args[0] : 0.2;
        const double precisionTol = c.args.size() >= 2 ? c.args[1] : 0.1;
        const double baseline = vals.front();
        const double finalVal = vals.back();
        double maxExcursion = 0.0;
        for (const double v : vals) {
            maxExcursion = std::max(maxExcursion, std::abs(v - baseline));
        }
        const double finalErr = std::abs(finalVal - baseline);
        double penalty = 0.0;
        if (maxExcursion < minExcursion) penalty += std::pow(minExcursion - maxExcursion, 2);
        if (finalErr > precisionTol) penalty += std::pow(finalErr - precisionTol, 2);
        res.penalty = penalty;
        res.satisfied = (penalty == 0.0);
        res.message = res.satisfied ? "Adaptation satisfied" : "Adaptation violated";
        return res;
    }

    res.penalty = 100.0;
    res.satisfied = false;
    res.message = "Unknown constraint '" + c.type + "'";
    return res;
}

} // namespace

std::vector<BpslConstraint> BpslEvaluator::parse(const std::string& text) {
    std::vector<BpslConstraint> out;
    std::istringstream iss(text);
    std::string rawLine;
    while (std::getline(iss, rawLine)) {
        auto tokens = splitWhitespace(rawLine);
        if (tokens.empty() || tokens[0][0] == '#') continue;

        BpslConstraint c;
        c.type = tokens[0];
        c.source = rawLine;
        if (tokens.size() < 2) continue;
        c.observable = tokens[1];

        std::size_t argStart = 2;
        if (c.type == "peak_order" || c.type == "ratio") {
            if (tokens.size() < 3) continue;
            c.observable2 = tokens[2];
            argStart = 3;
        }
        for (std::size_t i = argStart; i < tokens.size(); ++i) {
            try {
                c.args.push_back(std::stod(tokens[i]));
            } catch (...) {
                break;
            }
        }
        out.push_back(std::move(c));
    }
    return out;
}

BpslResult BpslEvaluator::evaluate(
    const std::vector<BpslConstraint>& constraints,
    const std::vector<double>& time,
    const std::unordered_map<std::string, std::vector<double>>& observables) {
    BpslResult result;
    result.totalPenalty = 0.0;
    result.allSatisfied = true;
    for (const auto& c : constraints) {
        auto r = evaluateOne(c, time, observables);
        result.totalPenalty += r.penalty;
        if (!r.satisfied) result.allSatisfied = false;
        result.details.push_back(std::move(r));
    }
    return result;
}

BpslResult BpslEvaluator::evaluateText(
    const std::string& bpslText,
    const std::vector<double>& time,
    const std::unordered_map<std::string, std::vector<double>>& observables) {
    return evaluate(parse(bpslText), time, observables);
}

std::string BpslResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"totalPenalty\": " << io::formatJsonDouble(totalPenalty) << ",\n";
    oss << "  \"allSatisfied\": " << (allSatisfied ? "true" : "false") << ",\n";
    oss << "  \"details\": [\n";
    for (std::size_t i = 0; i < details.size(); ++i) {
        const auto& d = details[i];
        oss << "    {\"type\": \"" << io::escapeJsonString(d.constraint.type) << "\""
            << ", \"observable\": \"" << io::escapeJsonString(d.constraint.observable) << "\""
            << ", \"penalty\": " << io::formatJsonDouble(d.penalty)
            << ", \"satisfied\": " << (d.satisfied ? "true" : "false")
            << ", \"estimatedPeriod\": " << io::formatJsonDouble(d.estimatedPeriod)
            << ", \"estimatedAmplitude\": " << io::formatJsonDouble(d.estimatedAmplitude)
            << ", \"message\": \"" << io::escapeJsonString(d.message) << "\"}";
        if (i + 1 < details.size()) oss << ",";
        oss << "\n";
    }
    oss << "  ]\n";
    oss << "}\n";
    return oss.str();
}

} // namespace bng::analysis
