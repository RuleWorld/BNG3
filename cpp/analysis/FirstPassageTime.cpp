#include "analysis/FirstPassageTime.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "engine/OdeIntegrator.hpp"
#include "io/JsonUtils.hpp"

namespace bng::analysis {

namespace {

struct CompiledSsaModel {
    std::size_t nS = 0;
    std::size_t nR = 0;
    std::vector<double> initialCounts;
    std::vector<bool> fixedSpecies;
    std::vector<double> rateConstants;
    std::vector<std::vector<std::size_t>> reactants;
    std::vector<std::vector<std::size_t>> products;
    std::vector<std::string> reactionNames;
    std::vector<std::string> observableNames;
    // observableWeights[obsIdx] = list of (speciesIdx, weight)
    std::vector<std::vector<std::pair<std::size_t, double>>> observableWeights;
};

CompiledSsaModel compileSsaModel(
    const ast::Model& model,
    const engine::GeneratedNetwork& network) {
    CompiledSsaModel cm;
    cm.nS = network.species.size();
    cm.nR = network.reactions.size();

    engine::OdeIntegrator integ(model, network);
    const auto& compiledRxns = integ.getCompiledReactions();
    cm.fixedSpecies = integ.getFixedSpecies();
    cm.initialCounts.resize(cm.nS, 0.0);
    for (std::size_t i = 0; i < cm.nS; ++i) {
        cm.initialCounts[i] = std::max(0.0, network.species.get(i).getAmount());
    }

    const auto coeffs = integ.evaluateRateCoefficients(0.0, cm.initialCounts.data());
    cm.rateConstants.resize(cm.nR, 0.0);
    cm.reactants.resize(cm.nR);
    cm.products.resize(cm.nR);
    cm.reactionNames.resize(cm.nR);
    const auto& allRxns = network.reactions.all();
    for (std::size_t r = 0; r < cm.nR; ++r) {
        cm.rateConstants[r] = (r < coeffs.size()) ? std::max(0.0, coeffs[r]) : 0.0;
        cm.reactants[r] = compiledRxns[r].reactantIndices;
        cm.products[r] = compiledRxns[r].productIndices;
        cm.reactionNames[r] = !allRxns[r].getOriginRuleName().empty()
            ? allRxns[r].getOriginRuleName()
            : ("rxn_" + std::to_string(r));
    }

    // Use OdeIntegrator's precompiled observable groups directly
    const auto& groups = integ.getCompiledGroups();
    if (groups.empty()) {
        for (std::size_t i = 0; i < cm.nS; ++i) {
            cm.observableNames.push_back(network.species.get(i).canonicalName());
            cm.observableWeights.push_back({{i, 1.0}});
        }
    } else {
        for (const auto& g : groups) {
            cm.observableNames.push_back(g.name);
            cm.observableWeights.push_back(g.entries);
        }
    }
    return cm;
}

double computePropensity(
    double rate,
    const std::vector<std::size_t>& reactants,
    const std::vector<double>& state) {
    // Note: OdeIntegrator::evaluateRateCoefficients already includes statFactor
    // (e.g., 1/m! for m identical reactants), so SSA propensity uses falling factorial
    // x*(x-1)*...*(x-m+1) without dividing by m! a second time.
    if (rate <= 0.0) return 0.0;
    if (reactants.empty()) return rate;
    if (reactants.size() == 1) {
        return rate * state[reactants[0]];
    }
    if (reactants.size() == 2) {
        const std::size_t r0 = reactants[0], r1 = reactants[1];
        if (r0 == r1) {
            const double x = state[r0];
            return (x >= 2.0) ? (rate * x * (x - 1.0)) : 0.0;
        }
        return rate * state[r0] * state[r1];
    }
    // General higher-order mass action with duplicate-reactant falling factorial
    std::unordered_map<std::size_t, int> mult;
    for (std::size_t ri : reactants) mult[ri] += 1;
    double prop = rate;
    for (const auto& [idx, m] : mult) {
        double x = state[idx];
        for (int k = 0; k < m; ++k) {
            if (x - static_cast<double>(k) <= 0.0) return 0.0;
            prop *= (x - static_cast<double>(k));
        }
    }
    return prop;
}

bool checkThreshold(double val, double threshold, const std::string& cmp) {
    if (cmp == ">=") return val >= threshold;
    if (cmp == ">") return val > threshold;
    if (cmp == "<=") return val <= threshold;
    if (cmp == "<") return val < threshold;
    return val >= threshold;
}

double sortedQuantile(const std::vector<double>& sorted, double p) {
    if (sorted.empty()) return 0.0;
    const double idx = p * static_cast<double>(sorted.size() - 1);
    const std::size_t lo = static_cast<std::size_t>(std::floor(idx));
    const std::size_t hi = std::min(sorted.size() - 1, lo + 1);
    const double frac = idx - static_cast<double>(lo);
    return sorted[lo] * (1.0 - frac) + sorted[hi] * frac;
}

} // namespace

FirstPassageTimeResult FirstPassageTime::analyze(
    const ast::Model& model,
    const engine::GeneratedNetwork& network,
    const FirstPassageTimeOptions& options) {
    FirstPassageTimeResult res;
    res.observableName = options.observableName;
    res.threshold = options.threshold;
    res.comparison = options.comparison;
    res.totalTrajectories = options.numTrajectories;

    const auto cm = compileSsaModel(model, network);
    engine::OdeIntegrator dynInteg(model, network);
    const bool dynamicRates = dynInteg.hasFunctionalRates();
    std::size_t obsIdx = 0;
    bool foundObs = false;
    for (std::size_t i = 0; i < cm.observableNames.size(); ++i) {
        if (cm.observableNames[i] == options.observableName) {
            obsIdx = i;
            foundObs = true;
            break;
        }
    }
    if (!foundObs && !options.observableName.empty()) {
        throw std::runtime_error("FirstPassageTime: unknown observable '" + options.observableName + "'");
    }

    auto evalObs = [&](const std::vector<double>& state) -> double {
        double v = 0.0;
        if (obsIdx < cm.observableWeights.size()) {
            for (const auto& [sIdx, w] : cm.observableWeights[obsIdx]) {
                v += w * state[sIdx];
            }
        }
        return v;
    };

    std::vector<double> propensities(cm.nR, 0.0);
    std::vector<double> state(cm.nS, 0.0);
    res.hittingTimes.reserve(options.numTrajectories);

    for (std::size_t traj = 0; traj < options.numTrajectories; ++traj) {
        std::mt19937_64 rng(options.seed + traj * 1000003ULL);
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        state = cm.initialCounts;
        double t = 0.0;

        if (checkThreshold(evalObs(state), options.threshold, options.comparison)) {
            res.hittingTimes.push_back(0.0);
            continue;
        }

        for (std::size_t step = 0; step < options.maxEventsPerTrajectory && t < options.tMax; ++step) {
            std::vector<double> stepRates;
            const auto& activeRates = dynamicRates
                ? (stepRates = dynInteg.evaluateRateCoefficients(t, state.data()))
                : cm.rateConstants;
            double a0 = 0.0;
            for (std::size_t r = 0; r < cm.nR; ++r) {
                const double rate = (r < activeRates.size()) ? std::max(0.0, activeRates[r]) : 0.0;
                propensities[r] = computePropensity(rate, cm.reactants[r], state);
                a0 += propensities[r];
            }
            if (a0 <= 0.0) break;

            double r1 = u01(rng);
            if (r1 <= 0.0) r1 = 1e-16;
            const double dt = -std::log(r1) / a0;
            t += dt;
            if (t > options.tMax) break;

            const double target = u01(rng) * a0;
            double acc = 0.0;
            std::size_t chosen = cm.nR - 1;
            for (std::size_t r = 0; r < cm.nR; ++r) {
                acc += propensities[r];
                if (acc >= target) { chosen = r; break; }
            }

            for (const std::size_t ri : cm.reactants[chosen]) {
                if (!cm.fixedSpecies[ri]) state[ri] = std::max(0.0, state[ri] - 1.0);
            }
            for (const std::size_t pi : cm.products[chosen]) {
                if (!cm.fixedSpecies[pi]) state[pi] += 1.0;
            }

            if (checkThreshold(evalObs(state), options.threshold, options.comparison)) {
                res.hittingTimes.push_back(t);
                break;
            }
        }
    }

    res.absorbedCount = res.hittingTimes.size();
    res.absorbedFraction = (options.numTrajectories > 0)
        ? static_cast<double>(res.absorbedCount) / static_cast<double>(options.numTrajectories)
        : 0.0;

    if (!res.hittingTimes.empty()) {
        std::vector<double> sorted = res.hittingTimes;
        std::sort(sorted.begin(), sorted.end());
        double sum = 0.0;
        for (double v : sorted) sum += v;
        res.mean = sum / static_cast<double>(sorted.size());
        double var = 0.0;
        for (double v : sorted) var += (v - res.mean) * (v - res.mean);
        res.stdDev = (sorted.size() > 1)
            ? std::sqrt(var / static_cast<double>(sorted.size() - 1)) : 0.0;
        res.minTime = sorted.front();
        res.maxTime = sorted.back();
        res.q10 = sortedQuantile(sorted, 0.10);
        res.q25 = sortedQuantile(sorted, 0.25);
        res.median = sortedQuantile(sorted, 0.50);
        res.q75 = sortedQuantile(sorted, 0.75);
        res.q90 = sortedQuantile(sorted, 0.90);

        const std::size_t nCurve = std::max<std::size_t>(options.survivalCurvePoints, 2);
        res.survivalTimes.resize(nCurve);
        res.survivalProbabilities.resize(nCurve);
        for (std::size_t i = 0; i < nCurve; ++i) {
            const double ti = options.tMax * static_cast<double>(i) / static_cast<double>(nCurve - 1);
            res.survivalTimes[i] = ti;
            const auto it = std::upper_bound(sorted.begin(), sorted.end(), ti);
            const std::size_t absorbedByT = static_cast<std::size_t>(it - sorted.begin());
            res.survivalProbabilities[i] =
                1.0 - static_cast<double>(absorbedByT) / static_cast<double>(options.numTrajectories);
        }
    }
    return res;
}

ReactionInfoResult FirstPassageTime::analyzeReactionInformation(
    const ast::Model& model,
    const engine::GeneratedNetwork& network,
    const ReactionInfoOptions& options) {
    ReactionInfoResult res;
    const auto cm = compileSsaModel(model, network);
    if (cm.nR == 0) return res;
    engine::OdeIntegrator dynInteg(model, network);
    const bool dynamicRates = dynInteg.hasFunctionalRates();

    // Group reactions by channel (origin rule name)
    std::unordered_map<std::string, std::size_t> channelMap;
    std::vector<std::size_t> rxnToChannel(cm.nR, 0);
    for (std::size_t r = 0; r < cm.nR; ++r) {
        auto [it, inserted] = channelMap.emplace(cm.reactionNames[r], res.channelNames.size());
        if (inserted) res.channelNames.push_back(cm.reactionNames[r]);
        rxnToChannel[r] = it->second;
    }

    const std::size_t nCh = res.channelNames.size();
    res.firingCounts.assign(nCh, 0);
    res.meanInterEventTime.assign(nCh, 0.0);
    res.interEventCv.assign(nCh, 0.0);
    const std::size_t nBins = std::max<std::size_t>(options.numTimeBins, 2);
    res.pianoRollBins.assign(nCh, std::vector<double>(nBins, 0.0));

    std::vector<std::vector<double>> eventTimes(nCh);
    std::vector<FiringEvent> events;
    std::vector<double> state = cm.initialCounts;
    std::vector<double> propensities(cm.nR, 0.0);
    std::mt19937_64 rng(options.seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    double t = 0.0;
    for (std::size_t step = 0; step < options.maxEvents && t < options.tEnd; ++step) {
        std::vector<double> stepRates;
        const auto& activeRates = dynamicRates
            ? (stepRates = dynInteg.evaluateRateCoefficients(t, state.data()))
            : cm.rateConstants;
        double a0 = 0.0;
        for (std::size_t r = 0; r < cm.nR; ++r) {
            const double rate = (r < activeRates.size()) ? std::max(0.0, activeRates[r]) : 0.0;
            propensities[r] = computePropensity(rate, cm.reactants[r], state);
            a0 += propensities[r];
        }
        if (a0 <= 0.0) break;

        double r1 = u01(rng);
        if (r1 <= 0.0) r1 = 1e-16;
        t += -std::log(r1) / a0;
        if (t > options.tEnd) break;

        const double target = u01(rng) * a0;
        double acc = 0.0;
        std::size_t chosen = cm.nR - 1;
        for (std::size_t r = 0; r < cm.nR; ++r) {
            acc += propensities[r];
            if (acc >= target) { chosen = r; break; }
        }
        for (const std::size_t ri : cm.reactants[chosen]) {
            if (!cm.fixedSpecies[ri]) state[ri] = std::max(0.0, state[ri] - 1.0);
        }
        for (const std::size_t pi : cm.products[chosen]) {
            if (!cm.fixedSpecies[pi]) state[pi] += 1.0;
        }

        const std::size_t ch = rxnToChannel[chosen];
        events.push_back({t, ch});
        eventTimes[ch].push_back(t);
        res.firingCounts[ch] += 1;
        const std::size_t bIdx = std::min(
            nBins - 1,
            static_cast<std::size_t>((t / options.tEnd) * static_cast<double>(nBins)));
        res.pianoRollBins[ch][bIdx] += 1.0;
    }

    res.totalEvents = events.size();
    for (std::size_t ch = 0; ch < nCh; ++ch) {
        const auto& ts = eventTimes[ch];
        if (ts.size() >= 2) {
            double sumDt = 0.0;
            std::vector<double> dts;
            dts.reserve(ts.size() - 1);
            for (std::size_t i = 1; i < ts.size(); ++i) {
                const double dt = ts[i] - ts[i - 1];
                dts.push_back(dt);
                sumDt += dt;
            }
            const double meanDt = sumDt / static_cast<double>(dts.size());
            res.meanInterEventTime[ch] = meanDt;
            double var = 0.0;
            for (double dt : dts) var += (dt - meanDt) * (dt - meanDt);
            const double sd = (dts.size() > 1)
                ? std::sqrt(var / static_cast<double>(dts.size() - 1)) : 0.0;
            res.interEventCv[ch] = (meanDt > 0.0) ? (sd / meanDt) : 0.0;
        }
    }

    TemporalInfoOptions tiOpts;
    tiOpts.numTimeBins = nBins;
    tiOpts.stateQuantizationLevels = options.stateQuantizationLevels;
    tiOpts.lagSteps = options.lagSteps;
    res.infoTheory = ParameterEstimation::analyzeFiringLog(
        events, res.channelNames, 0.0, options.tEnd, tiOpts);

    return res;
}

std::string FirstPassageTimeResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n"
        << "  \"observableName\": \"" << io::escapeJsonString(observableName) << "\",\n"
        << "  \"threshold\": " << io::formatJsonDouble(threshold) << ",\n"
        << "  \"comparison\": \"" << io::escapeJsonString(comparison) << "\",\n"
        << "  \"totalTrajectories\": " << totalTrajectories << ",\n"
        << "  \"absorbedCount\": " << absorbedCount << ",\n"
        << "  \"absorbedFraction\": " << io::formatJsonDouble(absorbedFraction) << ",\n"
        << "  \"mean\": " << io::formatJsonDouble(mean) << ",\n"
        << "  \"stdDev\": " << io::formatJsonDouble(stdDev) << ",\n"
        << "  \"median\": " << io::formatJsonDouble(median) << ",\n"
        << "  \"q10\": " << io::formatJsonDouble(q10) << ",\n"
        << "  \"q25\": " << io::formatJsonDouble(q25) << ",\n"
        << "  \"q75\": " << io::formatJsonDouble(q75) << ",\n"
        << "  \"q90\": " << io::formatJsonDouble(q90) << ",\n"
        << "  \"minTime\": " << io::formatJsonDouble(minTime) << ",\n"
        << "  \"maxTime\": " << io::formatJsonDouble(maxTime) << ",\n"
        << "  \"survivalTimes\": [";
    for (std::size_t i = 0; i < survivalTimes.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(survivalTimes[i]);
    }
    oss << "],\n  \"survivalProbabilities\": [";
    for (std::size_t i = 0; i < survivalProbabilities.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(survivalProbabilities[i]);
    }
    oss << "]\n"
        << "}\n";
    return oss.str();
}

std::string ReactionInfoResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n"
        << "  \"totalEvents\": " << totalEvents << ",\n"
        << "  \"channelNames\": [";
    for (std::size_t i = 0; i < channelNames.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << "\"" << io::escapeJsonString(channelNames[i]) << "\"";
    }
    oss << "],\n  \"firingCounts\": [";
    for (std::size_t i = 0; i < firingCounts.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << firingCounts[i];
    }
    oss << "],\n  \"meanInterEventTime\": [";
    for (std::size_t i = 0; i < meanInterEventTime.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(meanInterEventTime[i]);
    }
    oss << "],\n  \"interEventCv\": [";
    for (std::size_t i = 0; i < interEventCv.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(interEventCv[i]);
    }
    oss << "],\n  \"pianoRollBins\": [";
    for (std::size_t ch = 0; ch < pianoRollBins.size(); ++ch) {
        if (ch > 0) oss << ", ";
        oss << "[";
        for (std::size_t b = 0; b < pianoRollBins[ch].size(); ++b) {
            if (b > 0) oss << ", ";
            oss << io::formatJsonDouble(pianoRollBins[ch][b]);
        }
        oss << "]";
    }
    oss << "],\n  \"infoTheory\": " << infoTheory.toJSON() << "}\n";
    return oss.str();
}

} // namespace bng::analysis
