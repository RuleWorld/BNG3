#include "analysis/FluxAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

#include "ast/Model.hpp"
#include "engine/NetworkGenerator.hpp"
#include "engine/OdeIntegrator.hpp"
#include "engine/DelayedSemanticsGuard.hpp"
#include "io/JsonUtils.hpp"

namespace bng::analysis {

namespace {

FluxSnapshot analyzeWithIntegrator(
    const engine::GeneratedNetwork& network,
    const engine::OdeIntegrator& integrator,
    double time,
    const std::vector<double>& state) {
    const std::size_t nSpecies = network.species.size();
    if (state.size() != nSpecies) {
        throw std::runtime_error("FluxAnalyzer: state size does not match network species count");
    }

    const auto& rxns = network.reactions.all();
    const auto& compiledRxns = integrator.getCompiledReactions();
    const auto& fixedSpecies = integrator.getFixedSpecies();

    const auto coeffs = integrator.evaluateRateCoefficients(time, state.data());
    std::vector<double> dydt(nSpecies, 0.0);
    integrator.derivs(time, state.data(), dydt.data());

    FluxSnapshot snap;
    snap.time = time;
    snap.reactions.resize(compiledRxns.size());
    snap.speciesBalances.resize(nSpecies);

    for (std::size_t s = 0; s < nSpecies; ++s) {
        snap.speciesBalances[s].speciesIndex = s;
        snap.speciesBalances[s].speciesName = network.species.get(s).canonicalName();
        snap.speciesBalances[s].isFixed = (s < fixedSpecies.size()) ? fixedSpecies[s] : false;
        snap.speciesBalances[s].odeDerivative = dydt[s];
    }

    for (std::size_t r = 0; r < compiledRxns.size(); ++r) {
        const auto& cr = compiledRxns[r];
        double flux = coeffs[r];
        if (!cr.isAbsoluteFlux) {
            for (const std::size_t ri : cr.reactantIndices) {
                flux *= state[ri];
            }
        }

        ReactionFluxEntry entry;
        entry.reactionIndex = r;
        entry.label = (r < rxns.size()) ? rxns[r].getLabel() : ("R" + std::to_string(r + 1));
        entry.ruleName = (r < rxns.size()) ? rxns[r].getOriginRuleName() : "";
        entry.rateCoefficient = coeffs[r];
        entry.flux = flux;
        snap.reactions[r] = std::move(entry);

        for (const std::size_t ri : cr.reactantIndices) {
            if (!snap.speciesBalances[ri].isFixed) {
                snap.speciesBalances[ri].consumptionFlux += flux;
                snap.speciesBalances[ri].netFlux -= flux;
            }
        }
        for (const std::size_t pi : cr.productIndices) {
            if (!snap.speciesBalances[pi].isFixed) {
                snap.speciesBalances[pi].productionFlux += flux;
                snap.speciesBalances[pi].netFlux += flux;
            }
        }
    }

    double maxRes = 0.0;
    for (std::size_t s = 0; s < nSpecies; ++s) {
        const double diff = std::abs(snap.speciesBalances[s].netFlux - snap.speciesBalances[s].odeDerivative);
        if (diff > maxRes) maxRes = diff;
    }
    snap.maxBalanceResidual = maxRes;
    return snap;
}

} // namespace

FluxSnapshot FluxAnalyzer::analyzeAtState(
    const ast::Model& model,
    const engine::GeneratedNetwork& network,
    double time,
    const std::vector<double>& state) {
    engine::requireNoDelayedSemantics(model, network, "FluxAnalyzer");
    engine::OdeIntegrator integrator(model, network);
    return analyzeWithIntegrator(network, integrator, time, state);
}

FluxTrajectoryResult FluxAnalyzer::analyzeTrajectory(
    const ast::Model& model,
    const engine::GeneratedNetwork& network,
    const engine::OdeResult& odeResult) {
    engine::requireNoDelayedSemantics(model, network, "FluxAnalyzer");
    engine::OdeIntegrator integrator(model, network);
    FluxTrajectoryResult res;
    res.timePoints = odeResult.timePoints;
    const std::size_t nT = odeResult.timePoints.size();
    if (nT != odeResult.concentrations.size()) {
        throw std::runtime_error("FluxAnalyzer: time and concentration lengths differ");
    }
    res.snapshots.reserve(nT);

    const std::size_t nRxns = network.reactions.size();
    res.integratedReactionFlux.assign(nRxns, 0.0);

    for (std::size_t k = 0; k < nT; ++k) {
        if (!std::isfinite(res.timePoints[k]) || (k && res.timePoints[k] < res.timePoints[k - 1])) {
            throw std::runtime_error("FluxAnalyzer: expected finite non-decreasing times");
        }
        auto snap = analyzeWithIntegrator(
            network, integrator, odeResult.timePoints[k], odeResult.concentrations[k]);
        res.maxTrajectoryResidual = std::max(res.maxTrajectoryResidual, snap.maxBalanceResidual);
        if (k > 0) {
            const double dt = odeResult.timePoints[k] - odeResult.timePoints[k - 1];
            const auto& prev = res.snapshots.back();
            for (std::size_t r = 0; r < nRxns && r < snap.reactions.size(); ++r) {
                res.integratedReactionFlux[r] +=
                    0.5 * dt * (prev.reactions[r].flux + snap.reactions[r].flux);
            }
        }
        res.snapshots.push_back(std::move(snap));
    }
    return res;
}

std::string FluxSnapshot::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"time\": " << io::formatJsonDouble(time) << ",\n";
    oss << "  \"maxBalanceResidual\": " << io::formatJsonDouble(maxBalanceResidual) << ",\n";
    oss << "  \"reactions\": [\n";
    for (std::size_t i = 0; i < reactions.size(); ++i) {
        const auto& r = reactions[i];
        oss << "    {\"index\": " << r.reactionIndex
            << ", \"label\": \"" << io::escapeJsonString(r.label) << "\""
            << ", \"ruleName\": \"" << io::escapeJsonString(r.ruleName) << "\""
            << ", \"rateCoefficient\": " << io::formatJsonDouble(r.rateCoefficient)
            << ", \"flux\": " << io::formatJsonDouble(r.flux) << "}";
        if (i + 1 < reactions.size()) oss << ",";
        oss << "\n";
    }
    oss << "  ],\n";
    oss << "  \"speciesBalances\": [\n";
    for (std::size_t i = 0; i < speciesBalances.size(); ++i) {
        const auto& sb = speciesBalances[i];
        oss << "    {\"speciesIndex\": " << sb.speciesIndex
            << ", \"speciesName\": \"" << io::escapeJsonString(sb.speciesName) << "\""
            << ", \"productionFlux\": " << io::formatJsonDouble(sb.productionFlux)
            << ", \"consumptionFlux\": " << io::formatJsonDouble(sb.consumptionFlux)
            << ", \"netFlux\": " << io::formatJsonDouble(sb.netFlux)
            << ", \"odeDerivative\": " << io::formatJsonDouble(sb.odeDerivative) << "}";
        if (i + 1 < speciesBalances.size()) oss << ",";
        oss << "\n";
    }
    oss << "  ]\n";
    oss << "}\n";
    return oss.str();
}

std::string FluxTrajectoryResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"numTimePoints\": " << timePoints.size() << ",\n";
    oss << "  \"maxTrajectoryResidual\": " << io::formatJsonDouble(maxTrajectoryResidual) << ",\n";
    oss << "  \"integratedReactionFlux\": [";
    for (std::size_t i = 0; i < integratedReactionFlux.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(integratedReactionFlux[i]);
    }
    oss << "]\n";
    oss << "}\n";
    return oss.str();
}

} // namespace bng::analysis
