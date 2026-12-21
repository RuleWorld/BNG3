#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace bng::ast { class Model; }
namespace bng::engine {
struct GeneratedNetwork;
struct OdeResult;
}

namespace bng::analysis {

struct ReactionFluxEntry {
    std::size_t reactionIndex = 0;
    std::string label;
    std::string ruleName;
    double rateCoefficient = 0.0;
    double flux = 0.0;
};

struct SpeciesFluxBalance {
    std::size_t speciesIndex = 0;
    std::string speciesName;
    bool isFixed = false;
    double productionFlux = 0.0;
    double consumptionFlux = 0.0;
    double netFlux = 0.0;       // N * v
    double odeDerivative = 0.0; // OdeIntegrator::derivs
};

struct FluxSnapshot {
    double time = 0.0;
    double maxBalanceResidual = 0.0; // max |N * v - dydt|
    std::vector<ReactionFluxEntry> reactions;
    std::vector<SpeciesFluxBalance> speciesBalances;

    std::string toJSON() const;
};

struct FluxTrajectoryResult {
    std::vector<double> timePoints;
    std::vector<FluxSnapshot> snapshots;
    std::vector<double> integratedReactionFlux; // trapezoidal integral of v_r(t)
    double maxTrajectoryResidual = 0.0;

    std::string toJSON() const;
};

class FluxAnalyzer {
public:
    static FluxSnapshot analyzeAtState(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        double time,
        const std::vector<double>& state);

    static FluxTrajectoryResult analyzeTrajectory(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        const engine::OdeResult& odeResult);
};

} // namespace bng::analysis
