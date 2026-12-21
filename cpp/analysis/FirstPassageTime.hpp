#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "analysis/ParameterEstimation.hpp"

namespace bng::ast { class Model; }
namespace bng::engine { struct GeneratedNetwork; }

namespace bng::analysis {

struct FirstPassageTimeOptions {
    std::string observableName;
    double threshold = 1.0;
    std::string comparison = ">="; // ">=", ">", "<=", "<"
    double tMax = 100.0;
    std::size_t numTrajectories = 200;
    std::size_t maxEventsPerTrajectory = 1000000;
    std::size_t survivalCurvePoints = 25;
    std::uint64_t seed = 42;
};

struct FirstPassageTimeResult {
    std::string observableName;
    double threshold = 0.0;
    std::string comparison;
    std::size_t totalTrajectories = 0;
    std::size_t absorbedCount = 0;
    double absorbedFraction = 0.0;
    double mean = 0.0;
    double stdDev = 0.0;
    double median = 0.0;
    double q10 = 0.0;
    double q25 = 0.0;
    double q75 = 0.0;
    double q90 = 0.0;
    double minTime = 0.0;
    double maxTime = 0.0;
    std::vector<double> hittingTimes;
    std::vector<double> survivalTimes;
    std::vector<double> survivalProbabilities;

    std::string toJSON() const;
};

struct ReactionInfoOptions {
    double tEnd = 50.0;
    std::size_t numTimeBins = 64;
    std::size_t stateQuantizationLevels = 3;
    std::size_t lagSteps = 1;
    std::size_t maxEvents = 100000;
    std::uint64_t seed = 42;
};

struct ReactionInfoResult {
    std::size_t totalEvents = 0;
    std::vector<std::string> channelNames;
    std::vector<std::size_t> firingCounts;
    std::vector<double> meanInterEventTime;
    std::vector<double> interEventCv;
    std::vector<std::vector<double>> pianoRollBins; // [channel][bin]
    TemporalInfoResult infoTheory;

    std::string toJSON() const;
};

class FirstPassageTime {
public:
    static FirstPassageTimeResult analyze(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        const FirstPassageTimeOptions& options);

    static ReactionInfoResult analyzeReactionInformation(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        const ReactionInfoOptions& options = {});
};

} // namespace bng::analysis
