#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace bng::analysis {

struct NcaOptions {
    double dose = 1.0;
    double intervalTau = 0.0; // >0 computes accumulation ratio
    double mic = 0.0;         // >0 computes T_above_MIC
    std::size_t minTerminalPoints = 3;
    bool linearUpLogDown = false;
};

struct NcaResult {
    double cmax = 0.0;
    double tmax = 0.0;
    double cmin = 0.0;
    double cLast = 0.0;
    double tLast = 0.0;
    double auc0Last = 0.0;
    double auc0Inf = 0.0;
    double aucExtrapolatedPct = 0.0;
    double aumc0Last = 0.0;
    double aumc0Inf = 0.0;
    double lambdaZ = 0.0;
    double lambdaZR2 = 0.0;
    std::size_t terminalPointsUsed = 0;
    double tHalf = 0.0;
    double mrt = 0.0;
    double clF = 0.0;
    double vzF = 0.0;
    double vss = 0.0;
    double timeAboveMic = 0.0;
    double accumulationRatio = 0.0;
    bool terminalPhaseValid = false;

    std::string toJSON() const;
};

class NcaAnalyzer {
public:
    static NcaResult analyze(
        const std::vector<double>& times,
        const std::vector<double>& concentrations,
        const NcaOptions& options = {});
};

} // namespace bng::analysis
