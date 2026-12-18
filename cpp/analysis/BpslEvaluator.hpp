#pragma once

#include <string>
#include <unordered_map>
#include <vector>

namespace bng::analysis {

struct BpslConstraint {
    std::string type;
    std::string observable;
    std::string observable2;
    std::vector<double> args;
    std::string source;
};

struct BpslConstraintResult {
    BpslConstraint constraint;
    double penalty = 0.0;
    bool satisfied = false;
    std::string message;
    double estimatedPeriod = 0.0;
    double estimatedAmplitude = 0.0;
};

struct BpslResult {
    double totalPenalty = 0.0;
    bool allSatisfied = true;
    std::vector<BpslConstraintResult> details;

    std::string toJSON() const;
};

class BpslEvaluator {
public:
    static std::vector<BpslConstraint> parse(const std::string& text);

    static BpslResult evaluate(
        const std::vector<BpslConstraint>& constraints,
        const std::vector<double>& time,
        const std::unordered_map<std::string, std::vector<double>>& observables);

    static BpslResult evaluateText(
        const std::string& bpslText,
        const std::vector<double>& time,
        const std::unordered_map<std::string, std::vector<double>>& observables);
};

} // namespace bng::analysis
