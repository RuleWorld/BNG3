#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace bng::ast { class Model; }
namespace bng::engine { struct GeneratedNetwork; }

namespace bng::engine {

struct BlockedPatternDiagnosis {
    std::size_t patternIndex = 0;
    std::string pattern;
    // "MISSING_MOLECULE_TYPE", "COMPARTMENT_MISMATCH", "STATE_MISMATCH", "BOND_MISMATCH", "GRAPH_CONSTRAINT"
    std::string reason;
    std::string detail;
};

struct BlockedRuleReport {
    std::size_t ruleIndex = 0;
    std::string ruleName;
    std::vector<BlockedPatternDiagnosis> blockedPatterns;
};

struct RuleBlockerResult {
    std::size_t totalRules = 0;
    std::size_t activeRules = 0;
    std::vector<BlockedRuleReport> blockedRules;

    std::string toJSON() const;
};

struct ProvenanceStep {
    std::size_t reactionIndex = 0;
    std::string ruleName;
    std::vector<std::size_t> reactantSpeciesIndices;
    std::vector<std::size_t> productSpeciesIndices;
    std::size_t depth = 0;
};

struct SpeciesProvenanceResult {
    std::size_t targetSpeciesIndex = 0;
    std::string targetSpeciesName;
    bool reachable = false;
    bool isSeedSpecies = false;
    std::size_t minDepth = 0;
    std::vector<ProvenanceStep> steps;

    std::string toJSON() const;
};

class RuleBlocker {
public:
    // Diagnose every reaction rule that produced 0 concrete reactions in `network`.
    static RuleBlockerResult analyzeBlockedRules(
        const ast::Model& model,
        const GeneratedNetwork& network);

    // Compute minimal-depth synthesis trace from seed species to `targetSpeciesIndex`.
    static SpeciesProvenanceResult traceSpeciesProvenance(
        const GeneratedNetwork& network,
        std::size_t targetSpeciesIndex);
};

} // namespace bng::engine
