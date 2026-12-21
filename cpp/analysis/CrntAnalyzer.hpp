#pragma once

#include <cstddef>
#include <map>
#include <string>
#include <vector>

#include "analysis/DenseLinAlg.hpp"

namespace bng::ast { class Model; }
namespace bng::engine { struct GeneratedNetwork; }

namespace bng::analysis {

struct CrntOptions {
    bool includeConstantSpecies = false;
    double zeroRateTol = 0.0;
    double rankTol = 1e-10;
};

struct CrntComplex {
    std::size_t index = 0;
    std::string label;
    std::map<std::size_t, int> stoichiometry; // speciesIndex -> multiplicity
};

struct CrntEdge {
    std::size_t reactionIndex = 0;
    std::size_t sourceComplex = 0;
    std::size_t targetComplex = 0;
    double rateConstant = 0.0;
    std::string ruleName;
};

struct CrntResult {
    bool eligibleForDynamicalTheorem = true;
    std::string ineligibilityReason;

    bool includeConstantSpecies = false;
    std::size_t numDynamicSpecies = 0;
    std::size_t numComplexes = 0;
    std::size_t numLinkageClasses = 0;
    std::size_t numStrongLinkageClasses = 0;
    std::size_t numTerminalStrongLinkageClasses = 0;
    std::size_t stoichRank = 0;
    long deficiency = 0;
    bool isWeaklyReversible = false;
    bool isReversible = false;

    std::string deficiencyZeroVerdict; // "UNIQUE_POSITIVE_EQUILIBRIUM_STABLE", "NO_POSITIVE_EQUILIBRIUM_OR_UNSTABLE", "INELIGIBLE", "NOT_APPLICABLE"
    std::string deficiencyOneVerdict;  // "UNIQUE_POSITIVE_EQUILIBRIUM", "MULTISTABILITY_POSSIBLE", "NOT_APPLICABLE", "INELIGIBLE"

    std::vector<CrntComplex> complexes;
    std::vector<CrntEdge> activeEdges;
    std::vector<std::size_t> inactiveReactionIndices;
    std::vector<std::vector<std::size_t>> linkageClasses;
    std::vector<std::vector<std::size_t>> strongLinkageClasses;
    std::vector<std::size_t> linkageDeficiencies;
    DenseMatrix conservationLaws;

    std::string toJSON() const;
};

struct ConservationLawEntry {
    std::vector<std::pair<std::string, double>> terms;
    std::vector<double> weights;
    double conservedTotal = 0.0;
    std::string expression;
};

struct ConservationLawsResult {
    std::vector<std::string> speciesNames;
    std::size_t numDynamicSpecies = 0;
    std::size_t stoichRank = 0;
    std::size_t numLaws = 0;
    DenseMatrix lawMatrix;
    std::vector<ConservationLawEntry> laws;

    std::string toJSON() const;
};

class CrntAnalyzer {
public:
    static CrntResult analyze(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        const CrntOptions& options = {});

    static ConservationLawsResult analyzeConservationLaws(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        const CrntOptions& options = {});
};

} // namespace bng::analysis
