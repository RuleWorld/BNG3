#pragma once

#include <complex>
#include <cstddef>
#include <string>
#include <vector>

namespace bng::ast { class Model; }
namespace bng::engine { struct GeneratedNetwork; }

namespace bng::analysis {

struct QssaOptions {
    double tEnd = 20.0;
    std::size_t nSteps = 50;
    double minTimescaleGap = 10.0;      // minimum |Re(lambda_fast)| / |Re(lambda_slow)|
    double maxAllowedRelativeError = 0.05;
    double transientSkipFraction = 0.1; // skip initial transient [0, frac*tEnd] in error certificate
    double jacobianStep = 1e-6;
    double conservationTol = 1e-10;
};

struct QssaResult {
    bool accepted = false;
    std::string rejectionReason;
    std::size_t fullDim = 0;
    std::size_t reducedDim = 0;
    double timescaleGapRatio = 1.0;
    double maxRelativeError = 0.0;
    double maxAbsoluteError = 0.0;
    std::vector<std::size_t> fastSpeciesIndices;
    std::vector<std::string> fastSpeciesNames;
    std::vector<std::size_t> slowSpeciesIndices;
    std::vector<std::string> slowSpeciesNames;
    std::vector<std::complex<double>> eigenvalues;

    std::string toJSON() const;
};

class QssaReducer {
public:
    static QssaResult reduce(
        const ast::Model& model,
        const engine::GeneratedNetwork& network,
        const QssaOptions& options = {});
};

} // namespace bng::analysis
