#include "analysis/FimAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "io/JsonUtils.hpp"

namespace bng::analysis {

namespace {

std::vector<double> evaluateObservableVector(
    ast::Model& model,
    const engine::GeneratedNetwork& network,
    const engine::OdeOptions& odeOpts,
    const std::vector<std::size_t>& obsIndices,
    bool fallbackToSpecies) {
    engine::GeneratedNetwork netCopy = network;
    netCopy.resetSimulationSession();
    engine::OdeIntegrator integrator(model, netCopy);
    const auto res = integrator.integrate(odeOpts);
    std::vector<double> out;
    if (fallbackToSpecies) {
        const std::size_t nS = network.species.size();
        out.reserve(res.concentrations.size() * nS);
        for (const auto& row : res.concentrations) {
            for (std::size_t j = 0; j < nS; ++j) {
                out.push_back(j < row.size() ? row[j] : 0.0);
            }
        }
    } else {
        out.reserve(res.observables.size() * obsIndices.size());
        for (const auto& row : res.observables) {
            for (const std::size_t idx : obsIndices) {
                out.push_back(idx < row.size() ? row[idx] : 0.0);
            }
        }
    }
    return out;
}

engine::GeneratedNetwork cloneNetworkWithRefreshedSeeds(
    const ast::Model& model,
    const engine::GeneratedNetwork& baseNetwork) {
    engine::GeneratedNetwork copy = baseNetwork;
    const auto& seeds = model.getSeedSpecies();
    for (std::size_t k = 0; k < seeds.size() && k < copy.seedSpeciesIndices.size(); ++k) {
        const std::size_t spIdx = copy.seedSpeciesIndices[k];
        if (spIdx < copy.species.size()) {
            const double amt = seeds[k].getAmount().evaluate([&](const std::string& name) {
                return model.getParameters().evaluate(name);
            }, 0.0);
            if (std::isfinite(amt)) {
                copy.species.get(spIdx).setAmount(amt);
            }
        }
    }
    return copy;
}

} // namespace

FimResult FimAnalyzer::analyze(
    ast::Model& model,
    const engine::GeneratedNetwork& network,
    const FimOptions& options) {
    std::vector<std::string> paramNames = options.parameterNames;
    if (paramNames.empty()) {
        for (const auto& p : model.getParameters().all()) {
            if (!model.getParameters().isTimeDependent(p.getName())) {
                paramNames.push_back(p.getName());
            }
        }
    }
    if (paramNames.empty()) {
        throw std::runtime_error("FimAnalyzer: no parameters available for sensitivity analysis");
    }

    const auto& modelObs = model.getObservables();
    bool fallbackToSpecies = modelObs.empty() && options.observableNames.empty();
    std::vector<std::string> obsNames;
    std::vector<std::size_t> obsIndices;
    if (!fallbackToSpecies) {
        if (options.observableNames.empty()) {
            for (std::size_t i = 0; i < modelObs.size(); ++i) {
                obsNames.push_back(modelObs[i].getName());
                obsIndices.push_back(i);
            }
        } else {
            for (const auto& name : options.observableNames) {
                bool found = false;
                for (std::size_t i = 0; i < modelObs.size(); ++i) {
                    if (modelObs[i].getName() == name) {
                        obsNames.push_back(name);
                        obsIndices.push_back(i);
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    throw std::runtime_error("FimAnalyzer: unknown observable '" + name + "'");
                }
            }
        }
    } else {
        for (std::size_t i = 0; i < network.species.size(); ++i) {
            obsNames.push_back(network.species.get(i).canonicalName());
        }
    }

    // Save original baseline parameters so model expression/unit is always restored
    std::vector<double> origValues(paramNames.size(), 0.0);
    std::vector<ast::Parameter> origParams;
    origParams.reserve(paramNames.size());
    for (std::size_t j = 0; j < paramNames.size(); ++j) {
        if (!model.getParameters().contains(paramNames[j])) {
            throw std::runtime_error("FimAnalyzer: unknown parameter '" + paramNames[j] + "'");
        }
        origParams.push_back(model.getParameters().get(paramNames[j]));
        origValues[j] = model.getParameters().evaluate(paramNames[j]);
    }

    struct ParamGuard {
        ast::Model& m;
        const std::vector<ast::Parameter>& params;
        ~ParamGuard() {
            for (const auto& p : params) {
                m.getParameters().add(p);
            }
            m.getParameters().evaluateAll();
            m.refreshParameterDependentCompartments();
        }
    } guard{model, origParams};

    engine::OdeOptions simOpts = options.odeOptions;
    if (simOpts.method == "euler") simOpts.method = "cvode";
    simOpts.isolatedTrajectory = false;

    const std::vector<double> yBase = evaluateObservableVector(
        model, network, simOpts, obsIndices, fallbackToSpecies);
    const std::size_t nObs = yBase.size();
    const std::size_t P = paramNames.size();

    DenseMatrix J(nObs, P, 0.0);
    for (std::size_t j = 0; j < P; ++j) {
        const double theta0 = origValues[j];
        const double h = std::max(options.absStep, options.relStep * std::abs(theta0));

        model.getParameters().add(ast::Parameter(paramNames[j], ast::Expression::number(theta0 + h)));
        model.getParameters().evaluateAll();
        model.refreshParameterDependentCompartments();
        const auto netPlus = cloneNetworkWithRefreshedSeeds(model, network);
        const auto yPlus = evaluateObservableVector(
            model, netPlus, simOpts, obsIndices, fallbackToSpecies);

        model.getParameters().add(ast::Parameter(paramNames[j], ast::Expression::number(theta0 - h)));
        model.getParameters().evaluateAll();
        model.refreshParameterDependentCompartments();
        const auto netMinus = cloneNetworkWithRefreshedSeeds(model, network);
        const auto yMinus = evaluateObservableVector(
            model, netMinus, simOpts, obsIndices, fallbackToSpecies);

        model.getParameters().add(origParams[j]);
        model.getParameters().evaluateAll();
        model.refreshParameterDependentCompartments();

        for (std::size_t i = 0; i < nObs; ++i) {
            double deriv = (yPlus[i] - yMinus[i]) / (2.0 * h);
            if (options.logParameters) {
                deriv *= theta0;
            }
            if (options.scaleByObservableValues && std::abs(yBase[i]) > 1e-12) {
                deriv /= std::abs(yBase[i]);
            }
            J(i, j) = std::isfinite(deriv) ? deriv : 0.0;
        }
    }

    std::vector<std::string> labels;
    labels.reserve(nObs);
    const std::size_t nT = (obsNames.empty()) ? 0 : (nObs / obsNames.size());
    for (std::size_t t = 0; t < nT; ++t) {
        for (const auto& oname : obsNames) {
            labels.push_back(oname + "@step" + std::to_string(t));
        }
    }

    return analyzeJacobian(J, paramNames, labels, options);
}

FimResult FimAnalyzer::analyzeJacobian(
    const DenseMatrix& jacobian,
    const std::vector<std::string>& parameterNames,
    const std::vector<std::string>& observationLabels,
    const FimOptions& options) {
    FimResult res;
    res.parameterNames = parameterNames;
    res.observationLabels = observationLabels;
    res.jacobian = jacobian;

    const std::size_t nObs = jacobian.rows;
    const std::size_t P = jacobian.cols;
    res.fisherMatrix = DenseMatrix(P, P, 0.0);
    res.covarianceMatrix = DenseMatrix(P, P, 0.0);
    res.correlationMatrix = DenseMatrix::identity(P);
    res.paramStdErrors.assign(P, std::numeric_limits<double>::infinity());
    res.vif.assign(P, std::numeric_limits<double>::infinity());

    if (P == 0) return res;

    // FIM = J^T * J
    res.fisherMatrix = jacobian.transpose().matmul(jacobian);
    // Symmetrize cleanly
    for (std::size_t i = 0; i < P; ++i) {
        for (std::size_t j = i + 1; j < P; ++j) {
            const double avg = 0.5 * (res.fisherMatrix(i, j) + res.fisherMatrix(j, i));
            res.fisherMatrix(i, j) = res.fisherMatrix(j, i) = avg;
        }
    }

    const auto eig = DenseLinAlg::jacobiEigen(res.fisherMatrix);
    res.eigenvalues = eig.eigenvalues;
    res.eigenvectors = eig.eigenvectors;

    const double maxEig = res.eigenvalues.empty() ? 0.0 : std::max(0.0, res.eigenvalues.front());
    const double minEig = res.eigenvalues.empty() ? 0.0 : std::max(0.0, res.eigenvalues.back());
    const double eigThreshold = options.rankTol * std::max(1.0, maxEig);

    res.rank = 0;
    double det = 1.0;
    for (const double lam : res.eigenvalues) {
        if (lam > eigThreshold) ++res.rank;
        det *= std::max(0.0, lam);
    }
    res.determinant = det;

    if (maxEig == 0.0 || res.rank == 0) {
        res.conditionNumber = std::numeric_limits<double>::infinity();
        res.regularizedConditionNumber = 1.0;
    } else {
        res.conditionNumber = (minEig > 1e-300)
            ? (maxEig / minEig)
            : std::numeric_limits<double>::infinity();
        res.regularizedConditionNumber =
            (maxEig + options.regularization) / (minEig + options.regularization);
    }

    // Covariance via spectral pseudoinverse / regularized inverse when zero-rank or near-singular
    for (std::size_t i = 0; i < P; ++i) {
        for (std::size_t j = 0; j < P; ++j) {
            double cov = 0.0;
            for (std::size_t k = 0; k < P; ++k) {
                const double lam = std::max(0.0, res.eigenvalues[k]);
                const double invLam = (lam > eigThreshold)
                    ? (1.0 / lam)
                    : (1.0 / (lam + options.regularization));
                cov += res.eigenvectors(i, k) * invLam * res.eigenvectors(j, k);
            }
            res.covarianceMatrix(i, j) = cov;
        }
    }

    for (std::size_t i = 0; i < P; ++i) {
        const double v = res.covarianceMatrix(i, i);
        res.paramStdErrors[i] = (std::isfinite(v) && v >= 0.0) ? std::sqrt(v) : 0.0;
    }
    for (std::size_t i = 0; i < P; ++i) {
        for (std::size_t j = 0; j < P; ++j) {
            if (i == j) {
                res.correlationMatrix(i, j) = 1.0;
            } else {
                const double denom = res.paramStdErrors[i] * res.paramStdErrors[j];
                res.correlationMatrix(i, j) = (denom > 1e-30)
                    ? std::clamp(res.covarianceMatrix(i, j) / denom, -1.0, 1.0)
                    : 0.0;
            }
        }
    }

    // VIF = diagonal of inverse correlation matrix
    DenseMatrix corrReg = res.correlationMatrix;
    for (std::size_t i = 0; i < P; ++i) {
        corrReg(i, i) += 1e-12;
    }
    DenseMatrix corrInv;
    if (DenseLinAlg::invertMatrix(corrReg, corrInv)) {
        for (std::size_t i = 0; i < P; ++i) {
            res.vif[i] = std::max(1.0, corrInv(i, i));
        }
    }

    // Scale-invariant normalized Gram matrix G_norm = J_norm^T * J_norm
    std::vector<double> colNorms(P, 0.0);
    DenseMatrix Jnorm(nObs, P, 0.0);
    for (std::size_t j = 0; j < P; ++j) {
        double ss = 0.0;
        for (std::size_t i = 0; i < nObs; ++i) {
            ss += jacobian(i, j) * jacobian(i, j);
        }
        colNorms[j] = std::sqrt(ss);
        if (colNorms[j] > 1e-15) {
            for (std::size_t i = 0; i < nObs; ++i) {
                Jnorm(i, j) = jacobian(i, j) / colNorms[j];
            }
        } else if (j < parameterNames.size()) {
            res.unidentifiableParameters.push_back(parameterNames[j]);
        }
    }

    DenseMatrix Gnorm = Jnorm.transpose().matmul(Jnorm);
    for (std::size_t i = 0; i < P; ++i) {
        for (std::size_t j = i + 1; j < P; ++j) {
            const double avg = 0.5 * (Gnorm(i, j) + Gnorm(j, i));
            Gnorm(i, j) = Gnorm(j, i) = avg;
        }
    }
    const auto normEig = DenseLinAlg::jacobiEigen(Gnorm);
    res.normalizedEigenvalues = normEig.eigenvalues;

    for (std::size_t k = 0; k < P; ++k) {
        if (normEig.eigenvalues[k] < options.nullspaceTol) {
            std::vector<double> vec(P, 0.0);
            for (std::size_t i = 0; i < P; ++i) {
                vec[i] = normEig.eigenvectors(i, k);
            }
            res.nullspaceVectors.push_back(std::move(vec));
        }
    }

    return res;
}

std::string FimResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"parameterNames\": [";
    for (std::size_t i = 0; i < parameterNames.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << "\"" << io::escapeJsonString(parameterNames[i]) << "\"";
    }
    oss << "],\n";
    oss << "  \"rank\": " << rank << ",\n";
    oss << "  \"conditionNumber\": " << io::formatJsonDouble(conditionNumber) << ",\n";
    oss << "  \"regularizedConditionNumber\": " << io::formatJsonDouble(regularizedConditionNumber) << ",\n";
    oss << "  \"determinant\": " << io::formatJsonDouble(determinant) << ",\n";
    oss << "  \"eigenvalues\": [";
    for (std::size_t i = 0; i < eigenvalues.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(eigenvalues[i]);
    }
    oss << "],\n";
    oss << "  \"paramStdErrors\": [";
    for (std::size_t i = 0; i < paramStdErrors.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(paramStdErrors[i]);
    }
    oss << "],\n";
    oss << "  \"unidentifiableParameters\": [";
    for (std::size_t i = 0; i < unidentifiableParameters.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << "\"" << io::escapeJsonString(unidentifiableParameters[i]) << "\"";
    }
    oss << "],\n";
    oss << "  \"nullspaceDim\": " << nullspaceVectors.size() << "\n";
    oss << "}\n";
    return oss.str();
}

} // namespace bng::analysis
