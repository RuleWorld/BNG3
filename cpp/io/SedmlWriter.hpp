#pragma once

#include <optional>
#include <string>
#include <vector>

#include "ast/Model.hpp"

namespace bng::io {

struct SedmlOptions {
    std::string modelName;
    std::string modelSource = "model.bngl";
    std::string modelLanguage = "urn:sedml:language:bngl";
    std::string method = "ode"; // "ode", "cvode", "ssa", "nf", "nfsim"
    double tStart = 0.0;
    double tEnd = 100.0;
    int nSteps = 100;
    std::vector<std::string> observables; // empty => all model observables
    std::optional<double> atol;
    std::optional<double> rtol;
};

/**
 * SedmlWriter - Export simulation experiment description in SED-ML L1V4 XML.
 *
 * Maps simulation methods to KiSAO identifiers:
 * - ode / cvode -> KISAO:0000019 (CVODE)
 * - ssa         -> KISAO:0000029 (Gillespie direct method)
 * - nf / nfsim  -> KISAO:0000263 (NFsim)
 */
class SedmlWriter {
public:
    static std::string write(const ast::Model& model, const SedmlOptions& options = {});
    static std::string kisaoForMethod(const std::string& method);
};

} // namespace bng::io
