#pragma once

#include <string>
#include "ast/Model.hpp"

namespace bng::engine { struct GeneratedNetwork; }

namespace bng::io {

/**
 * BnglWriter - Serialize Model back to BNGL format
 *
 * Reference: BNG2/bng2/Perl2/BNGOutput.pm::writeModel(), writeBNGL()
 */
class BnglWriter {
public:
    struct Options {
        bool includeComments = true;
        bool includeActions = false;
        bool evaluateExpressions = false;
    };

    struct FormatOptions {
        std::size_t indentSize = 2;
        bool alignColumns = true;
        bool preserveComments = true;
        bool collapseBlankLines = true;
    };

    /**
     * Pretty-format raw BNGL source code with consistent block indentation,
     * column alignment, and comment/line-continuation preservation.
     * Guaranteed idempotent: formatSource(formatSource(src)) == formatSource(src).
     */
    static std::string formatSource(
        const std::string& bnglSource
    );

    static std::string formatSource(
        const std::string& bnglSource,
        const FormatOptions& options
    );

    /**
     * Serialize model to BNGL format
     * @param model The AST model to serialize
     * @param network Optional generated network
     * @param options Writer options
     * @return BNGL-formatted string
     */
    static std::string write(
        const ast::Model& model,
        const engine::GeneratedNetwork* network = nullptr
    );

    static std::string write(
        const ast::Model& model,
        const engine::GeneratedNetwork* network,
        const Options& options
    );

private:
    static std::string formatNumber(double value);
    static std::string writeParameters(const ast::Model& model, const Options& opts);
    static std::string writeCompartments(const ast::Model& model, const Options& opts);
    static std::string writeMoleculeTypes(const ast::Model& model, const engine::GeneratedNetwork* network = nullptr);
    static std::string writeSeedSpecies(const ast::Model& model, const engine::GeneratedNetwork* network, const Options& opts);
    static std::string writeObservables(const ast::Model& model);
    static std::string writeFunctions(const ast::Model& model);
    // Energy and barrier patterns must be written before the reaction rules
    // that reference them, and barrier patterns must follow energy patterns:
    // a barrier is only legal in a model that has a dG for it to modify.
    static std::string writeEnergyPatterns(const ast::Model& model);
    static std::string writeBarrierPatterns(const ast::Model& model);
    static std::string writeReactionRules(const ast::Model& model, const engine::GeneratedNetwork* network = nullptr);
    static std::string writeEvents(const ast::Model& model);
    static std::string writeProtocol(const ast::Model& model);
    static std::string writeActions(const ast::Model& model);
};

} // namespace bng::io
