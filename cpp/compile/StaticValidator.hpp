#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "ast/Model.hpp"
#include "compile/Document.hpp"

namespace bng::compile {

struct StaticDiagnostic {
    std::string severity = "warning"; // "error", "warning", "info"
    std::string code;
    std::string stage = "validate"; // "validate" or "mass_balance"
    std::string message;
    std::string suggestion;
    std::string entity;
    bool hasLine = false;
    std::uint32_t line = 0;
    bool hasColumn = false;
    std::uint32_t column = 0;
};

struct StaticValidationOptions {
    bool checkMassBalance = true;
    bool checkObservables = true;
    bool checkParameterMagnitudes = true;
    bool checkDuplicates = true;
    bool checkDanglingBonds = true;
    bool checkSymmetricSites = true;
    bool checkCompartments = true;
};

struct StaticValidationReport {
    std::vector<StaticDiagnostic> diagnostics;
    std::size_t errorCount = 0;
    std::size_t warningCount = 0;
    std::size_t infoCount = 0;

    bool hasErrors() const noexcept { return errorCount > 0; }
};

class StaticValidator {
public:
    static StaticValidationReport validate(
        const ast::Model& model,
        const Document* doc = nullptr,
        const StaticValidationOptions& options = {});
};

} // namespace bng::compile
