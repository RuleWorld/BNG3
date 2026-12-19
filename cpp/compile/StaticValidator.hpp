#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "ast/Model.hpp"
#include "ast/RxnList.hpp"
#include "ast/SpeciesList.hpp"
#include "compile/Document.hpp"

namespace bng::compile {

struct MassBalanceIssue {
    std::string ruleName;
    std::string issue;
    std::string severity = "warning"; // "warning" or "error"
    std::string source = "rule";      // "rule" or "reaction"
    std::map<std::string, int> deltas; // moleculeName -> productCount - reactantCount
};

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

    // Check molecule-level stoichiometry balance across reaction rules and,
    // when provided, expanded network reactions (ignoring null species '0').
    static std::vector<MassBalanceIssue> checkMassBalance(
        const ast::Model& model,
        const ast::SpeciesList* species = nullptr,
        const ast::RxnList* reactions = nullptr);
};

} // namespace bng::compile
