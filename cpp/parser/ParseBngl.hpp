#pragma once

#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "ast/Model.hpp"

namespace bng::parser {

/// Raised when the BNGL grammar reports syntax errors. The count is carried so
/// each entry point can phrase its own diagnostic instead of the shared parse
/// function guessing at one; every other parse failure (a malformed barrier
/// block, an unresolvable driven_by() expression) is a plain std::runtime_error
/// and passes through untouched.
class BNGSyntaxError : public std::runtime_error {
public:
    BNGSyntaxError(std::size_t errorCount, std::string sourceName);

    std::size_t errorCount() const { return errorCount_; }
    const std::string& sourceName() const { return sourceName_; }

private:
    std::size_t errorCount_;
    std::string sourceName_;
};

/// The single BNGL parse pipeline: normalize, visit, finalize thermodynamic
/// metadata, capture parameter comments. Every entry point — parseModel,
/// parseModelFromFile, the CLI, and the Python `parse_file` / `parse_string`
/// bindings — must go through it, because a post-visit step that one of them
/// skips is a construct that silently disappears for that caller only.
/// `sourceName` is used only to label diagnostics; throws BNGSyntaxError when
/// the grammar reports syntax errors.
std::unique_ptr<ast::Model> parseModelSource(const std::string& sourceText,
                                             const std::string& sourceName);

std::unique_ptr<ast::Model> parseModel(const std::string& sourceText);

/// Normalize legacy BNGL spellings before the generated parser sees them.
std::string normalizeBNGLSource(const std::string& sourceText);

/// Parse a BNGL model from a file path.
std::unique_ptr<ast::Model> parseModelFromFile(const std::string& filePath);

/// Parse a standalone expression string (e.g., for stop_if conditions).
/// Uses the ANTLR grammar's expression rule.
ast::Expression parseExpression(const std::string& exprText);

/// Parse a brace-delimited action map using the action-value grammar while
/// retaining each key and value's source spelling and insertion order.
std::vector<std::pair<std::string, std::string>> parseNestedHashEntries(
    const std::string& sourceText);

} // namespace bng::parser
