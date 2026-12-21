#pragma once

#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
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

/// Normalize a standalone BNGL species/observable pattern so keyword-named
/// molecules and compartments tokenize as STRING for direct `species_def()` /
/// `observable_pattern()` re-parses.
std::string normalizeSpeciesPatternForParser(std::string_view patternText);

/// Remove the internal keyword-mangling prefix from an identifier or pattern.
std::string unmangleKeywordIdentifier(std::string name);
std::string stripKeywordIdentifierPrefix(const std::string& text);

/// Parse a BNGL model from a file path.
std::unique_ptr<ast::Model> parseModelFromFile(const std::string& filePath);

/// Parse a standalone expression string (e.g., for stop_if conditions).
/// Uses the ANTLR grammar's expression rule.
ast::Expression parseExpression(const std::string& exprText);

/// Parse a brace-delimited action map using the action-value grammar while
/// retaining each key and value's source spelling and insertion order.
/// A BNGL `species_def` pattern lowered to its pattern graph, exposed without
/// ANTLR types so callers need not include the generated parser headers.
struct ParsedSpeciesPattern {
    BNGcore::PatternGraph graph;
    std::string compartment;         ///< extractSpeciesCompartment()
    bool compartmentPrefix = false;  ///< isSpeciesCompartmentPrefix()
};

struct SpeciesPatternParseOptions {
    bool treatUnspecifiedBondAsWildcard = false;
    /// Keep ANTLR's default console error listeners on the lexer and parser.
    bool reportSyntaxErrors = true;
    /// Reject input with tokens left after the `species_def` rule.
    bool requireFullInput = false;
};

/// Parse `text` as a `species_def` and build its pattern graph against
/// `model`. Returns std::nullopt on syntax errors (no graph is built);
/// exceptions from pattern-graph construction propagate unchanged.
std::optional<ParsedSpeciesPattern> parseSpeciesPattern(
    const std::string& text, ast::Model& model,
    const SpeciesPatternParseOptions& options = {});

/// ANTLR-free view of a BNGL `observable_pattern`: either a species pattern
/// with an optional stoichiometric quantifier, or a bare molecule name with a
/// quantifier (legacy `R==2` form).
struct ObservablePatternSyntax {
    std::optional<ParsedSpeciesPattern> species;  ///< set for the species_def form
    std::string moleculeName;  ///< bare STRING token text (empty if absent)
    std::string quantity;      ///< INT token text (empty if absent)
    std::string relation;      ///< "==", "!=", ">=", ">", "<=", "<", or empty
};

/// Parse `text` as an `observable_pattern` (keeping ANTLR's console error
/// listeners). Returns std::nullopt on syntax errors. For the species_def form
/// the pattern graph is built against `model` without bond wildcards.
std::optional<ObservablePatternSyntax> parseObservablePatternSyntax(
    const std::string& text, ast::Model& model);

std::vector<std::pair<std::string, std::string>> parseNestedHashEntries(
    const std::string& sourceText);

} // namespace bng::parser
