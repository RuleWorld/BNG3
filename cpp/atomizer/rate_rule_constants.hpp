#pragma once

#include <string_view>

namespace bng::atomizer {

// Canonical prefixes shared between the BNGL writer and the reverse SBML writer.
inline constexpr std::string_view ASSIGN_RULE_PREFIX = "__assign_rule__";
inline constexpr std::string_view RATE_RULE_PREFIX = "__rate_rule__";
inline constexpr std::string_view RATE_RULE_STATE_PREFIX = "__rate_rule_state__";
inline constexpr std::string_view RATE_RULE_POS_PREFIX = "__rate_rule_pos__";
inline constexpr std::string_view RATE_RULE_NEG_PREFIX = "__rate_rule_neg__";

// Exact Python module symbol aliases from rate_rule_constants.py.
inline constexpr std::string_view ASSIGN_RULE_META_PREFIX = ASSIGN_RULE_PREFIX;
inline constexpr std::string_view RATE_RULE_META_PREFIX = RATE_RULE_PREFIX;
inline constexpr std::string_view SYNTH_RATE_RULE_SPECIES_PREFIX = RATE_RULE_STATE_PREFIX;

inline constexpr std::string_view ALGEBRAIC_RESIDUAL_PREFIX = "__algebraic_residual_";

} // namespace bng::atomizer
