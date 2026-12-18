#pragma once

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "atomizer/ir.hpp"

namespace bng::atomizer {

struct FastReactionOutcome {
    std::string reaction_id;
    bool reduced = false;
    std::string detail;
    std::string reason;

    bool operator==(const FastReactionOutcome& other) const = default;
};

std::string fast_reaction_rule_description(std::optional<int> level,
                                           std::optional<int> version);

OrderedMap<std::string, FastReactionOutcome> lower_fast_reactions(
    SBMLModel& model,
    bool native_dae_runtime = false,
    OrderedMap<std::string, std::pair<double, double>>* event_affine_source_trajectory = nullptr);

std::vector<SBMLImportWarning> format_fast_reaction_warnings(
    const OrderedMap<std::string, FastReactionOutcome>& outcomes,
    std::optional<int> level,
    std::optional<int> version);

} // namespace bng::atomizer
