#pragma once

#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

#include "atomizer/ir.hpp"
#include "atomizer/structures.hpp"

namespace bng::atomizer {

struct ComponentGroup {
    std::string name;
    std::string molecule;
    std::vector<std::string> states;
    std::vector<Species> patterns;
};

struct TransformationCenter {
    std::string action;
    std::string site1;
    std::string site2;
    std::vector<std::string> molecules;
};

struct TransformationContext {
    std::vector<Species> patterns;
    std::vector<std::string> modifiers;
};

struct RuleGrouping {
    TransformationCenter center;
    TransformationContext context;
    std::string rate;
    std::vector<Rule> rules;
};

struct StateTransition {
    std::string from_state;
    std::string to_state;
    std::string molecule;
    std::string component;
    std::string rate;
    Rule rule;
};

struct StateTransitionDiagram {
    std::set<std::string> states;
    std::vector<StateTransition> transitions;
    std::string initial_state = "0";
};

struct RateLawAnalysis {
    int order = 0;
    bool mass_action = false;
    std::optional<std::string> rate_constant;
};

struct RulifyDetailedResult {
    std::vector<std::string> rules;
    std::vector<std::string> collapsed_rules;
    std::size_t input_count = 0;
    std::size_t output_count = 0;
    OrderedMap<std::string, std::vector<std::string>> reaction_center_groups;
    OrderedMap<std::string, std::vector<std::string>> redundant_rules;
    StateTransitionDiagram state_transition_diagram;
    std::vector<std::string> parameters;
};

StateTransitionDiagram build_state_transition_diagram(
    const std::vector<Rule>& rules,
    std::string_view molecule_name,
    std::string_view component_name);

TransformationCenter extract_transformation_center(const Rule& rule);
TransformationContext extract_transformation_context(const Rule& rule);
bool species_equal(const Species& first, const Species& second);

OrderedMap<std::string, std::vector<Rule>> group_by_reaction_center(
    const std::vector<Rule>& rules);

OrderedMap<std::string, std::vector<Rule>> find_redundant_rules(
    const std::vector<Rule>& rules);

std::vector<Rule> collapse_redundant_rules(const std::vector<Rule>& rules);

std::set<std::string> extract_parameters(const std::vector<Rule>& rules);

RateLawAnalysis analyze_rate_law(
    std::string_view rate,
    const std::vector<std::string>& reactant_species);

Rule parse_bngl_rule(std::string_view rule_str);

RulifyDetailedResult rulify_rules_detailed(
    const std::vector<Rule>& rules,
    std::string_view molecule_name = "",
    std::string_view component_name = "");

RulifyDetailedResult rulify_bngl_detailed(
    const std::vector<std::string>& rules_bngl,
    std::string_view molecule_name = "",
    std::string_view component_name = "");

RulifyOutput rulify(
    const std::vector<std::string>& rules_bngl,
    const std::string& molecule_name = "",
    const std::string& component_name = "");

} // namespace bng::atomizer
