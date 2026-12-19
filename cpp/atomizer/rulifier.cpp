#include "atomizer/rulifier.hpp"

#include <algorithm>
#include <cctype>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include "atomizer/math_expr.hpp"

namespace bng::atomizer {

namespace {

bool is_ascii_space(unsigned char c) noexcept {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v';
}

bool is_ident_start(unsigned char c) noexcept {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

bool is_ident_char(unsigned char c) noexcept {
    return is_ident_start(c) || (c >= '0' && c <= '9');
}

std::string_view trim_sv(std::string_view s) noexcept {
    while (!s.empty() && is_ascii_space(static_cast<unsigned char>(s.front()))) {
        s.remove_prefix(1);
    }
    while (!s.empty() && is_ascii_space(static_cast<unsigned char>(s.back()))) {
        s.remove_suffix(1);
    }
    return s;
}

std::string ascii_lower(std::string_view s) {
    std::string out;
    out.reserve(s.size());
    for (unsigned char c : s) {
        out.push_back(static_cast<char>(std::tolower(c)));
    }
    return out;
}

bool contains_str(const std::vector<std::string>& items, std::string_view value) noexcept {
    for (const auto& item : items) {
        if (item == value) return true;
    }
    return false;
}

std::string json_str_list(const std::vector<std::string>& items) {
    std::string out = "[";
    for (std::size_t i = 0; i < items.size(); ++i) {
        if (i > 0) out.push_back(',');
        out += json_escape(items[i]);
    }
    out.push_back(']');
    return out;
}

std::optional<std::pair<std::string, std::string>> parse_action_site(
    std::string_view site_id,
    const std::vector<Species>& patterns) {
    for (const auto& pattern : patterns) {
        for (const auto& molecule : pattern.molecules) {
            for (const auto& component : molecule.components) {
                if (component.idx == site_id) {
                    return std::make_pair(molecule.name, component.name);
                }
            }
        }
    }
    return std::nullopt;
}

std::optional<std::string> find_component_state(
    const std::vector<Species>& patterns,
    std::string_view molecule_name,
    std::string_view component_name) {
    for (const auto& pattern : patterns) {
        for (const auto& molecule : pattern.molecules) {
            if (molecule.name != molecule_name) continue;
            for (const auto& component : molecule.components) {
                if (component.name == component_name) {
                    if (!component.active_state.empty()) {
                        return component.active_state;
                    }
                    return std::nullopt;
                }
            }
        }
    }
    return std::nullopt;
}

struct StateChangeDiff {
    std::string molecule;
    std::string component;
    std::string reactant_state;
    std::string product_state;
};

struct BondChangeDiff {
    std::string molecule;
    std::string component;
    std::vector<std::string> reactant_bonds;
    std::vector<std::string> product_bonds;
};

std::vector<StateChangeDiff> rule_state_changes(const Rule& rule) {
    std::vector<StateChangeDiff> changes;
    const std::size_t pat_count = std::min(rule.reactants.size(), rule.products.size());
    for (std::size_t pi = 0; pi < pat_count; ++pi) {
        const auto& r_pat = rule.reactants[pi];
        const auto& p_pat = rule.products[pi];
        const std::size_t mol_count = std::min(r_pat.molecules.size(), p_pat.molecules.size());
        for (std::size_t mi = 0; mi < mol_count; ++mi) {
            const auto& r_mol = r_pat.molecules[mi];
            const auto& p_mol = p_pat.molecules[mi];
            if (r_mol.name != p_mol.name) continue;
            std::unordered_map<std::string, const Component*> p_by_name;
            for (const auto& comp : p_mol.components) {
                p_by_name[comp.name] = &comp;
            }
            for (const auto& r_comp : r_mol.components) {
                auto it = p_by_name.find(r_comp.name);
                if (it == p_by_name.end()) continue;
                const Component* p_comp = it->second;
                if (r_comp.active_state != p_comp->active_state) {
                    changes.push_back(StateChangeDiff{
                        r_mol.name,
                        r_comp.name,
                        r_comp.active_state,
                        p_comp->active_state,
                    });
                }
            }
        }
    }
    return changes;
}

std::vector<BondChangeDiff> rule_bond_changes(const Rule& rule) {
    std::vector<BondChangeDiff> changes;
    const std::size_t pat_count = std::min(rule.reactants.size(), rule.products.size());
    for (std::size_t pi = 0; pi < pat_count; ++pi) {
        const auto& r_pat = rule.reactants[pi];
        const auto& p_pat = rule.products[pi];
        const std::size_t mol_count = std::min(r_pat.molecules.size(), p_pat.molecules.size());
        for (std::size_t mi = 0; mi < mol_count; ++mi) {
            const auto& r_mol = r_pat.molecules[mi];
            const auto& p_mol = p_pat.molecules[mi];
            if (r_mol.name != p_mol.name) continue;
            std::unordered_map<std::string, const Component*> p_by_name;
            for (const auto& comp : p_mol.components) {
                p_by_name[comp.name] = &comp;
            }
            for (const auto& r_comp : r_mol.components) {
                auto it = p_by_name.find(r_comp.name);
                if (it == p_by_name.end()) continue;
                const Component* p_comp = it->second;
                if (r_comp.bonds != p_comp->bonds) {
                    changes.push_back(BondChangeDiff{
                        r_mol.name,
                        r_comp.name,
                        r_comp.bonds,
                        p_comp->bonds,
                    });
                }
            }
        }
    }
    return changes;
}

std::string transformation_center_key(const TransformationCenter& center) {
    std::string out = "{\"action\":";
    out += json_escape(center.action);
    out += ",\"site1\":";
    out += json_escape(center.site1);
    out += ",\"site2\":";
    out += json_escape(center.site2);
    out += ",\"molecules\":";
    out += json_str_list(center.molecules);
    out.push_back('}');
    return out;
}

std::string rule_redundancy_signature(const Rule& rule) {
    TransformationContext context = extract_transformation_context(rule);

    std::string out = "{\"actions\":[";
    for (std::size_t i = 0; i < rule.actions.size(); ++i) {
        if (i > 0) out.push_back(',');
        out.push_back('[');
        out += json_escape(rule.actions[i].action);
        out.push_back(',');
        out += json_escape(rule.actions[i].site1);
        out.push_back(',');
        out += json_escape(rule.actions[i].site2);
        out.push_back(']');
    }
    out += "],\"arity\":[";
    out += std::to_string(rule.reactants.size());
    out.push_back(',');
    out += std::to_string(rule.products.size());
    out += "],\"bidirectional\":";
    out += (rule.bidirectional ? "true" : "false");
    out += ",\"rates\":[";
    for (std::size_t i = 0; i < rule.rates.size(); ++i) {
        if (i > 0) out.push_back(',');
        out += json_escape(trim_sv(rule.rates[i]));
    }
    out += "],\"state_changes\":[";
    auto sc = rule_state_changes(rule);
    for (std::size_t i = 0; i < sc.size(); ++i) {
        if (i > 0) out.push_back(',');
        out.push_back('[');
        out += json_escape(sc[i].molecule);
        out.push_back(',');
        out += json_escape(sc[i].component);
        out.push_back(',');
        out += json_escape(sc[i].reactant_state);
        out.push_back(',');
        out += json_escape(sc[i].product_state);
        out.push_back(']');
    }
    out += "],\"bond_changes\":[";
    auto bc = rule_bond_changes(rule);
    for (std::size_t i = 0; i < bc.size(); ++i) {
        if (i > 0) out.push_back(',');
        out.push_back('[');
        out += json_escape(bc[i].molecule);
        out.push_back(',');
        out += json_escape(bc[i].component);
        out.push_back(',');
        out += json_str_list(bc[i].reactant_bonds);
        out.push_back(',');
        out += json_str_list(bc[i].product_bonds);
        out.push_back(']');
    }
    out += "],\"context\":";
    std::vector<std::string> ctx_strs;
    ctx_strs.reserve(context.patterns.size());
    for (const auto& p : context.patterns) {
        ctx_strs.push_back(p.to_string());
    }
    std::sort(ctx_strs.begin(), ctx_strs.end());
    out += json_str_list(ctx_strs);
    out.push_back('}');
    return out;
}

Species generalize_species(
    const std::vector<Species>& patterns,
    const std::set<std::pair<std::string, std::string>>& protected_sites) {
    if (patterns.empty()) {
        return Species{};
    }
    Species base_pattern = patterns.front().copy();
    std::unordered_map<std::string, std::unordered_map<std::string, std::set<std::string>>> states;
    for (const auto& pattern : patterns) {
        for (const auto& molecule : pattern.molecules) {
            auto& mol_states = states[molecule.name];
            for (const auto& component : molecule.components) {
                if (!component.active_state.empty()) {
                    mol_states[component.name].insert(component.active_state);
                }
            }
        }
    }
    for (auto& molecule : base_pattern.molecules) {
        auto mol_it = states.find(molecule.name);
        if (mol_it == states.end()) continue;
        for (auto& component : molecule.components) {
            if (protected_sites.count({molecule.name, component.name}) > 0) {
                continue;
            }
            auto comp_it = mol_it->second.find(component.name);
            if (comp_it != mol_it->second.end() && comp_it->second.size() > 1) {
                component.active_state.clear();
            }
        }
    }
    return base_pattern;
}

Rule generalize_rule(const std::vector<const Rule*>& rules) {
    if (rules.empty()) {
        return Rule{};
    }
    const Rule& base_rule = *rules.front();
    std::set<std::pair<std::string, std::string>> protected_sites;
    for (const Rule* rule : rules) {
        for (const auto& diff : rule_state_changes(*rule)) {
            protected_sites.emplace(diff.molecule, diff.component);
        }
        for (const auto& action : rule->actions) {
            if (action.action == "StateChange") {
                auto site_info = parse_action_site(action.site1, rule->reactants);
                if (site_info.has_value()) {
                    protected_sites.insert(*site_info);
                }
            }
        }
    }

    Rule generalized(base_rule.label + "_generalized");
    for (std::size_t index = 0; index < base_rule.reactants.size(); ++index) {
        std::vector<Species> ith_reactants;
        for (const Rule* rule : rules) {
            if (index < rule->reactants.size()) {
                ith_reactants.push_back(rule->reactants[index]);
            }
        }
        generalized.add_reactant(generalize_species(ith_reactants, protected_sites));
    }
    for (std::size_t index = 0; index < base_rule.products.size(); ++index) {
        std::vector<Species> ith_products;
        for (const Rule* rule : rules) {
            if (index < rule->products.size()) {
                ith_products.push_back(rule->products[index]);
            }
        }
        generalized.add_product(generalize_species(ith_products, protected_sites));
    }
    for (const auto& rate : base_rule.rates) {
        generalized.add_rate(rate);
    }
    generalized.bidirectional = base_rule.bidirectional;
    generalized.actions = base_rule.actions;
    return generalized;
}

const std::unordered_set<std::string>& reserved_rate_words() {
    static const std::unordered_set<std::string> kWords = {
        "if", "then", "else", "ln", "log", "exp", "sin",
        "cos", "tan", "sqrt", "abs", "min", "max",
    };
    return kWords;
}

void collect_mult_factors(const MathExprPtr& node, std::vector<MathExprPtr>& out) {
    if (!node) return;
    if (const auto* bin = std::get_if<BinOpExpr>(&node->node)) {
        if (bin->op == BinOpKind::Mul) {
            collect_mult_factors(bin->left, out);
            collect_mult_factors(bin->right, out);
            return;
        }
    }
    out.push_back(node);
}

bool expr_contains_reactant(const MathExprPtr& node,
                            const std::unordered_set<std::string>& reactant_set) {
    if (!node) return false;
    bool found = false;
    std::set<std::string> syms;
    collect_symbols(node, syms);
    for (const auto& s : syms) {
        if (reactant_set.count(s) > 0) {
            found = true;
            break;
        }
    }
    return found;
}

std::vector<std::string_view> split_top_level(std::string_view value, char sep) {
    std::vector<std::string_view> out;
    std::size_t start = 0;
    int depth = 0;
    for (std::size_t i = 0; i < value.size(); ++i) {
        char c = value[i];
        if (c == '(') ++depth;
        else if (c == ')') depth = std::max(0, depth - 1);
        else if (c == sep && depth == 0) {
            out.push_back(value.substr(start, i - start));
            start = i + 1;
        }
    }
    out.push_back(value.substr(start));
    return out;
}

std::vector<Action> infer_actions_from_rule(const Rule& rule) {
    std::vector<Action> actions;
    // 1. State changes (zip reactants/products or match molecule names)
    for (const auto& sc : rule_state_changes(rule)) {
        actions.emplace_back("StateChange", sc.component, "");
    }
    // Also check flattened complex products vs separate reactant molecules
    if (actions.empty()) {
        std::unordered_map<std::string, std::vector<std::pair<std::string, std::string>>> r_states;
        for (const auto& sp : rule.reactants) {
            for (const auto& mol : sp.molecules) {
                for (const auto& comp : mol.components) {
                    if (!comp.active_state.empty()) {
                        r_states[mol.name].emplace_back(comp.name, comp.active_state);
                    }
                }
            }
        }
        for (const auto& sp : rule.products) {
            for (const auto& mol : sp.molecules) {
                auto it = r_states.find(mol.name);
                if (it == r_states.end()) continue;
                for (const auto& comp : mol.components) {
                    if (comp.active_state.empty()) continue;
                    for (const auto& [rc_name, rc_state] : it->second) {
                        if (rc_name == comp.name && rc_state != comp.active_state) {
                            actions.emplace_back("StateChange", comp.idx, "");
                        }
                    }
                }
            }
        }
    }

    // 2. Bond additions & deletions
    auto collect_bond_pairs = [](const std::vector<Species>& patterns) {
        std::vector<std::pair<std::string, std::string>> pairs;
        for (const auto& sp : patterns) {
            OrderedMap<std::string, std::vector<std::string>> sites_by_bond;
            for (const auto& mol : sp.molecules) {
                for (const auto& comp : mol.components) {
                    for (const auto& b : comp.bonds) {
                        if (b == "+" || b == "?") continue;
                        sites_by_bond[b].push_back(comp.idx);
                    }
                }
            }
            for (const auto& [_b, sites] : sites_by_bond) {
                if (sites.size() >= 2) {
                    pairs.emplace_back(sites[0], sites[1]);
                }
            }
        }
        return pairs;
    };

    auto r_bonds = collect_bond_pairs(rule.reactants);
    auto p_bonds = collect_bond_pairs(rule.products);

    for (const auto& pb : p_bonds) {
        bool in_reactants = false;
        for (const auto& rb : r_bonds) {
            if ((rb.first == pb.first && rb.second == pb.second) ||
                (rb.first == pb.second && rb.second == pb.first)) {
                in_reactants = true;
                break;
            }
        }
        if (!in_reactants) {
            actions.emplace_back("AddBond", pb.first, pb.second);
        }
    }
    for (const auto& rb : r_bonds) {
        bool in_products = false;
        for (const auto& pb : p_bonds) {
            if ((rb.first == pb.first && rb.second == pb.second) ||
                (rb.first == pb.second && rb.second == pb.first)) {
                in_products = true;
                break;
            }
        }
        if (!in_products) {
            actions.emplace_back("DeleteBond", rb.first, rb.second);
        }
    }
    return actions;
}

} // namespace

StateTransitionDiagram build_state_transition_diagram(
    const std::vector<Rule>& rules,
    std::string_view molecule_name,
    std::string_view component_name) {
    StateTransitionDiagram diagram;
    diagram.initial_state = "0";

    for (const auto& rule : rules) {
        for (const auto& action : rule.actions) {
            if (action.action != "StateChange") continue;
            auto site_info = parse_action_site(action.site1, rule.reactants);
            if (!site_info.has_value() ||
                site_info->first != molecule_name ||
                site_info->second != component_name) {
                continue;
            }
            auto reactant_state = find_component_state(rule.reactants, molecule_name, component_name);
            auto product_state = find_component_state(rule.products, molecule_name, component_name);
            if (reactant_state.has_value() && product_state.has_value() &&
                *reactant_state != *product_state) {
                diagram.states.insert(*reactant_state);
                diagram.states.insert(*product_state);
                diagram.transitions.push_back(StateTransition{
                    *reactant_state,
                    *product_state,
                    std::string(molecule_name),
                    std::string(component_name),
                    rule.rates.empty() ? std::string("1") : rule.rates.front(),
                    rule,
                });
            }
        }
    }

    if (diagram.states.count("0") > 0) {
        diagram.initial_state = "0";
    } else if (diagram.states.count("U") > 0) {
        diagram.initial_state = "U";
    } else if (!diagram.states.empty()) {
        diagram.initial_state = *diagram.states.begin();
    }
    return diagram;
}

TransformationCenter extract_transformation_center(const Rule& rule) {
    Action action = rule.actions.empty() ? Action{} : rule.actions.front();
    std::vector<std::string> molecules;
    for (const auto& pattern : rule.reactants) {
        for (const auto& mol : pattern.molecules) {
            if (!contains_str(molecules, mol.name)) {
                molecules.push_back(mol.name);
            }
        }
    }
    for (const auto& pattern : rule.products) {
        for (const auto& mol : pattern.molecules) {
            if (!contains_str(molecules, mol.name)) {
                molecules.push_back(mol.name);
            }
        }
    }
    return TransformationCenter{
        std::move(action.action),
        std::move(action.site1),
        std::move(action.site2),
        std::move(molecules),
    };
}

TransformationContext extract_transformation_context(const Rule& rule) {
    TransformationContext ctx;
    for (const auto& reactant : rule.reactants) {
        std::string r_str = reactant.to_string();
        for (const auto& product : rule.products) {
            if (r_str == product.to_string()) {
                ctx.patterns.push_back(reactant);
            }
        }
    }
    return ctx;
}

bool species_equal(const Species& first, const Species& second) {
    return first.to_string() == second.to_string();
}

OrderedMap<std::string, std::vector<Rule>> group_by_reaction_center(
    const std::vector<Rule>& rules) {
    OrderedMap<std::string, std::vector<Rule>> groups;
    for (const auto& rule : rules) {
        TransformationCenter center = extract_transformation_center(rule);
        std::string key = transformation_center_key(center);
        groups[key].push_back(rule);
    }
    return groups;
}

OrderedMap<std::string, std::vector<Rule>> find_redundant_rules(
    const std::vector<Rule>& rules) {
    OrderedMap<std::string, std::vector<Rule>> redundant;
    for (const auto& [center_key, center_rules] : group_by_reaction_center(rules)) {
        if (center_rules.size() <= 1) continue;
        OrderedMap<std::string, std::vector<Rule>> context_signatures;
        for (const auto& rule : center_rules) {
            std::string sig_key = rule_redundancy_signature(rule);
            context_signatures[sig_key].push_back(rule);
        }
        for (auto& [sig_key, sig_rules] : context_signatures) {
            if (sig_rules.size() > 1) {
                redundant.insert_or_assign(center_key + "_" + sig_key, std::move(sig_rules));
            }
        }
    }
    return redundant;
}

std::vector<Rule> collapse_redundant_rules(const std::vector<Rule>& rules) {
    OrderedMap<std::string, std::vector<std::size_t>> center_groups;
    for (std::size_t idx = 0; idx < rules.size(); ++idx) {
        std::string key = transformation_center_key(extract_transformation_center(rules[idx]));
        center_groups[key].push_back(idx);
    }

    std::vector<std::vector<std::size_t>> redundant_groups;
    for (const auto& [_center_key, indices] : center_groups) {
        if (indices.size() <= 1) continue;
        OrderedMap<std::string, std::vector<std::size_t>> sig_groups;
        for (std::size_t idx : indices) {
            sig_groups[rule_redundancy_signature(rules[idx])].push_back(idx);
        }
        for (auto& [_sig_key, grp] : sig_groups) {
            if (grp.size() > 1) {
                redundant_groups.push_back(std::move(grp));
            }
        }
    }

    std::vector<Rule> collapsed;
    std::vector<bool> processed(rules.size(), false);
    for (const auto& grp : redundant_groups) {
        std::vector<const Rule*> ptrs;
        ptrs.reserve(grp.size());
        for (std::size_t idx : grp) {
            ptrs.push_back(&rules[idx]);
            processed[idx] = true;
        }
        collapsed.push_back(generalize_rule(ptrs));
    }
    for (std::size_t idx = 0; idx < rules.size(); ++idx) {
        if (!processed[idx]) {
            collapsed.push_back(rules[idx]);
        }
    }
    return collapsed;
}

std::set<std::string> extract_parameters(const std::vector<Rule>& rules) {
    std::set<std::string> parameters;
    const auto& reserved = reserved_rate_words();
    for (const auto& rule : rules) {
        for (const auto& rate : rule.rates) {
            std::size_t i = 0;
            while (i < rate.size()) {
                if (is_ident_start(static_cast<unsigned char>(rate[i]))) {
                    std::size_t start = i;
                    ++i;
                    while (i < rate.size() && is_ident_char(static_cast<unsigned char>(rate[i]))) {
                        ++i;
                    }
                    std::string token = rate.substr(start, i - start);
                    if (reserved.count(ascii_lower(token)) == 0) {
                        parameters.insert(std::move(token));
                    }
                } else {
                    ++i;
                }
            }
        }
    }
    return parameters;
}

RateLawAnalysis analyze_rate_law(
    std::string_view rate,
    const std::vector<std::string>& reactant_species) {
    std::string_view source = trim_sv(rate);
    int order = 0;
    for (const auto& species : reactant_species) {
        if (species.empty()) continue;
        std::size_t pos = 0;
        while ((pos = source.find(species, pos)) != std::string_view::npos) {
            bool left_ok = (pos == 0) || !is_ident_char(static_cast<unsigned char>(source[pos - 1]));
            std::size_t end = pos + species.size();
            bool right_ok = (end == source.size()) || !is_ident_char(static_cast<unsigned char>(source[end]));
            if (left_ok && right_ok) {
                ++order;
                pos = end;
            } else {
                pos += 1;
            }
        }
    }

    std::unordered_set<std::string> reactant_set(reactant_species.begin(), reactant_species.end());
    bool is_mass_action = false;
    std::optional<std::string> rate_constant;

    std::string parse_err;
    MathExprPtr parsed = parse_math_expr(source, &parse_err);
    if (parsed && parse_err.empty()) {
        std::vector<MathExprPtr> factors;
        collect_mult_factors(parsed, factors);
        std::vector<MathExprPtr> remaining;
        for (const auto& factor : factors) {
            if (const auto* sym = std::get_if<SymbolExpr>(&factor->node)) {
                if (reactant_set.count(sym->name) > 0) {
                    continue;
                }
            }
            remaining.push_back(factor);
        }
        bool any_reactant = false;
        for (const auto& rem : remaining) {
            if (expr_contains_reactant(rem, reactant_set)) {
                any_reactant = true;
                break;
            }
        }
        if (!any_reactant) {
            if (remaining.empty()) {
                is_mass_action = true;
                rate_constant = "1";
            } else if (remaining.size() == 1) {
                const MathExprPtr& only = remaining.front();
                if (const auto* sym = std::get_if<SymbolExpr>(&only->node)) {
                    is_mass_action = true;
                    rate_constant = sym->name;
                } else if (const auto* num = std::get_if<NumberExpr>(&only->node)) {
                    is_mass_action = true;
                    rate_constant = num->raw;
                } else if (const auto* un = std::get_if<UnaryOpExpr>(&only->node)) {
                    if (un->op == UnaryOpKind::Plus || un->op == UnaryOpKind::Minus) {
                        if (const auto* op_num = std::get_if<NumberExpr>(&un->operand->node)) {
                            is_mass_action = true;
                            rate_constant = (un->op == UnaryOpKind::Minus ? "-" : "+") + op_num->raw;
                        }
                    }
                }
            }
        }
    }

    return RateLawAnalysis{
        order,
        is_mass_action,
        is_mass_action ? rate_constant : std::nullopt,
    };
}

Rule parse_bngl_rule(std::string_view rule_str) {
    std::string_view working = trim_sv(rule_str);
    std::size_t arrow_pos = working.find("<->");
    bool bidirectional = false;
    std::size_t arrow_len = 2;
    if (arrow_pos != std::string_view::npos) {
        bidirectional = true;
        arrow_len = 3;
    } else {
        arrow_pos = working.find("->");
    }

    Rule rule;
    rule.bidirectional = bidirectional;
    if (arrow_pos == std::string_view::npos) {
        return rule;
    }

    std::string_view lhs = working.substr(0, arrow_pos);
    std::string_view rhs = working.substr(arrow_pos + arrow_len);

    // Optional label prefix before LHS (`label: ...`, not `::` compartment prefix)
    for (std::size_t i = 0; i < lhs.size(); ++i) {
        if (lhs[i] == ':') {
            if (i + 1 < lhs.size() && lhs[i + 1] == ':') {
                ++i;
                continue;
            }
            rule.label = std::string(trim_sv(lhs.substr(0, i)));
            lhs = lhs.substr(i + 1);
            break;
        }
    }

    for (std::string_view part : split_top_level(lhs, '+')) {
        std::string_view trimmed = trim_sv(part);
        if (trimmed.empty() || trimmed == "0") continue;
        Species sp = read_from_string(trimmed);
        if (!sp.molecules.empty()) {
            rule.add_reactant(std::move(sp));
        }
    }

    // Parse products followed by optional rate expression(s)
    std::size_t pos = 0;
    while (pos < rhs.size()) {
        while (pos < rhs.size() && is_ascii_space(static_cast<unsigned char>(rhs[pos]))) {
            ++pos;
        }
        if (pos >= rhs.size()) break;

        std::size_t tok_start = pos;
        int depth = 0;
        while (pos < rhs.size()) {
            char c = rhs[pos];
            if (c == '(') ++depth;
            else if (c == ')') depth = std::max(0, depth - 1);
            else if (depth == 0 && (is_ascii_space(static_cast<unsigned char>(c)) || c == '+')) {
                break;
            }
            ++pos;
        }
        std::string_view prod_tok = rhs.substr(tok_start, pos - tok_start);
        if (!prod_tok.empty() && prod_tok != "0") {
            Species sp = read_from_string(prod_tok);
            if (!sp.molecules.empty()) {
                rule.add_product(std::move(sp));
            }
        }

        while (pos < rhs.size() && is_ascii_space(static_cast<unsigned char>(rhs[pos]))) {
            ++pos;
        }
        if (pos < rhs.size() && rhs[pos] == '+') {
            ++pos;
            continue;
        }
        break;
    }

    std::string_view rates_sv = trim_sv(rhs.substr(pos));
    if (!rates_sv.empty()) {
        for (std::string_view rate_part : split_top_level(rates_sv, ',')) {
            std::string_view r = trim_sv(rate_part);
            if (!r.empty()) {
                rule.add_rate(std::string(r));
            }
        }
    }

    rule.actions = infer_actions_from_rule(rule);
    return rule;
}

RulifyDetailedResult rulify_rules_detailed(
    const std::vector<Rule>& rules,
    std::string_view molecule_name,
    std::string_view component_name) {
    auto grouped = group_by_reaction_center(rules);
    auto redundant = find_redundant_rules(rules);
    auto collapsed = collapse_redundant_rules(rules);
    std::optional<StateTransitionDiagram> std_diag;
    if (!molecule_name.empty() && !component_name.empty()) {
        std_diag = build_state_transition_diagram(rules, molecule_name, component_name);
    }
    auto params_set = extract_parameters(rules);

    RulifyDetailedResult out;
    out.rules.reserve(rules.size());
    for (const auto& r : rules) {
        out.rules.push_back(r.to_string());
    }
    out.collapsed_rules.reserve(collapsed.size());
    for (const auto& r : collapsed) {
        out.collapsed_rules.push_back(r.to_string());
    }
    out.input_count = rules.size();
    out.output_count = collapsed.size();

    for (const auto& [k, v] : grouped) {
        std::vector<std::string> strs;
        strs.reserve(v.size());
        for (const auto& r : v) strs.push_back(r.to_string());
        out.reaction_center_groups.insert_or_assign(k, std::move(strs));
    }
    for (const auto& [k, v] : redundant) {
        std::vector<std::string> strs;
        strs.reserve(v.size());
        for (const auto& r : v) strs.push_back(r.to_string());
        out.redundant_rules.insert_or_assign(k, std::move(strs));
    }
    if (std_diag.has_value()) {
        out.state_transition_diagram = std::move(*std_diag);
    }
    out.parameters.assign(params_set.begin(), params_set.end());
    return out;
}

RulifyDetailedResult rulify_bngl_detailed(
    const std::vector<std::string>& rules_bngl,
    std::string_view molecule_name,
    std::string_view component_name) {
    std::vector<Rule> rules;
    rules.reserve(rules_bngl.size());
    for (const auto& rule_str : rules_bngl) {
        rules.push_back(parse_bngl_rule(rule_str));
    }
    return rulify_rules_detailed(rules, molecule_name, component_name);
}

RulifyOutput rulify(
    const std::vector<std::string>& rules_bngl,
    const std::string& molecule_name,
    const std::string& component_name) {
    RulifyDetailedResult detailed = rulify_bngl_detailed(rules_bngl, molecule_name, component_name);
    RulifyOutput out;
    out.rules = std::move(detailed.rules);
    out.collapsed_rules = std::move(detailed.collapsed_rules);
    out.input_count = detailed.input_count;
    out.output_count = detailed.output_count;
    return out;
}

} // namespace bng::atomizer
