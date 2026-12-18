#include "atomizer/fast_reactions.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <variant>

#include "atomizer/math_builtins.hpp"
#include "atomizer/math_expr.hpp"
#include <functional>

namespace bng::atomizer {

namespace {

// ---------------------------------------------------------------------------
// Basic lexical & numeric helpers
// ---------------------------------------------------------------------------

bool is_ident_start(char c) noexcept {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

bool is_ident_cont(char c) noexcept {
    return is_ident_start(c) || (c >= '0' && c <= '9');
}

std::string ascii_lower(std::string_view s) {
    std::string out;
    out.reserve(s.size());
    for (unsigned char c : s) {
        out.push_back(static_cast<char>(std::tolower(c)));
    }
    return out;
}

std::string trim_copy(std::string_view s) {
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) {
        s.remove_prefix(1);
    }
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) {
        s.remove_suffix(1);
    }
    return std::string(s);
}

std::optional<double> fast_number(std::string_view text) {
    std::string s = trim_copy(text);
    if (s.empty()) {
        return std::nullopt;
    }
    if (s.size() >= 2 && s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) {
        return std::nullopt;
    }
    if (s.size() >= 3 && (s[0] == '+' || s[0] == '-') && s[1] == '0' &&
        (s[2] == 'x' || s[2] == 'X')) {
        return std::nullopt;
    }
    char* end = nullptr;
    double val = std::strtod(s.c_str(), &end);
    if (end != s.c_str() + s.size() || !std::isfinite(val)) {
        return std::nullopt;
    }
    return val;
}

// Matches regex: (?<![A-Za-z0-9_]){sym}(?![A-Za-z0-9_])(?!\s*\()
bool contains_symbol_reference(std::string_view text, std::string_view sym) {
    if (sym.empty() || text.size() < sym.size()) {
        return false;
    }
    std::size_t pos = 0;
    while ((pos = text.find(sym, pos)) != std::string_view::npos) {
        bool left_ok = (pos == 0) || !is_ident_cont(text[pos - 1]);
        std::size_t end = pos + sym.size();
        bool right_ok = (end == text.size()) || !is_ident_cont(text[end]);
        if (left_ok && right_ok) {
            std::size_t j = end;
            while (j < text.size() && std::isspace(static_cast<unsigned char>(text[j]))) {
                ++j;
            }
            if (j == text.size() || text[j] != '(') {
                return true;
            }
        }
        pos = end;
    }
    return false;
}

// Matches re.findall(r"[A-Za-z_][A-Za-z_0-9]*", text)
std::set<std::string> extract_ident_tokens(std::string_view text) {
    std::set<std::string> out;
    std::size_t i = 0;
    const std::size_t n = text.size();
    while (i < n) {
        if (is_ident_start(text[i])) {
            std::size_t start = i++;
            while (i < n && is_ident_cont(text[i])) {
                ++i;
            }
            out.emplace(text.substr(start, i - start));
        } else {
            ++i;
        }
    }
    return out;
}

// Matches re.search(r"\bdelay\s*\(", text, flags=re.IGNORECASE)
bool contains_delay_call(std::string_view text) {
    const std::size_t n = text.size();
    std::size_t i = 0;
    while (i < n) {
        if (is_ident_start(text[i])) {
            std::size_t start = i++;
            while (i < n && is_ident_cont(text[i])) {
                ++i;
            }
            if (i - start == 5 && ascii_lower(text.substr(start, 5)) == "delay") {
                std::size_t j = i;
                while (j < n && std::isspace(static_cast<unsigned char>(text[j]))) {
                    ++j;
                }
                if (j < n && text[j] == '(') {
                    return true;
                }
            }
        } else {
            ++i;
        }
    }
    return false;
}

struct DelayMatch {
    std::size_t start = 0;
    std::size_t end = 0;
    std::string arg1;
    std::string arg2;
};

// Matches re.compile(r"\bdelay\s*\(\s*([A-Za-z_][A-Za-z_0-9]*)\s*,\s*([^()]+)\)")
std::vector<DelayMatch> find_delay_calls(std::string_view text) {
    std::vector<DelayMatch> matches;
    const std::size_t n = text.size();
    std::size_t i = 0;
    while (i < n) {
        if (is_ident_start(text[i])) {
            std::size_t start = i++;
            while (i < n && is_ident_cont(text[i])) {
                ++i;
            }
            if (i - start == 5 && text.substr(start, 5) == "delay") {
                std::size_t j = i;
                while (j < n && std::isspace(static_cast<unsigned char>(text[j]))) {
                    ++j;
                }
                if (j < n && text[j] == '(') {
                    ++j;
                    while (j < n && std::isspace(static_cast<unsigned char>(text[j]))) {
                        ++j;
                    }
                    if (j < n && is_ident_start(text[j])) {
                        std::size_t a1_start = j++;
                        while (j < n && is_ident_cont(text[j])) {
                            ++j;
                        }
                        std::string_view a1 = text.substr(a1_start, j - a1_start);
                        while (j < n && std::isspace(static_cast<unsigned char>(text[j]))) {
                            ++j;
                        }
                        if (j < n && text[j] == ',') {
                            ++j;
                            while (j < n && std::isspace(static_cast<unsigned char>(text[j]))) {
                                ++j;
                            }
                            std::size_t a2_start = j;
                            while (j < n && text[j] != '(' && text[j] != ')') {
                                ++j;
                            }
                            if (j < n && text[j] == ')' && j > a2_start) {
                                DelayMatch m;
                                m.start = start;
                                m.end = j + 1;
                                m.arg1 = std::string(a1);
                                m.arg2 = std::string(text.substr(a2_start, j - a2_start));
                                matches.push_back(std::move(m));
                                i = j + 1;
                                continue;
                            }
                        }
                    }
                }
            }
        } else {
            ++i;
        }
    }
    return matches;
}

std::string join_plus(const std::vector<std::string>& pieces) {
    if (pieces.empty()) {
        return "0";
    }
    std::string out;
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        if (i > 0) {
            out += " + ";
        }
        out += pieces[i];
    }
    return out;
}

// ---------------------------------------------------------------------------
// Expression parsing, function inlining & unparsing
// ---------------------------------------------------------------------------

MathExprPtr parse_expression(std::string_view source) {
    std::string trimmed = trim_copy(source);
    if (trimmed.empty()) {
        return nullptr;
    }
    std::string err;
    return parse_math_expr(trimmed, &err);
}

std::string infix(const MathExprPtr& node) {
    UnparseOptions opts;
    opts.caret_power = true;
    opts.unwrap_bng_prefix = true;
    opts.c_logical_ops = false;
    opts.normalize_numbers = true;
    return unparse_math_expr(node, opts);
}

const SBMLFunctionDefinition* find_function(
    const OrderedMap<std::string, SBMLFunctionDefinition>& functions,
    std::string_view name) {
    std::string key(name);
    auto it = functions.find(key);
    if (it != functions.end()) {
        return &it->second;
    }
    std::string normalized = standardize_name(name);
    for (const auto& [fid, fn] : functions) {
        if (standardize_name(fid) == normalized) {
            return &fn;
        }
    }
    return nullptr;
}

MathExprPtr substitute_by_standardized_name(
    const MathExprPtr& node,
    const std::unordered_map<std::string, MathExprPtr>& norm_mapping) {
    if (!node || norm_mapping.empty()) {
        return node;
    }
    return transform_expr(node, [&](const MathExprPtr& cur) -> MathExprPtr {
        if (const auto* sym = std::get_if<SymbolExpr>(&cur->node)) {
            auto it = norm_mapping.find(standardize_name(sym->name));
            if (it != norm_mapping.end()) {
                return clone_expr(it->second);
            }
        }
        return cur;
    });
}

MathExprPtr inline_function_calls(
    const MathExprPtr& node,
    const OrderedMap<std::string, SBMLFunctionDefinition>& functions,
    const std::vector<std::string>& stack = {}) {
    if (!node) {
        return nullptr;
    }
    return std::visit([&](const auto& v) -> MathExprPtr {
        using T = std::decay_t<decltype(v)>;
        if constexpr (std::is_same_v<T, NumberExpr> || std::is_same_v<T, SymbolExpr>) {
            return node;
        } else if constexpr (std::is_same_v<T, UnaryOpExpr>) {
            return make_unary(v.op, inline_function_calls(v.operand, functions, stack));
        } else if constexpr (std::is_same_v<T, BinOpExpr>) {
            return make_binop(v.op,
                              inline_function_calls(v.left, functions, stack),
                              inline_function_calls(v.right, functions, stack));
        } else if constexpr (std::is_same_v<T, CompareExpr>) {
            std::vector<MathExprPtr> ops;
            ops.reserve(v.operands.size());
            for (const auto& o : v.operands) {
                ops.push_back(inline_function_calls(o, functions, stack));
            }
            return make_compare(v.ops, std::move(ops));
        } else if constexpr (std::is_same_v<T, BoolOpExpr>) {
            std::vector<MathExprPtr> vals;
            vals.reserve(v.values.size());
            for (const auto& o : v.values) {
                vals.push_back(inline_function_calls(o, functions, stack));
            }
            return make_boolop(v.op, std::move(vals));
        } else if constexpr (std::is_same_v<T, CallExpr>) {
            std::vector<MathExprPtr> args;
            args.reserve(v.args.size());
            for (const auto& a : v.args) {
                args.push_back(inline_function_calls(a, functions, stack));
            }
            const SBMLFunctionDefinition* def = find_function(functions, v.func);
            if (def != nullptr) {
                std::string key = !def->id.empty() ? def->id : v.func;
                bool in_stack = std::find(stack.begin(), stack.end(), key) != stack.end();
                if (!in_stack && def->arguments.size() == args.size()) {
                    MathExprPtr body = parse_expression(def->math);
                    if (body != nullptr) {
                        std::unordered_map<std::string, MathExprPtr> mapping;
                        for (std::size_t i = 0; i < def->arguments.size(); ++i) {
                            mapping[standardize_name(def->arguments[i])] = clone_expr(args[i]);
                        }
                        MathExprPtr expanded = substitute_by_standardized_name(body, mapping);
                        std::vector<std::string> next_stack = stack;
                        next_stack.push_back(key);
                        return inline_function_calls(expanded, functions, next_stack);
                    }
                }
            }
            return make_call(v.func, std::move(args));
        } else {
            return make_if_expr(inline_function_calls(v.test, functions, stack),
                                inline_function_calls(v.body, functions, stack),
                                inline_function_calls(v.orelse, functions, stack));
        }
    }, node->node);
}

// ---------------------------------------------------------------------------
// IR inspection & mutation helpers
// ---------------------------------------------------------------------------

std::string kinetic_law_math(const SBMLReaction& reaction) {
    return reaction.kinetic_law.has_value() ? reaction.kinetic_law->math : std::string{};
}

std::vector<std::string> model_expressions(const SBMLModel& model) {
    std::vector<std::string> expressions;
    expressions.reserve(model.reactions.size() + model.rules.size() +
                        model.initial_assignments.size() + model.events.size() * 4);
    for (const auto& [_, rxn] : model.reactions) {
        expressions.push_back(kinetic_law_math(rxn));
    }
    for (const auto& rule : model.rules) {
        expressions.push_back(rule.math);
    }
    for (const auto& ia : model.initial_assignments) {
        expressions.push_back(ia.math);
    }
    for (const auto& ev : model.events) {
        expressions.push_back(ev.trigger);
        expressions.push_back(ev.delay.value_or(""));
        expressions.push_back(ev.priority.value_or(""));
        for (const auto& ea : ev.assignments) {
            expressions.push_back(ea.math);
        }
    }
    return expressions;
}

std::vector<std::string> reaction_species_ids(const SBMLReaction& reaction,
                                              const SBMLModel* model = nullptr) {
    std::vector<std::string> ids;
    ids.reserve(reaction.reactants.size() + reaction.products.size());
    for (const auto& ref : reaction.reactants) {
        if (!is_ghost_empty_set(ref.species, model)) {
            ids.push_back(ref.species);
        }
    }
    for (const auto& ref : reaction.products) {
        if (!is_ghost_empty_set(ref.species, model)) {
            ids.push_back(ref.species);
        }
    }
    return ids;
}

bool reaction_id_is_referenced(const SBMLModel& model, const std::string& reaction_id) {
    std::string rid = trim_copy(reaction_id);
    if (rid.empty()) {
        return false;
    }
    for (const auto& rule : model.rules) {
        if (!rule.math.empty() && contains_symbol_reference(rule.math, rid)) {
            return true;
        }
    }
    for (const auto& ia : model.initial_assignments) {
        if (!ia.math.empty() && contains_symbol_reference(ia.math, rid)) {
            return true;
        }
    }
    for (const auto& ev : model.events) {
        if (!ev.trigger.empty() && contains_symbol_reference(ev.trigger, rid)) {
            return true;
        }
        if (ev.delay && !ev.delay->empty() && contains_symbol_reference(*ev.delay, rid)) {
            return true;
        }
        if (ev.priority && !ev.priority->empty() && contains_symbol_reference(*ev.priority, rid)) {
            return true;
        }
        for (const auto& ea : ev.assignments) {
            if (!ea.math.empty() && contains_symbol_reference(ea.math, rid)) {
                return true;
            }
        }
    }
    for (const auto& [_, fn] : model.function_definitions) {
        if (std::find(fn.arguments.begin(), fn.arguments.end(), rid) != fn.arguments.end()) {
            continue;
        }
        if (!fn.math.empty() && contains_symbol_reference(fn.math, rid)) {
            return true;
        }
    }
    for (const auto& [oid, other] : model.reactions) {
        if (oid == rid) {
            continue;
        }
        bool is_local = false;
        if (other.kinetic_law) {
            for (const auto& lp : other.kinetic_law->local_parameters) {
                if (lp.id == rid) {
                    is_local = true;
                    break;
                }
            }
            if (!is_local && !other.kinetic_law->math.empty() &&
                contains_symbol_reference(other.kinetic_law->math, rid)) {
                return true;
            }
        }
        for (const auto& ref : other.reactants) {
            if (!ref.stoichiometry_math.empty() &&
                contains_symbol_reference(ref.stoichiometry_math, rid)) {
                return true;
            }
        }
        for (const auto& ref : other.products) {
            if (!ref.stoichiometry_math.empty() &&
                contains_symbol_reference(ref.stoichiometry_math, rid)) {
                return true;
            }
        }
    }
    return false;
}

std::unordered_set<std::string> delayed_species(const SBMLModel& model) {
    std::unordered_set<std::string> delayed;
    for (const auto& expr : model_expressions(model)) {
        const std::size_t n = expr.size();
        std::size_t i = 0;
        while (i < n) {
            if (is_ident_start(expr[i])) {
                std::size_t start = i++;
                while (i < n && is_ident_cont(expr[i])) {
                    ++i;
                }
                if (i - start == 5 && expr.substr(start, 5) == "delay") {
                    std::size_t j = i;
                    while (j < n && std::isspace(static_cast<unsigned char>(expr[j]))) {
                        ++j;
                    }
                    if (j < n && expr[j] == '(') {
                        ++j;
                        while (j < n && std::isspace(static_cast<unsigned char>(expr[j]))) {
                            ++j;
                        }
                        if (j < n && is_ident_start(expr[j])) {
                            std::size_t a_start = j++;
                            while (j < n && is_ident_cont(expr[j])) {
                                ++j;
                            }
                            delayed.insert(standardize_name(expr.substr(a_start, j - a_start)));
                        }
                    }
                }
            } else {
                ++i;
            }
        }
    }
    return delayed;
}

std::unordered_set<std::string> controlled_symbols(const SBMLModel& model) {
    std::unordered_set<std::string> controlled;
    for (const auto& rule : model.rules) {
        if (rule.variable && !rule.variable->empty()) {
            controlled.insert(standardize_name(*rule.variable));
        }
    }
    for (const auto& ia : model.initial_assignments) {
        if (!ia.symbol.empty()) {
            controlled.insert(standardize_name(ia.symbol));
        }
    }
    for (const auto& ev : model.events) {
        for (const auto& ea : ev.assignments) {
            if (!ea.variable.empty()) {
                controlled.insert(standardize_name(ea.variable));
            }
        }
    }
    return controlled;
}

std::unordered_set<std::string> time_dependent_symbols(const SBMLModel& model) {
    std::unordered_set<std::string> dependent;
    for (const auto& rule : model.rules) {
        if (rule.variable && !rule.variable->empty() && rule.type == "rate") {
            dependent.insert(standardize_name(*rule.variable));
        }
    }
    for (const auto& ev : model.events) {
        for (const auto& ea : ev.assignments) {
            if (!ea.variable.empty()) {
                dependent.insert(standardize_name(ea.variable));
            }
        }
    }
    return dependent;
}

double compartment_volume(const SBMLModel& model, const SBMLSpecies& species) {
    if (species.compartment.empty()) {
        return 1.0;
    }
    auto it = model.compartments.find(species.compartment);
    if (it == model.compartments.end()) {
        return 1.0;
    }
    return it->second.size;
}

std::optional<double> species_amount(const SBMLModel& model, const SBMLSpecies& species) {
    if (!(species.initial_amount_set.value_or(false) ||
          species.initial_concentration_set.value_or(false))) {
        return std::nullopt;
    }
    double volume = compartment_volume(model, species);
    if (!std::isfinite(volume) || volume == 0.0) {
        return std::nullopt;
    }
    double amount = 0.0;
    if (species.has_only_substance_units) {
        amount = species.initial_amount_set.value_or(false)
            ? species.initial_amount
            : (species.initial_concentration * volume);
    } else {
        amount = species.initial_concentration_set.value_or(false)
            ? (species.initial_concentration * volume)
            : species.initial_amount;
    }
    return std::isfinite(amount) ? std::optional<double>(amount) : std::nullopt;
}

std::optional<double> species_value(const SBMLModel& model, const SBMLSpecies& species) {
    auto amount = species_amount(model, species);
    if (!amount.has_value()) {
        return std::nullopt;
    }
    if (species.has_only_substance_units) {
        return *amount;
    }
    double volume = compartment_volume(model, species);
    if (!std::isfinite(volume) || volume == 0.0) {
        return std::nullopt;
    }
    return *amount / volume;
}

void set_species_amount(const SBMLModel& model, SBMLSpecies& species, double amount) {
    double volume = compartment_volume(model, species);
    if (!std::isfinite(volume) || volume == 0.0) {
        volume = 1.0;
    }
    if (species.has_only_substance_units) {
        if (species.initial_amount_set.value_or(false)) {
            species.initial_amount = amount;
        } else {
            species.initial_concentration = amount / volume;
        }
    } else if (species.initial_concentration_set.value_or(false)) {
        species.initial_concentration = amount / volume;
    } else {
        species.initial_amount = amount;
    }
}

void set_species_value(const SBMLModel& model, SBMLSpecies& species, double value) {
    if (species.has_only_substance_units) {
        set_species_amount(model, species, value);
        return;
    }
    double volume = compartment_volume(model, species);
    if (!std::isfinite(volume) || volume == 0.0) {
        volume = 1.0;
    }
    set_species_amount(model, species, value * volume);
}

std::string unique_identifier(const SBMLModel& model, const std::string& base) {
    std::unordered_set<std::string> taken;
    for (const auto& [k, _] : model.parameters) taken.insert(standardize_name(k));
    for (const auto& [k, _] : model.species) taken.insert(standardize_name(k));
    for (const auto& [k, _] : model.compartments) taken.insert(standardize_name(k));
    for (const auto& [k, _] : model.reactions) taken.insert(standardize_name(k));
    for (const auto& [k, _] : model.function_definitions) taken.insert(standardize_name(k));

    std::string candidate = base;
    int suffix = 1;
    while (taken.count(standardize_name(candidate)) > 0) {
        candidate = base + "_" + std::to_string(suffix++);
    }
    return candidate;
}

double signed_stoichiometry(const SBMLReaction& reaction, const std::string& species_id) {
    double total = 0.0;
    for (const auto& ref : reaction.reactants) {
        if (ref.species == species_id) {
            total -= ref.stoichiometry;
        }
    }
    for (const auto& ref : reaction.products) {
        if (ref.species == species_id) {
            total += ref.stoichiometry;
        }
    }
    return total;
}

void add_rate_rule(SBMLModel& model, const std::string& variable, const std::string& math) {
    SBMLRule rule;
    rule.type = "rate";
    rule.variable = variable;
    rule.math = math;
    model.rules.push_back(std::move(rule));
}

SBMLRule make_sbml_rule(std::string type, std::string variable, std::string math) {
    SBMLRule rule;
    rule.type = std::move(type);
    rule.variable = std::move(variable);
    rule.math = std::move(math);
    return rule;
}

void add_assignment_rule(SBMLModel& model, const std::string& variable, const std::string& math) {
    model.rules.push_back(make_sbml_rule("assignment", variable, math));
}

void move_fast_species_to_modifiers(SBMLModel& model,
                                    const std::unordered_set<std::string>& participants,
                                    const std::string* skip_reaction_id = nullptr) {
    for (auto& [rid, other] : model.reactions) {
        if (skip_reaction_id != nullptr && rid == *skip_reaction_id) {
            continue;
        }
        std::vector<std::string> moved;
        auto filter_refs = [&](std::vector<SBMLSpeciesReference>& refs) {
            std::vector<SBMLSpeciesReference> kept;
            kept.reserve(refs.size());
            for (auto& ref : refs) {
                if (participants.count(ref.species) > 0) {
                    moved.push_back(ref.species);
                } else {
                    kept.push_back(std::move(ref));
                }
            }
            refs = std::move(kept);
        };
        filter_refs(other.reactants);
        filter_refs(other.products);
        if (moved.empty()) {
            continue;
        }
        std::unordered_set<std::string> present(other.modifiers.begin(), other.modifiers.end());
        for (const auto& sid : moved) {
            if (present.insert(sid).second) {
                other.modifiers.push_back(sid);
            }
        }
    }
}

std::optional<std::string> global_kinetic_law(const SBMLReaction& reaction) {
    std::string rate = trim_copy(kinetic_law_math(reaction));
    if (rate.empty()) {
        return std::nullopt;
    }
    if (!reaction.kinetic_law || reaction.kinetic_law->local_parameters.empty()) {
        return rate;
    }
    MathExprPtr expr = parse_expression(rate);
    if (!expr) {
        return std::nullopt;
    }
    std::unordered_map<std::string, MathExprPtr> mapping;
    for (const auto& lp : reaction.kinetic_law->local_parameters) {
        mapping[standardize_name(lp.id)] = make_number(lp.value);
    }
    return infix(substitute_by_standardized_name(expr, mapping));
}

std::string amount_symbol(const SBMLSpecies& species, double volume) {
    if (species.has_only_substance_units) {
        return species.id;
    }
    return "(" + species.id + " * " + format_number(volume) + ")";
}

std::optional<double> conversion_factor(const SBMLModel& model, const std::string& species_id) {
    auto sit = model.species.find(species_id);
    std::string factor_id;
    if (sit != model.species.end() && sit->second.conversion_factor.has_value() &&
        !sit->second.conversion_factor->empty()) {
        factor_id = *sit->second.conversion_factor;
    } else if (model.conversion_factor.has_value() && !model.conversion_factor->empty()) {
        factor_id = *model.conversion_factor;
    }
    if (factor_id.empty()) {
        return 1.0;
    }
    auto pit = model.parameters.find(factor_id);
    if (pit == model.parameters.end() || !pit->second.constant) {
        return std::nullopt;
    }
    double val = pit->second.value;
    if (!std::isfinite(val) || val == 0.0) {
        return std::nullopt;
    }
    return val;
}

// ---------------------------------------------------------------------------
// Rate terms & constant resolution
// ---------------------------------------------------------------------------

struct RateTerm {
    std::map<std::string, int> species;
    double coefficient = 0.0;

    std::vector<std::string> species_ids() const {
        std::vector<std::string> ids;
        ids.reserve(species.size());
        for (const auto& [sid, _] : species) {
            ids.push_back(sid);
        }
        return ids;
    }
};

std::map<std::string, int> merge_species_maps(const std::map<std::string, int>& left,
                                              const std::map<std::string, int>& right) {
    std::map<std::string, int> merged = left;
    for (const auto& [sid, exp] : right) {
        merged[sid] += exp;
    }
    return merged;
}

class ConstantResolver;

std::optional<std::vector<RateTerm>> extract_rate_terms(const MathExprPtr& node,
                                                        const SBMLModel& model,
                                                        const ConstantResolver& resolver);

class ConstantResolver {
public:
    ConstantResolver(const SBMLModel& model, const SBMLReaction& reaction)
        : model_(model) {
        for (const auto& [sid, _] : model.species) {
            species_[standardize_name(sid)] = sid;
        }
        for (const auto& [pid, _] : model.parameters) {
            known_param_keys_.insert(standardize_name(pid));
        }
        for (const auto& [cid, _] : model.compartments) {
            known_comp_keys_.insert(standardize_name(cid));
        }
        auto controlled = controlled_symbols(model);
        auto dependent = time_dependent_symbols(model);

        for (int pass = 0; pass < 2; ++pass) {
            for (const auto& [identifier, param] : model.parameters) {
                std::string key = standardize_name(identifier);
                if (dependent.count(key) > 0 || values_.count(key) > 0) {
                    continue;
                }
                auto val = parameter_value(model, identifier, param, controlled);
                if (val.has_value() && std::isfinite(*val)) {
                    values_[key] = *val;
                }
            }
        }
        for (const auto& [identifier, comp] : model.compartments) {
            std::string key = standardize_name(identifier);
            if (controlled.count(key) > 0 || !comp.constant) {
                continue;
            }
            if (std::isfinite(comp.size)) {
                values_[key] = comp.size;
            }
        }
        for (const auto& [identifier, sp] : model.species) {
            std::string key = standardize_name(identifier);
            if (controlled.count(key) > 0 || !sp.constant) {
                continue;
            }
            auto amt = species_amount(model, sp);
            if (!amt.has_value()) {
                continue;
            }
            if (sp.has_only_substance_units) {
                values_[key] = *amt;
            } else {
                double vol = compartment_volume(model, sp);
                if (std::isfinite(vol) && vol != 0.0) {
                    values_[key] = *amt / vol;
                }
            }
        }
        if (reaction.kinetic_law) {
            for (const auto& lp : reaction.kinetic_law->local_parameters) {
                if (std::isfinite(lp.value)) {
                    values_[standardize_name(lp.id)] = lp.value;
                }
            }
        }
    }

    const SBMLModel& model() const noexcept { return model_; }

    std::optional<std::string> species_id(std::string_view identifier) const {
        if (ascii_lower(trim_copy(identifier)) == "time") {
            return std::nullopt;
        }
        auto it = species_.find(standardize_name(identifier));
        if (it == species_.end()) {
            return std::nullopt;
        }
        return it->second;
    }

    std::optional<double> value(std::string_view identifier) const {
        std::string text = trim_copy(identifier);
        if (ascii_lower(text) == "time") {
            return allow_time_ ? std::optional<double>(0.0) : std::nullopt;
        }
        auto it = values_.find(standardize_name(text));
        if (it == values_.end()) {
            return std::nullopt;
        }
        return it->second;
    }

    bool is_time_dependent(std::string_view identifier) const {
        std::string text = trim_copy(identifier);
        if (ascii_lower(text) == "time") {
            return true;
        }
        std::string key = standardize_name(text);
        if (values_.count(key) > 0 || species_.count(key) > 0) {
            return false;
        }
        return model_.parameters.contains(key) || model_.compartments.contains(key) ||
               known_param_keys_.count(key) > 0 || known_comp_keys_.count(key) > 0;
    }

    void set_allow_time(bool allow) const noexcept { allow_time_ = allow; }

private:
    const SBMLModel& model_;
    std::unordered_map<std::string, double> values_;
    std::unordered_map<std::string, std::string> species_;
    std::unordered_set<std::string> known_param_keys_;
    std::unordered_set<std::string> known_comp_keys_;
    mutable bool allow_time_ = false;

    std::optional<double> parameter_value(const SBMLModel& model,
                                          const std::string& identifier,
                                          const SBMLParameter& parameter,
                                          const std::unordered_set<std::string>& controlled) {
        std::string key = standardize_name(identifier);
        if (auto v = initial_assignment_value(model, identifier); v.has_value()) {
            return v;
        }
        if (auto v = assignment_rule_value(model, identifier); v.has_value()) {
            return v;
        }
        for (const auto& rule : model.rules) {
            if (rule.type == "assignment" && rule.variable &&
                standardize_name(*rule.variable) == key) {
                return std::nullopt;
            }
        }
        if (parameter.constant) {
            return controlled.count(key) > 0 ? std::nullopt
                                             : std::optional<double>(parameter.value);
        }
        if (parameter.value_set) {
            return parameter.value;
        }
        return std::nullopt;
    }

    std::optional<double> assignment_rule_value(const SBMLModel& model,
                                                const std::string& identifier) {
        std::string key = standardize_name(identifier);
        std::vector<const SBMLRule*> rules;
        for (const auto& rule : model.rules) {
            if (rule.type == "assignment" && rule.variable &&
                standardize_name(*rule.variable) == key) {
                rules.push_back(&rule);
            }
        }
        if (rules.size() != 1) {
            return std::nullopt;
        }
        MathExprPtr expr = parse_expression(rules[0]->math);
        if (!expr) {
            return std::nullopt;
        }
        auto terms = extract_rate_terms(expr, model, *this);
        if (!terms.has_value()) {
            return std::nullopt;
        }
        double sum = 0.0;
        for (const auto& t : *terms) {
            if (!t.species.empty()) {
                return std::nullopt;
            }
            sum += t.coefficient;
        }
        return std::isfinite(sum) ? std::optional<double>(sum) : std::nullopt;
    }

    std::optional<double> initial_assignment_value(const SBMLModel& model,
                                                   const std::string& identifier) {
        std::string key = standardize_name(identifier);
        for (const auto& ia : model.initial_assignments) {
            if (standardize_name(ia.symbol) != key) {
                continue;
            }
            MathExprPtr expr = parse_expression(ia.math);
            if (!expr) {
                return std::nullopt;
            }
            allow_time_ = true;
            auto terms = extract_rate_terms(expr, model, *this);
            allow_time_ = false;
            if (!terms.has_value()) {
                return std::nullopt;
            }
            double sum = 0.0;
            for (const auto& t : *terms) {
                if (!t.species.empty()) {
                    return std::nullopt;
                }
                sum += t.coefficient;
            }
            return std::isfinite(sum) ? std::optional<double>(sum) : std::nullopt;
        }
        return std::nullopt;
    }
};

std::optional<std::vector<RateTerm>> extract_rate_terms(const MathExprPtr& node,
                                                        const SBMLModel& model,
                                                        const ConstantResolver& resolver) {
    (void)model;
    if (!node) {
        return std::nullopt;
    }
    auto make_const = [](double v) -> std::vector<RateTerm> {
        return {RateTerm{{}, v}};
    };
    auto scale = [](std::vector<RateTerm> terms, double factor) -> std::vector<RateTerm> {
        for (auto& t : terms) {
            t.coefficient *= factor;
        }
        return terms;
    };

    return std::visit([&](const auto& v) -> std::optional<std::vector<RateTerm>> {
        using T = std::decay_t<decltype(v)>;
        if constexpr (std::is_same_v<T, NumberExpr>) {
            return make_const(v.value);
        } else if constexpr (std::is_same_v<T, SymbolExpr>) {
            if (auto sid = resolver.species_id(v.name); sid.has_value()) {
                return std::vector<RateTerm>{RateTerm{{{*sid, 1}}, 1.0}};
            }
            if (auto val = resolver.value(v.name); val.has_value()) {
                return make_const(*val);
            }
            return std::nullopt;
        } else if constexpr (std::is_same_v<T, UnaryOpExpr>) {
            if (v.op == UnaryOpKind::Plus) {
                return extract_rate_terms(v.operand, model, resolver);
            }
            if (v.op == UnaryOpKind::Minus) {
                auto inner = extract_rate_terms(v.operand, model, resolver);
                if (!inner.has_value()) {
                    return std::nullopt;
                }
                return scale(std::move(*inner), -1.0);
            }
            return std::nullopt;
        } else if constexpr (std::is_same_v<T, BinOpExpr>) {
            auto left = extract_rate_terms(v.left, model, resolver);
            auto right = extract_rate_terms(v.right, model, resolver);
            if (!left.has_value() || !right.has_value()) {
                return std::nullopt;
            }
            if (v.op == BinOpKind::Add) {
                left->insert(left->end(), right->begin(), right->end());
                return left;
            }
            if (v.op == BinOpKind::Sub) {
                auto sright = scale(std::move(*right), -1.0);
                left->insert(left->end(), sright.begin(), sright.end());
                return left;
            }
            if (v.op == BinOpKind::Mul) {
                if (left->size() == 1 && right->size() == 1) {
                    RateTerm m;
                    m.species = merge_species_maps((*left)[0].species, (*right)[0].species);
                    m.coefficient = (*left)[0].coefficient * (*right)[0].coefficient;
                    return std::vector<RateTerm>{std::move(m)};
                }
                bool l_const = std::all_of(left->begin(), left->end(),
                                           [](const RateTerm& t) { return t.species.empty(); });
                if (l_const) {
                    double factor = 1.0;
                    for (const auto& t : *left) {
                        factor *= t.coefficient;
                    }
                    return scale(std::move(*right), factor);
                }
                bool r_const = std::all_of(right->begin(), right->end(),
                                           [](const RateTerm& t) { return t.species.empty(); });
                if (r_const) {
                    double factor = 1.0;
                    for (const auto& t : *right) {
                        factor *= t.coefficient;
                    }
                    return scale(std::move(*left), factor);
                }
                return std::nullopt;
            }
            if (v.op == BinOpKind::Div) {
                if (right->size() != 1) {
                    return std::nullopt;
                }
                const RateTerm& denom = (*right)[0];
                if (!denom.species.empty() || denom.coefficient == 0.0) {
                    return std::nullopt;
                }
                return scale(std::move(*left), 1.0 / denom.coefficient);
            }
            if (v.op == BinOpKind::Pow) {
                if (right->size() != 1 || (*right)[0].species.empty() == false ||
                    left->size() != 1) {
                    return std::nullopt;
                }
                double exp_val = (*right)[0].coefficient;
                const RateTerm& base = (*left)[0];
                if (base.species.empty()) {
                    double val = std::pow(base.coefficient, exp_val);
                    if (!std::isfinite(val)) {
                        return std::nullopt;
                    }
                    return make_const(val);
                }
                if (!std::isfinite(exp_val) || std::floor(exp_val) != exp_val ||
                    exp_val < 1.0 || exp_val > 1e9) {
                    return std::nullopt;
                }
                int count = static_cast<int>(exp_val);
                RateTerm powered;
                for (const auto& [sid, p] : base.species) {
                    powered.species[sid] = p * count;
                }
                powered.coefficient = base.coefficient;
                return std::vector<RateTerm>{std::move(powered)};
            }
            return std::nullopt;
        } else if constexpr (std::is_same_v<T, CallExpr>) {
            std::vector<double> vals;
            vals.reserve(v.args.size());
            for (const auto& arg : v.args) {
                auto inner = extract_rate_terms(arg, model, resolver);
                if (!inner.has_value() || inner->size() != 1 || !(*inner)[0].species.empty()) {
                    return std::nullopt;
                }
                vals.push_back((*inner)[0].coefficient);
            }
            auto eval_res = evaluate_math_builtin(v.func, vals);
            if (!eval_res.has_value()) {
                return std::nullopt;
            }
            return make_const(*eval_res);
        } else {
            return std::nullopt;
        }
    }, node->node);
}

std::optional<double> constant_value(std::string_view text, const ConstantResolver& resolver) {
    MathExprPtr expr = parse_expression(text);
    if (!expr) {
        return std::nullopt;
    }
    resolver.set_allow_time(false);
    auto terms = extract_rate_terms(expr, resolver.model(), resolver);
    if (!terms.has_value()) {
        return std::nullopt;
    }
    double sum = 0.0;
    for (const auto& t : *terms) {
        if (!t.species.empty()) {
            return std::nullopt;
        }
        sum += t.coefficient;
    }
    return std::isfinite(sum) ? std::optional<double>(sum) : std::nullopt;
}

// ---------------------------------------------------------------------------
// Delay history & event stoichiometry transfer helpers
// ---------------------------------------------------------------------------

bool delay_is_rewritable(const SBMLModel& model, const std::string& species_id) {
    std::unordered_set<std::string> species_norm;
    for (const auto& [sid, _] : model.species) {
        species_norm.insert(standardize_name(sid));
    }
    std::string target_sp_norm = standardize_name(species_id);
    bool found = false;
    for (const auto& rule : model.rules) {
        if (rule.type != "assignment" || !rule.variable || rule.variable->empty()) {
            continue;
        }
        if (species_norm.count(standardize_name(*rule.variable)) > 0) {
            continue;
        }
        for (const auto& m : find_delay_calls(rule.math)) {
            if (standardize_name(m.arg1) != target_sp_norm) {
                continue;
            }
            if (!fast_number(m.arg2).has_value()) {
                return false;
            }
            found = true;
        }
    }
    for (const auto& expr : model_expressions(model)) {
        for (const auto& m : find_delay_calls(expr)) {
            if (standardize_name(m.arg1) != target_sp_norm) {
                continue;
            }
            bool matched_rule = false;
            for (const auto& rule : model.rules) {
                if (rule.type == "assignment" && rule.math == expr &&
                    rule.variable && !rule.variable->empty() &&
                    species_norm.count(standardize_name(*rule.variable)) == 0) {
                    matched_rule = true;
                    break;
                }
            }
            if (!matched_rule) {
                return false;
            }
        }
    }
    return found;
}

void rewrite_fast_reduction_delays(
    SBMLModel& model,
    const std::unordered_map<std::string, double>& original_amounts,
    double volume,
    const std::unordered_map<std::string, std::string>* reduced_expressions = nullptr) {
    for (auto& rule : model.rules) {
        if (rule.type != "assignment" || !rule.variable || rule.variable->empty()) {
            continue;
        }
        auto matches = find_delay_calls(rule.math);
        if (matches.empty()) {
            continue;
        }
        std::string updated;
        std::size_t cursor = 0;
        for (const auto& m : matches) {
            updated.append(rule.math, cursor, m.start - cursor);
            auto orig_it = original_amounts.find(m.arg1);
            std::optional<double> delay = fast_number(m.arg2);
            bool replaced = false;
            if (orig_it != original_amounts.end() && delay.has_value() && *delay >= 0.0) {
                std::string reduced;
                if (reduced_expressions != nullptr) {
                    auto rit = reduced_expressions->find(m.arg1);
                    if (rit != reduced_expressions->end()) {
                        reduced = rit->second;
                    }
                }
                if (reduced.empty()) {
                    std::string target_norm = standardize_name(m.arg1);
                    for (const auto& other : model.rules) {
                        if (other.type == "assignment" && other.variable &&
                            !other.variable->empty() &&
                            standardize_name(*other.variable) == target_norm) {
                            reduced = other.math;
                            break;
                        }
                    }
                }
                if (!reduced.empty()) {
                    double original = orig_it->second;
                    auto sit = model.species.find(m.arg1);
                    if (sit != model.species.end() && !sit->second.has_only_substance_units) {
                        original = original / volume;
                    }
                    updated += "if(time() <= " + format_number(*delay) + ", " +
                               format_number(original) + ", (" + reduced + "))";
                    replaced = true;
                }
            }
            if (!replaced) {
                updated.append(rule.math, m.start, m.end - m.start);
            }
            cursor = m.end;
        }
        updated.append(rule.math, cursor, rule.math.size() - cursor);
        rule.math = std::move(updated);
    }
}

bool event_stoichiometry_transfer(SBMLModel& model,
                                  const std::string& held_id,
                                  const std::string& state_id,
                                  const std::string& stoich_id,
                                  double volume) {
    bool changed = false;
    std::string held_norm = standardize_name(held_id);
    std::string stoich_norm = standardize_name(stoich_id);
    for (auto& ev : model.events) {
        bool has_held = false;
        std::vector<std::string> held_values;
        std::vector<std::string> stoich_values;
        for (const auto& ea : ev.assignments) {
            std::string vnorm = standardize_name(ea.variable);
            if (vnorm == held_norm) {
                has_held = true;
                held_values.push_back(ea.math);
            }
            if (vnorm == stoich_norm) {
                stoich_values.push_back(ea.math);
            }
        }
        if (!has_held) {
            continue;
        }
        if (held_values.size() != 1 || stoich_values.size() != 1) {
            return false;
        }
        auto added = fast_number(held_values[0]);
        auto new_stoich = fast_number(stoich_values[0]);
        if (!added.has_value() || !new_stoich.has_value() || *new_stoich <= 0.0) {
            return false;
        }
        double increment = *added / (*new_stoich * volume);
        for (auto& ea : ev.assignments) {
            if (standardize_name(ea.variable) == held_norm) {
                ea.variable = state_id;
                ea.math = "((" + state_id + ") + " + format_number(increment) + ")";
                break;
            }
        }
        changed = true;
    }
    return changed;
}

// ---------------------------------------------------------------------------
// Linear solver & coupled linear fast components
// ---------------------------------------------------------------------------

std::optional<std::vector<double>> solve_linear_system(
    const std::vector<std::vector<double>>& matrix,
    const std::vector<double>& rhs) {
    const std::size_t n = rhs.size();
    if (n == 0) {
        return std::vector<double>{};
    }
    if (matrix.size() != n) {
        return std::nullopt;
    }
    std::vector<std::vector<double>> aug(n, std::vector<double>(n + 1, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        if (matrix[i].size() != n) {
            return std::nullopt;
        }
        for (std::size_t j = 0; j < n; ++j) {
            aug[i][j] = matrix[i][j];
        }
        aug[i][n] = rhs[i];
    }
    for (std::size_t i = 0; i < n; ++i) {
        auto& row = aug[i];
        double row_scale = 0.0;
        for (std::size_t j = 0; j <= n; ++j) {
            if (!std::isfinite(row[j])) {
                return std::nullopt;
            }
            if (j < n) {
                row_scale = std::max(row_scale, std::abs(row[j]));
            }
        }
        if (row_scale == 0.0 || !std::isfinite(row_scale)) {
            return std::nullopt;
        }
        for (std::size_t j = 0; j <= n; ++j) {
            row[j] /= row_scale;
        }
    }
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t pivot = col;
        double best = std::abs(aug[col][col]);
        for (std::size_t r = col + 1; r < n; ++r) {
            double cand = std::abs(aug[r][col]);
            if (cand > best) {
                best = cand;
                pivot = r;
            }
        }
        double pivot_val = aug[pivot][col];
        if (!std::isfinite(pivot_val) || std::abs(pivot_val) <= 1e-14) {
            return std::nullopt;
        }
        if (pivot != col) {
            std::swap(aug[col], aug[pivot]);
        }
        double diag = aug[col][col];
        for (std::size_t j = col; j <= n; ++j) {
            aug[col][j] /= diag;
        }
        for (std::size_t r = 0; r < n; ++r) {
            if (r == col) {
                continue;
            }
            double factor = aug[r][col];
            if (factor == 0.0) {
                continue;
            }
            for (std::size_t j = col; j <= n; ++j) {
                aug[r][j] -= factor * aug[col][j];
            }
        }
    }
    std::vector<double> solution(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        solution[i] = aug[i][n];
        if (!std::isfinite(solution[i])) {
            return std::nullopt;
        }
    }
    return solution;
}

std::optional<OrderedMap<std::string, FastReactionOutcome>>
reduce_coupled_linear_fast_component(SBMLModel& model,
                                     const std::vector<SBMLReaction>& component) {
    std::vector<std::string> species_ids;
    std::unordered_set<std::string> seen_species;
    std::unordered_set<std::string> rxn_ids;
    for (const auto& rxn : component) {
        rxn_ids.insert(rxn.id);
    }
    for (const auto& rxn : component) {
        if (rxn.multi_intra_species) {
            return std::nullopt;
        }
        std::vector<SBMLSpeciesReference> reactants, products;
        for (const auto& ref : rxn.reactants) {
            if (!is_ghost_empty_set(ref.species, &model)) {
                reactants.push_back(ref);
            }
        }
        for (const auto& ref : rxn.products) {
            if (!is_ghost_empty_set(ref.species, &model)) {
                products.push_back(ref);
            }
        }
        if (reactants.size() != 1 || products.size() != 1) {
            return std::nullopt;
        }
        const auto& r_ref = reactants[0];
        const auto& p_ref = products[0];
        if (r_ref.species == p_ref.species || r_ref.variable_stoichiometry ||
            p_ref.variable_stoichiometry || r_ref.stoichiometry != 1.0 ||
            p_ref.stoichiometry != 1.0) {
            return std::nullopt;
        }
        for (const std::string& sid : {r_ref.species, p_ref.species}) {
            if (seen_species.insert(sid).second) {
                species_ids.push_back(sid);
            }
        }
    }
    const std::size_t n = species_ids.size();
    if (n < 3) {
        return std::nullopt;
    }
    auto expressions = model_expressions(model);
    for (const auto& expr : expressions) {
        if (contains_delay_call(expr)) {
            return std::nullopt;
        }
    }
    for (const auto& expr : expressions) {
        auto names = extract_ident_tokens(expr);
        for (const auto& nm : names) {
            if (rxn_ids.count(nm) > 0) {
                return std::nullopt;
            }
        }
        if (names.count("rateOf") > 0) {
            for (const auto& nm : names) {
                if (seen_species.count(nm) > 0) {
                    return std::nullopt;
                }
            }
        }
    }

    std::vector<const SBMLSpecies*> typed_species;
    typed_species.reserve(n);
    for (const auto& sid : species_ids) {
        auto it = model.species.find(sid);
        if (it == model.species.end()) {
            return std::nullopt;
        }
        typed_species.push_back(&it->second);
    }
    const std::string& shared_comp = typed_species[0]->compartment;
    const bool shared_sub = typed_species[0]->has_only_substance_units;
    auto controlled = controlled_symbols(model);
    auto delayed = delayed_species(model);
    for (const SBMLSpecies* item : typed_species) {
        if (item->compartment != shared_comp ||
            item->has_only_substance_units != shared_sub ||
            item->constant || item->boundary_condition) {
            return std::nullopt;
        }
        if (!(item->initial_amount_set.value_or(false) ||
              item->initial_concentration_set.value_or(false))) {
            return std::nullopt;
        }
        if ((item->conversion_factor.has_value() && !item->conversion_factor->empty()) ||
            (model.conversion_factor.has_value() && !model.conversion_factor->empty())) {
            return std::nullopt;
        }
        std::string norm = standardize_name(item->id);
        if (controlled.count(norm) > 0 || delayed.count(norm) > 0) {
            return std::nullopt;
        }
    }
    auto comp_it = model.compartments.find(shared_comp);
    if (comp_it == model.compartments.end() || !comp_it->second.constant ||
        controlled.count(standardize_name(comp_it->second.id)) > 0) {
        return std::nullopt;
    }
    double volume = compartment_volume(model, *typed_species[0]);
    if (!std::isfinite(volume) || volume <= 0.0) {
        return std::nullopt;
    }

    std::unordered_map<std::string, std::size_t> index_of;
    for (std::size_t idx = 0; idx < n; ++idx) {
        index_of[species_ids[idx]] = idx;
    }
    std::vector<std::vector<double>> generator(n, std::vector<double>(n, 0.0));
    for (const auto& rxn : component) {
        std::string r_sid, p_sid;
        for (const auto& ref : rxn.reactants) {
            if (!is_ghost_empty_set(ref.species, &model)) {
                r_sid = ref.species;
                break;
            }
        }
        for (const auto& ref : rxn.products) {
            if (!is_ghost_empty_set(ref.species, &model)) {
                p_sid = ref.species;
                break;
            }
        }
        MathExprPtr expr = parse_expression(kinetic_law_math(rxn));
        if (!expr) {
            return std::nullopt;
        }
        expr = inline_function_calls(expr, model.function_definitions);
        ConstantResolver resolver(model, rxn);
        auto terms = extract_rate_terms(expr, model, resolver);
        if (!terms.has_value()) {
            return std::nullopt;
        }
        std::vector<RateTerm> active;
        for (const auto& t : *terms) {
            if (t.coefficient != 0.0) {
                active.push_back(t);
            }
        }
        if (active.size() != 2) {
            return std::nullopt;
        }
        const RateTerm* r_term = nullptr;
        const RateTerm* p_term = nullptr;
        for (const auto& t : active) {
            if (t.species.size() == 1 && t.species.begin()->first == r_sid &&
                t.species.begin()->second == 1) {
                r_term = &t;
            } else if (t.species.size() == 1 && t.species.begin()->first == p_sid &&
                       t.species.begin()->second == 1) {
                p_term = &t;
            }
        }
        if (r_term == nullptr || p_term == nullptr ||
            r_term->coefficient <= 0.0 || p_term->coefficient >= 0.0) {
            return std::nullopt;
        }
        double kf = r_term->coefficient;
        double kr = -p_term->coefficient;
        if (!std::isfinite(kf) || !std::isfinite(kr) || kf <= 0.0 || kr <= 0.0) {
            return std::nullopt;
        }
        std::size_t ri = index_of[r_sid];
        std::size_t pi_idx = index_of[p_sid];
        generator[ri][ri] -= kf;
        generator[pi_idx][ri] += kf;
        generator[pi_idx][pi_idx] -= kr;
        generator[ri][pi_idx] += kr;
    }

    std::vector<std::vector<double>> system(n);
    for (std::size_t i = 0; i + 1 < n; ++i) {
        system[i] = generator[i];
    }
    system[n - 1] = std::vector<double>(n, 1.0);
    std::vector<double> rhs(n, 0.0);
    rhs[n - 1] = 1.0;

    auto pi = solve_linear_system(system, rhs);
    if (!pi.has_value()) {
        return std::nullopt;
    }
    for (double val : *pi) {
        if (val <= 1e-12) {
            return std::nullopt;
        }
    }
    double q_norm = 0.0;
    for (const auto& row : generator) {
        for (double x : row) {
            q_norm = std::max(q_norm, std::abs(x));
        }
    }
    if (q_norm == 0.0 || !std::isfinite(q_norm)) {
        return std::nullopt;
    }
    for (const auto& row : generator) {
        double residual = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            residual += row[j] * (*pi)[j];
        }
        if (std::abs(residual) > 1e-10 * q_norm) {
            return std::nullopt;
        }
    }

    std::vector<double> initial_amounts;
    initial_amounts.reserve(n);
    double sum_amounts = 0.0;
    for (const SBMLSpecies* item : typed_species) {
        auto amt = species_amount(model, *item);
        if (!amt.has_value() || *amt < 0.0) {
            return std::nullopt;
        }
        initial_amounts.push_back(*amt);
        sum_amounts += *amt;
    }
    double symbol_scale = shared_sub ? 1.0 : (1.0 / volume);
    double pool0 = sum_amounts * symbol_scale;
    if (pool0 < 0.0 || !std::isfinite(pool0)) {
        return std::nullopt;
    }

    std::string pool_name =
        unique_identifier(model, "__fast_pool_" + standardize_name(component[0].id));
    std::vector<std::string> pool_rates;
    for (const auto& [slow_id, slow] : model.reactions) {
        if (rxn_ids.count(slow_id) > 0) {
            continue;
        }
        for (const auto& ref : slow.reactants) {
            if (seen_species.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return std::nullopt;
            }
        }
        for (const auto& ref : slow.products) {
            if (seen_species.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return std::nullopt;
            }
        }
        double net = 0.0;
        for (const auto& sid : species_ids) {
            net += signed_stoichiometry(slow, sid);
        }
        if (net != 0.0) {
            auto rate = global_kinetic_law(slow);
            if (!rate.has_value()) {
                return std::nullopt;
            }
            pool_rates.push_back("(" + format_number(symbol_scale * net) + ") * (" + *rate + ")");
        }
    }

    for (std::size_t i = 0; i < n; ++i) {
        double val = (*pi)[i] * pool0;
        auto& sp = model.species[species_ids[i]];
        set_species_amount(model, sp, sp.has_only_substance_units ? val : val * volume);
    }
    SBMLParameter pool_param;
    pool_param.id = pool_name;
    pool_param.name = pool_name;
    pool_param.value = pool0;
    pool_param.constant = false;
    pool_param.value_set = true;
    model.parameters.insert_or_assign(pool_name, std::move(pool_param));

    add_rate_rule(model, pool_name, join_plus(pool_rates));
    for (std::size_t i = 0; i < n; ++i) {
        add_assignment_rule(model, species_ids[i], "(" + format_number((*pi)[i]) + ") * " + pool_name);
    }
    for (const auto& rxn : component) {
        model.reactions.erase(rxn.id);
    }
    move_fast_species_to_modifiers(model, seen_species);

    std::string joined_species;
    for (std::size_t i = 0; i < n; ++i) {
        if (i > 0) {
            joined_species.push_back('+');
        }
        joined_species += species_ids[i];
    }
    std::string detail =
        "the coupled linear fast subsystem is reconstructed on the conserved pool " +
        pool_name + "=" + joined_species;

    OrderedMap<std::string, FastReactionOutcome> out;
    for (const auto& rxn : component) {
        out.insert_or_assign(rxn.id, FastReactionOutcome{rxn.id, true, detail, ""});
    }
    return out;
}

// ---------------------------------------------------------------------------
// Bimolecular & homodimer equilibrium reductions
// ---------------------------------------------------------------------------

FastReactionOutcome reduce_bimolecular_equilibrium(
    SBMLModel& model,
    const SBMLReaction& reaction,
    const std::vector<SBMLSpeciesReference>& pair,
    const SBMLSpeciesReference& complex_ref,
    bool dissociation) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    const auto& a_ref = pair[0];
    const auto& b_ref = pair[1];
    std::array<std::string, 3> identifiers = {a_ref.species, b_ref.species, complex_ref.species};
    if (std::unordered_set<std::string>(identifiers.begin(), identifiers.end()).size() != 3) {
        return refuse("the fast reaction does not convert three distinct species");
    }
    for (const auto& expr : model_expressions(model)) {
        if (contains_delay_call(expr)) {
            return refuse("the bimolecular pool projection cannot preserve delayed prehistory");
        }
    }
    for (const auto* ref : {&a_ref, &b_ref, &complex_ref}) {
        if (ref->variable_stoichiometry || ref->stoichiometry != 1.0) {
            return refuse("the bimolecular fast reaction requires unit stoichiometry");
        }
    }
    std::array<const SBMLSpecies*, 3> species_ptrs{};
    for (std::size_t i = 0; i < 3; ++i) {
        auto it = model.species.find(identifiers[i]);
        if (it == model.species.end()) {
            return refuse("the fast reaction refers to a species the model does not define");
        }
        species_ptrs[i] = &it->second;
    }
    const SBMLSpecies* a_sp = species_ptrs[0];
    const SBMLSpecies* b_sp = species_ptrs[1];
    const SBMLSpecies* c_sp = species_ptrs[2];
    if (a_sp->compartment != b_sp->compartment || a_sp->compartment != c_sp->compartment) {
        return refuse("the fast reaction's species must share one compartment");
    }
    if (a_sp->has_only_substance_units != b_sp->has_only_substance_units ||
        a_sp->has_only_substance_units != c_sp->has_only_substance_units) {
        return refuse("the fast reaction's species must use the same quantity kind");
    }
    auto controlled = controlled_symbols(model);
    auto delayed = delayed_species(model);
    for (const SBMLSpecies* item : species_ptrs) {
        if (item->constant || item->boundary_condition) {
            return refuse("species \"" + item->id + "\" must be mutable with boundaryCondition=false");
        }
        if (!(item->initial_amount_set.value_or(false) ||
              item->initial_concentration_set.value_or(false))) {
            return refuse("species \"" + item->id + "\" has no initial value");
        }
        if ((item->conversion_factor.has_value() && !item->conversion_factor->empty()) ||
            (model.conversion_factor.has_value() && !model.conversion_factor->empty())) {
            return refuse("the bimolecular pool lowering does not carry conversion factors");
        }
        std::string norm = standardize_name(item->id);
        if (controlled.count(norm) > 0) {
            return refuse("species \"" + item->id + "\" is reassigned by a rule or event");
        }
        if (delayed.count(norm) > 0) {
            return refuse("species \"" + item->id + "\" is read by a delay expression");
        }
    }
    auto comp_it = model.compartments.find(a_sp->compartment);
    if (comp_it == model.compartments.end() || !comp_it->second.constant) {
        return refuse("the fast reaction requires a constant shared compartment");
    }
    if (controlled.count(standardize_name(comp_it->second.id)) > 0) {
        return refuse("compartment \"" + comp_it->second.id + "\" is reassigned by a rule or event");
    }
    double volume = compartment_volume(model, *a_sp);
    if (!std::isfinite(volume) || volume <= 0.0) {
        return refuse("the fast reaction's compartment has no usable volume");
    }

    MathExprPtr expr = parse_expression(kinetic_law_math(reaction));
    if (!expr) {
        return refuse("the fast reaction's kinetic law is not a supported expression");
    }
    expr = inline_function_calls(expr, model.function_definitions);
    ConstantResolver resolver(model, reaction);
    auto raw_terms = extract_rate_terms(expr, model, resolver);
    if (!raw_terms.has_value() || raw_terms->size() != 2) {
        return refuse("the fast rate must be a two-term constant-coefficient mass action law");
    }
    std::vector<RateTerm> terms;
    for (const auto& t : *raw_terms) {
        if (t.coefficient != 0.0) {
            terms.push_back(t);
        }
    }
    std::map<std::string, int> pair_sig;
    pair_sig[a_ref.species] = 1;
    pair_sig[b_ref.species] = 1;
    std::map<std::string, int> complex_sig;
    complex_sig[complex_ref.species] = 1;

    const RateTerm* pair_term = nullptr;
    const RateTerm* complex_term = nullptr;
    for (const auto& t : terms) {
        if (t.species == pair_sig && pair_term == nullptr) {
            pair_term = &t;
        } else if (t.species == complex_sig && complex_term == nullptr) {
            complex_term = &t;
        }
    }

    double equilibrium_constant = 0.0;
    if (dissociation) {
        if (terms.size() != 2 || complex_term == nullptr || pair_term == nullptr ||
            complex_term->coefficient <= 0.0 || pair_term->coefficient >= 0.0) {
            return refuse("the fast rate must be positive kf*C minus positive kr*A*B");
        }
        equilibrium_constant = complex_term->coefficient / (-pair_term->coefficient);
    } else {
        if (terms.size() != 2 || pair_term == nullptr || complex_term == nullptr ||
            pair_term->coefficient <= 0.0 || complex_term->coefficient >= 0.0) {
            return refuse("the fast rate must be positive kf*A*B minus positive kr*C");
        }
        equilibrium_constant = (-complex_term->coefficient) / pair_term->coefficient;
    }
    if (!std::isfinite(equilibrium_constant) || equilibrium_constant <= 0.0) {
        return refuse("the fast rate has no finite positive equilibrium constant");
    }

    std::array<double, 3> initial{};
    for (std::size_t i = 0; i < 3; ++i) {
        auto amt = species_amount(model, *species_ptrs[i]);
        if (!amt.has_value()) {
            return refuse("the fast reaction's species have no usable initial amount");
        }
        initial[i] = *amt;
    }
    double amount_a = initial[0], amount_b = initial[1], amount_c = initial[2];
    if (std::min({amount_a, amount_b, amount_c}) < 0.0) {
        return refuse("the fast reaction's species have a negative initial amount");
    }
    bool sub_units = a_sp->has_only_substance_units;
    double pool_a0 = sub_units ? (amount_a + amount_c) : ((amount_a + amount_c) / volume);
    double pool_b0 = sub_units ? (amount_b + amount_c) : ((amount_b + amount_c) / volume);

    std::string pool_a = unique_identifier(model, "__fast_pool_a_" + standardize_name(reaction.id));
    std::string pool_b = unique_identifier(model, "__fast_pool_b_" + standardize_name(reaction.id));
    double symbol_scale = sub_units ? 1.0 : (1.0 / volume);

    std::unordered_set<std::string> participants(identifiers.begin(), identifiers.end());
    std::vector<std::string> pool_rate_a;
    std::vector<std::string> pool_rate_b;
    for (const auto& [slow_id, slow] : model.reactions) {
        if (slow_id == reaction.id) {
            continue;
        }
        for (const auto& ref : slow.reactants) {
            if (participants.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return refuse("reaction \"" + slow.id +
                              "\" changes a fast-equilibrium species with variable stoichiometry");
            }
        }
        for (const auto& ref : slow.products) {
            if (participants.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return refuse("reaction \"" + slow.id +
                              "\" changes a fast-equilibrium species with variable stoichiometry");
            }
        }
        double sigma_a = signed_stoichiometry(slow, a_sp->id);
        double sigma_b = signed_stoichiometry(slow, b_sp->id);
        double sigma_c = signed_stoichiometry(slow, c_sp->id);
        if (sigma_a + sigma_c != 0.0) {
            auto rate = global_kinetic_law(slow);
            if (!rate.has_value()) {
                return refuse("reaction \"" + slow.id + "\" has no usable kinetic law for pool A");
            }
            pool_rate_a.push_back("(" + format_number(symbol_scale * (sigma_a + sigma_c)) +
                                  ") * (" + *rate + ")");
        }
        if (sigma_b + sigma_c != 0.0) {
            auto rate = global_kinetic_law(slow);
            if (!rate.has_value()) {
                return refuse("reaction \"" + slow.id + "\" has no usable kinetic law for pool B");
            }
            pool_rate_b.push_back("(" + format_number(symbol_scale * (sigma_b + sigma_c)) +
                                  ") * (" + *rate + ")");
        }
    }

    double sum_abk = pool_a0 + pool_b0 + equilibrium_constant;
    double diff = pool_a0 - pool_b0;
    double discriminant = diff * diff + equilibrium_constant *
                          (equilibrium_constant + 2.0 * (pool_a0 + pool_b0));
    if (pool_a0 < 0.0 || pool_b0 < 0.0 || !std::isfinite(discriminant) || discriminant < 0.0) {
        return refuse("the initial pools have no real nonnegative fast equilibrium");
    }
    double denom = sum_abk + std::sqrt(discriminant);
    if (!std::isfinite(denom) || denom <= 0.0) {
        return refuse("the initial fast equilibrium is outside the nonnegative branch");
    }
    double c0 = (2.0 * pool_a0 * pool_b0) / denom;
    if (!std::isfinite(c0) || c0 < 0.0 || c0 > std::min(pool_a0, pool_b0)) {
        return refuse("the initial fast equilibrium is outside the nonnegative branch");
    }

    std::string kd_text = format_number(equilibrium_constant);
    std::string c_expr =
        "((2 * " + pool_a + " * " + pool_b + ") / ((" + pool_a + " + " + pool_b + " + " +
        kd_text + ") + sqrt((" + pool_a + " - " + pool_b + ")^2 + (" + kd_text + ") * (" +
        kd_text + " + 2 * (" + pool_a + " + " + pool_b + ")))))";

    std::array<double, 3> new_vals = {pool_a0 - c0, pool_b0 - c0, c0};
    for (std::size_t i = 0; i < 3; ++i) {
        auto& sp = model.species[identifiers[i]];
        set_species_amount(model, sp, sp.has_only_substance_units ? new_vals[i] : (new_vals[i] * volume));
    }
    for (const auto& [pname, pval] : {std::pair{pool_a, pool_a0}, std::pair{pool_b, pool_b0}}) {
        SBMLParameter p;
        p.id = pname;
        p.name = pname;
        p.value = pval;
        p.constant = false;
        p.value_set = true;
        model.parameters.insert_or_assign(pname, std::move(p));
    }
    add_rate_rule(model, pool_a, join_plus(pool_rate_a));
    add_rate_rule(model, pool_b, join_plus(pool_rate_b));
    add_assignment_rule(model, identifiers[0], pool_a + " - " + c_expr);
    add_assignment_rule(model, identifiers[1], pool_b + " - " + c_expr);
    add_assignment_rule(model, identifiers[2], c_expr);

    std::string a_id = identifiers[0];
    std::string b_id = identifiers[1];
    std::string c_id = identifiers[2];
    model.reactions.erase(reaction.id);
    move_fast_species_to_modifiers(model, participants);
    return FastReactionOutcome{
        reaction.id,
        true,
        "the fast equilibrium is reconstructed on the conserved pools " + pool_a + "=" + a_id +
            "+" + c_id + " and " + pool_b + "=" + b_id + "+" + c_id,
        "",
    };
}

FastReactionOutcome reduce_homodimer_equilibrium(SBMLModel& model,
                                                 const SBMLReaction& reaction,
                                                 const std::string& monomer_id,
                                                 const std::string& dimer_id,
                                                 double equilibrium_constant) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    auto expressions = model_expressions(model);
    for (const auto& expr : expressions) {
        if (contains_delay_call(expr)) {
            return refuse("the homodimer pool projection cannot preserve delayed prehistory");
        }
    }
    for (const auto& expr : expressions) {
        auto names = extract_ident_tokens(expr);
        if (names.count(reaction.id) > 0) {
            return refuse("an expression reads the fast reaction \"" + reaction.id + "\"'s rate");
        }
        if (names.count("rateOf") > 0 &&
            (names.count(monomer_id) > 0 || names.count(dimer_id) > 0)) {
            return refuse("an expression reads the rate of change of a fast-equilibrium species");
        }
    }
    auto a_it = model.species.find(monomer_id);
    auto c_it = model.species.find(dimer_id);
    if (a_it == model.species.end() || c_it == model.species.end()) {
        return refuse("the fast reaction refers to a species the model does not define");
    }
    const SBMLSpecies* a_sp = &a_it->second;
    const SBMLSpecies* c_sp = &c_it->second;
    if (a_sp->compartment != c_sp->compartment) {
        return refuse("the fast reaction's species must share one compartment");
    }
    if (a_sp->has_only_substance_units != c_sp->has_only_substance_units) {
        return refuse("the fast reaction's species must use the same quantity kind");
    }
    auto controlled = controlled_symbols(model);
    auto delayed = delayed_species(model);
    for (const SBMLSpecies* item : {a_sp, c_sp}) {
        if (item->constant || item->boundary_condition) {
            return refuse("species \"" + item->id + "\" must be mutable with boundaryCondition=false");
        }
        if (!(item->initial_amount_set.value_or(false) ||
              item->initial_concentration_set.value_or(false))) {
            return refuse("species \"" + item->id + "\" has no initial value");
        }
        if ((item->conversion_factor.has_value() && !item->conversion_factor->empty()) ||
            (model.conversion_factor.has_value() && !model.conversion_factor->empty())) {
            return refuse("the homodimer pool lowering does not carry conversion factors");
        }
        std::string norm = standardize_name(item->id);
        if (controlled.count(norm) > 0) {
            return refuse("species \"" + item->id + "\" is reassigned by a rule or event");
        }
        if (delayed.count(norm) > 0) {
            return refuse("species \"" + item->id + "\" is read by a delay expression");
        }
    }
    auto comp_it = model.compartments.find(a_sp->compartment);
    if (comp_it == model.compartments.end() || !comp_it->second.constant) {
        return refuse("the fast reaction requires a constant shared compartment");
    }
    if (controlled.count(standardize_name(comp_it->second.id)) > 0) {
        return refuse("compartment \"" + comp_it->second.id + "\" is reassigned by a rule or event");
    }
    double volume = compartment_volume(model, *a_sp);
    if (!std::isfinite(volume) || volume <= 0.0) {
        return refuse("the fast reaction's compartment has no usable volume");
    }
    if (!std::isfinite(equilibrium_constant) || equilibrium_constant <= 0.0) {
        return refuse("the fast rate has no finite positive equilibrium constant");
    }

    auto amount_a = species_amount(model, *a_sp);
    auto amount_c = species_amount(model, *c_sp);
    if (!amount_a.has_value() || !amount_c.has_value() || std::min(*amount_a, *amount_c) < 0.0) {
        return refuse("the fast reaction's species have no nonnegative initial amounts");
    }
    bool sub_units = a_sp->has_only_substance_units;
    double symbol_scale = sub_units ? 1.0 : (1.0 / volume);
    double pool0 = (*amount_a + 2.0 * (*amount_c)) * symbol_scale;
    if (pool0 < 0.0 || !std::isfinite(pool0)) {
        return refuse("the initial pool has no real nonnegative fast equilibrium");
    }

    double kd = equilibrium_constant;
    double ratio = 8.0 * (pool0 / kd);
    if (!std::isfinite(ratio) || ratio < 0.0) {
        return refuse("the initial fast equilibrium is outside the nonnegative branch");
    }
    double a0 = (2.0 * pool0) / (1.0 + std::sqrt(1.0 + ratio));
    double c0 = (pool0 - a0) / 2.0;
    if (!std::isfinite(a0) || !std::isfinite(c0) || a0 < -1e-12 || c0 < -1e-12) {
        return refuse("the initial fast equilibrium is outside the nonnegative branch");
    }
    a0 = std::max(0.0, a0);
    c0 = std::max(0.0, c0);

    std::string pool_name = unique_identifier(model, "__fast_pool_" + standardize_name(reaction.id));
    std::vector<std::string> pool_rates;
    std::unordered_set<std::string> participants = {monomer_id, dimer_id};
    for (const auto& [slow_id, slow] : model.reactions) {
        if (slow_id == reaction.id) {
            continue;
        }
        for (const auto& ref : slow.reactants) {
            if (participants.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return refuse("reaction \"" + slow.id +
                              "\" changes a fast-equilibrium species with variable stoichiometry");
            }
        }
        for (const auto& ref : slow.products) {
            if (participants.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return refuse("reaction \"" + slow.id +
                              "\" changes a fast-equilibrium species with variable stoichiometry");
            }
        }
        double sigma_a = signed_stoichiometry(slow, monomer_id);
        double sigma_c = signed_stoichiometry(slow, dimer_id);
        double net = sigma_a + 2.0 * sigma_c;
        if (net != 0.0) {
            auto rate = global_kinetic_law(slow);
            if (!rate.has_value()) {
                return refuse("reaction \"" + slow.id +
                              "\" has no usable kinetic law for homodimer pool");
            }
            pool_rates.push_back("(" + format_number(symbol_scale * net) + ") * (" + *rate + ")");
        }
    }

    std::string kd_text = format_number(kd);
    std::string a_expr = "((2 * " + pool_name + ") / (1 + sqrt(1 + (8 * " + pool_name + ") / (" +
                         kd_text + "))))";
    std::string c_expr = "((" + pool_name + " - (" + a_expr + ")) / 2)";

    {
        auto& mut_a = model.species[monomer_id];
        set_species_amount(model, mut_a, mut_a.has_only_substance_units ? a0 : (a0 * volume));
    }
    {
        auto& mut_c = model.species[dimer_id];
        set_species_amount(model, mut_c, mut_c.has_only_substance_units ? c0 : (c0 * volume));
    }
    SBMLParameter pool_param;
    pool_param.id = pool_name;
    pool_param.name = pool_name;
    pool_param.value = pool0;
    pool_param.constant = false;
    pool_param.value_set = true;
    model.parameters.insert_or_assign(pool_name, std::move(pool_param));

    add_rate_rule(model, pool_name, join_plus(pool_rates));
    add_assignment_rule(model, monomer_id, a_expr);
    add_assignment_rule(model, dimer_id, c_expr);

    model.reactions.erase(reaction.id);
    move_fast_species_to_modifiers(model, participants);
    return FastReactionOutcome{
        reaction.id,
        true,
        "the fast homodimer equilibrium is reconstructed on the conserved pool " + pool_name +
            "=" + monomer_id + "+2*" + dimer_id,
        "",
    };
}

FastReactionOutcome reduce_bimolecular_exchange_equilibrium(
    SBMLModel& model,
    const SBMLReaction& reaction,
    const std::vector<SBMLSpeciesReference>& reactants,
    const std::vector<SBMLSpeciesReference>& products) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    const auto& a_ref = reactants[0];
    const auto& b_ref = reactants[1];
    const auto& c_ref = products[0];
    const auto& d_ref = products[1];
    std::array<std::string, 4> identifiers = {
        a_ref.species, b_ref.species, c_ref.species, d_ref.species};
    if (std::unordered_set<std::string>(identifiers.begin(), identifiers.end()).size() != 4) {
        return refuse("the fast exchange reaction does not convert four distinct species");
    }
    auto expressions = model_expressions(model);
    for (const auto& expr : expressions) {
        if (contains_delay_call(expr)) {
            return refuse("the bimolecular exchange projection cannot preserve delayed prehistory");
        }
    }
    for (const auto& expr : expressions) {
        auto names = extract_ident_tokens(expr);
        if (names.count(reaction.id) > 0) {
            return refuse("an expression reads the fast reaction \"" + reaction.id + "\"'s rate");
        }
        if (names.count("rateOf") > 0) {
            for (const auto& id : identifiers) {
                if (names.count(id) > 0) {
                    return refuse("an expression reads the rate of change of a fast-equilibrium species");
                }
            }
        }
    }
    for (const auto* ref : {&a_ref, &b_ref, &c_ref, &d_ref}) {
        if (ref->variable_stoichiometry || ref->stoichiometry != 1.0) {
            return refuse("the bimolecular exchange fast reaction requires unit stoichiometry");
        }
    }
    std::array<const SBMLSpecies*, 4> species_ptrs{};
    for (std::size_t i = 0; i < 4; ++i) {
        auto it = model.species.find(identifiers[i]);
        if (it == model.species.end()) {
            return refuse("the fast reaction refers to a species the model does not define");
        }
        species_ptrs[i] = &it->second;
    }
    const std::string& shared_comp = species_ptrs[0]->compartment;
    const bool shared_sub = species_ptrs[0]->has_only_substance_units;
    for (std::size_t i = 1; i < 4; ++i) {
        if (species_ptrs[i]->compartment != shared_comp) {
            return refuse("the fast reaction's species must share one compartment");
        }
        if (species_ptrs[i]->has_only_substance_units != shared_sub) {
            return refuse("the fast reaction's species must use the same quantity kind");
        }
    }
    auto controlled = controlled_symbols(model);
    auto delayed = delayed_species(model);
    for (const SBMLSpecies* item : species_ptrs) {
        if (item->constant || item->boundary_condition) {
            return refuse("species \"" + item->id + "\" must be mutable with boundaryCondition=false");
        }
        if (!(item->initial_amount_set.value_or(false) ||
              item->initial_concentration_set.value_or(false))) {
            return refuse("species \"" + item->id + "\" has no initial value");
        }
        if ((item->conversion_factor.has_value() && !item->conversion_factor->empty()) ||
            (model.conversion_factor.has_value() && !model.conversion_factor->empty())) {
            return refuse("the bimolecular exchange lowering does not carry conversion factors");
        }
        std::string norm = standardize_name(item->id);
        if (controlled.count(norm) > 0) {
            return refuse("species \"" + item->id + "\" is reassigned by a rule or event");
        }
        if (delayed.count(norm) > 0) {
            return refuse("species \"" + item->id + "\" is read by a delay expression");
        }
    }
    auto comp_it = model.compartments.find(shared_comp);
    if (comp_it == model.compartments.end() || !comp_it->second.constant) {
        return refuse("the fast reaction requires a constant shared compartment");
    }
    if (controlled.count(standardize_name(comp_it->second.id)) > 0) {
        return refuse("compartment \"" + comp_it->second.id + "\" is reassigned by a rule or event");
    }
    double volume = compartment_volume(model, *species_ptrs[0]);
    if (!std::isfinite(volume) || volume <= 0.0) {
        return refuse("the fast reaction's compartment has no usable volume");
    }

    MathExprPtr expr = parse_expression(kinetic_law_math(reaction));
    if (!expr) {
        return refuse("the fast reaction's kinetic law is not a supported expression");
    }
    expr = inline_function_calls(expr, model.function_definitions);
    ConstantResolver resolver(model, reaction);
    auto raw_terms = extract_rate_terms(expr, model, resolver);
    if (!raw_terms.has_value()) {
        return refuse("the fast rate must be a two-term constant-coefficient mass action law");
    }
    std::vector<RateTerm> terms;
    for (const auto& t : *raw_terms) {
        if (t.coefficient != 0.0) {
            terms.push_back(t);
        }
    }
    std::map<std::string, int> reactant_sig{{a_ref.species, 1}, {b_ref.species, 1}};
    std::map<std::string, int> product_sig{{c_ref.species, 1}, {d_ref.species, 1}};
    const RateTerm* r_term = nullptr;
    const RateTerm* p_term = nullptr;
    for (const auto& t : terms) {
        if (t.species == reactant_sig && r_term == nullptr) {
            r_term = &t;
        } else if (t.species == product_sig && p_term == nullptr) {
            p_term = &t;
        }
    }
    if (terms.size() != 2 || r_term == nullptr || p_term == nullptr ||
        r_term->coefficient <= 0.0 || p_term->coefficient >= 0.0) {
        return refuse("the fast rate must be positive kf*A*B minus positive kr*C*D");
    }
    double k_eq = r_term->coefficient / (-p_term->coefficient);
    if (!std::isfinite(k_eq) || k_eq <= 0.0) {
        return refuse("the fast rate has no finite positive equilibrium constant");
    }

    std::array<double, 4> initial{};
    for (std::size_t i = 0; i < 4; ++i) {
        auto amt = species_amount(model, *species_ptrs[i]);
        if (!amt.has_value()) {
            return refuse("the fast reaction's species have no usable initial amounts");
        }
        initial[i] = *amt;
    }
    double amt_a = initial[0], amt_b = initial[1], amt_c = initial[2], amt_d = initial[3];
    if (std::min({amt_a, amt_b, amt_c, amt_d}) < 0.0) {
        return refuse("the fast reaction's species have a negative initial amount");
    }
    double symbol_scale = shared_sub ? 1.0 : (1.0 / volume);
    double p0 = (amt_a + amt_c) * symbol_scale;
    double q0 = (amt_b + amt_c) * symbol_scale;
    double r0 = (amt_a + amt_d) * symbol_scale;

    double c0 = 0.0;
    if (std::abs(k_eq - 1.0) <= 1e-12) {
        if (q0 + r0 <= 0.0) {
            return refuse("the initial exchange pools sum to zero at K=1");
        }
        c0 = (p0 * q0) / (q0 + r0);
    } else {
        double quad_a = k_eq - 1.0;
        double quad_b = k_eq * (p0 + q0) + (r0 - p0);
        double four_a_k = 4.0 * quad_a * k_eq;
        double disc = quad_b * quad_b - four_a_k * p0 * q0;
        if (!std::isfinite(four_a_k) || !std::isfinite(disc) || disc < -1e-12) {
            return refuse("the initial pools have no real fast exchange equilibrium");
        }
        double sqrt_disc = std::sqrt(std::max(0.0, disc));
        if (quad_b > 0.0) {
            c0 = (2.0 * k_eq * p0 * q0) / (quad_b + sqrt_disc);
        } else {
            c0 = (quad_b - sqrt_disc) / (2.0 * quad_a);
        }
    }
    double a0 = p0 - c0, b0 = q0 - c0, d0 = r0 - p0 + c0;
    if (!std::isfinite(a0) || !std::isfinite(b0) || !std::isfinite(c0) || !std::isfinite(d0) ||
        std::min({a0, b0, c0, d0}) < -1e-10) {
        return refuse("the initial fast exchange equilibrium is outside the nonnegative branch");
    }
    a0 = std::max(0.0, a0);
    b0 = std::max(0.0, b0);
    c0 = std::max(0.0, c0);
    d0 = std::max(0.0, d0);

    std::string std_rxn = standardize_name(reaction.id);
    std::string pool_p = unique_identifier(model, "__fast_pool_p_" + std_rxn);
    std::string pool_q = unique_identifier(model, "__fast_pool_q_" + std_rxn);
    std::string pool_r = unique_identifier(model, "__fast_pool_r_" + std_rxn);
    std::vector<std::string> rate_p, rate_q, rate_r;
    std::unordered_set<std::string> participants(identifiers.begin(), identifiers.end());

    for (const auto& [slow_id, slow] : model.reactions) {
        if (slow_id == reaction.id) {
            continue;
        }
        for (const auto& ref : slow.reactants) {
            if (participants.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return refuse("reaction \"" + slow.id +
                              "\" changes a fast-equilibrium species with variable stoichiometry");
            }
        }
        for (const auto& ref : slow.products) {
            if (participants.count(ref.species) > 0 && ref.variable_stoichiometry) {
                return refuse("reaction \"" + slow.id +
                              "\" changes a fast-equilibrium species with variable stoichiometry");
            }
        }
        double sa = signed_stoichiometry(slow, identifiers[0]);
        double sb = signed_stoichiometry(slow, identifiers[1]);
        double sc = signed_stoichiometry(slow, identifiers[2]);
        double sd = signed_stoichiometry(slow, identifiers[3]);
        if ((sa + sc) != 0.0 || (sb + sc) != 0.0 || (sa + sd) != 0.0) {
            auto rate = global_kinetic_law(slow);
            if (!rate.has_value()) {
                return refuse("reaction \"" + slow.id +
                              "\" has no usable kinetic law for exchange pools");
            }
            if ((sa + sc) != 0.0) {
                rate_p.push_back("(" + format_number(symbol_scale * (sa + sc)) + ") * (" +
                                 *rate + ")");
            }
            if ((sb + sc) != 0.0) {
                rate_q.push_back("(" + format_number(symbol_scale * (sb + sc)) + ") * (" +
                                 *rate + ")");
            }
            if ((sa + sd) != 0.0) {
                rate_r.push_back("(" + format_number(symbol_scale * (sa + sd)) + ") * (" +
                                 *rate + ")");
            }
        }
    }

    std::string c_expr;
    if (std::abs(k_eq - 1.0) <= 1e-12) {
        c_expr = "if((" + pool_q + " + " + pool_r + ") > 0, ((" + pool_p + " * " + pool_q +
                 ") / (" + pool_q + " + " + pool_r + ")), 0)";
    } else {
        double quad_a = k_eq - 1.0;
        std::string k_text = format_number(k_eq);
        std::string b_expr = "(" + k_text + " * (" + pool_p + " + " + pool_q + ") + (" +
                             pool_r + " - " + pool_p + "))";
        std::string disc_expr = "max(0, (" + b_expr + ")^2 - (" +
                                format_number(4.0 * quad_a * k_eq) + ") * " + pool_p + " * " +
                                pool_q + ")";
        c_expr = "if((" + b_expr + ") > 0, (((" + format_number(2.0 * k_eq) + ") * " +
                 pool_p + " * " + pool_q + ") / ((" + b_expr + ") + sqrt(" + disc_expr +
                 "))), (((" + b_expr + ") - sqrt(" + disc_expr + ")) / (" +
                 format_number(2.0 * quad_a) + ")))";
    }

    std::array<double, 4> new_vals = {a0, b0, c0, d0};
    for (std::size_t i = 0; i < 4; ++i) {
        auto& sp = model.species[identifiers[i]];
        set_species_amount(model, sp, sp.has_only_substance_units ? new_vals[i] : (new_vals[i] * volume));
    }
    for (const auto& [pname, pval] : {std::pair{pool_p, p0}, std::pair{pool_q, q0}, std::pair{pool_r, r0}}) {
        SBMLParameter p;
        p.id = pname;
        p.name = pname;
        p.value = pval;
        p.constant = false;
        p.value_set = true;
        model.parameters.insert_or_assign(pname, std::move(p));
    }
    add_rate_rule(model, pool_p, join_plus(rate_p));
    add_rate_rule(model, pool_q, join_plus(rate_q));
    add_rate_rule(model, pool_r, join_plus(rate_r));
    add_assignment_rule(model, identifiers[0], pool_p + " - " + c_expr);
    add_assignment_rule(model, identifiers[1], pool_q + " - " + c_expr);
    add_assignment_rule(model, identifiers[2], c_expr);
    add_assignment_rule(model, identifiers[3], pool_r + " - " + pool_p + " + " + c_expr);

    model.reactions.erase(reaction.id);
    move_fast_species_to_modifiers(model, participants);
    return FastReactionOutcome{
        reaction.id,
        true,
        "the fast bimolecular exchange equilibrium is reconstructed on the conserved pools " +
            pool_p + "=" + identifiers[0] + "+" + identifiers[2] + ", " +
            pool_q + "=" + identifiers[1] + "+" + identifiers[2] + ", " +
            pool_r + "=" + identifiers[0] + "+" + identifiers[3],
        "",
    };
}

// ---------------------------------------------------------------------------
// Direct completion & linear balance reductions (constant rate laws)
// ---------------------------------------------------------------------------

std::optional<std::string> slow_invariant_expression(const SBMLModel& model,
                                                     const SBMLReaction& reaction,
                                                     const std::string& pinned_id,
                                                     const std::string& other_id,
                                                     double pinned_signed,
                                                     double other_signed) {
    std::vector<std::string> pieces;
    for (const auto& [oid, other] : model.reactions) {
        if (oid == reaction.id) {
            continue;
        }
        for (const auto& ref : other.reactants) {
            if ((ref.species == pinned_id || ref.species == other_id) && ref.variable_stoichiometry) {
                return std::nullopt;
            }
        }
        for (const auto& ref : other.products) {
            if ((ref.species == pinned_id || ref.species == other_id) && ref.variable_stoichiometry) {
                return std::nullopt;
            }
        }
        double pinned_coeff = signed_stoichiometry(other, pinned_id);
        double other_coeff = signed_stoichiometry(other, other_id);
        double weight = pinned_signed * other_coeff - other_signed * pinned_coeff;
        if (weight == 0.0) {
            continue;
        }
        auto rate = global_kinetic_law(other);
        if (!rate.has_value() || rate->empty()) {
            return std::nullopt;
        }
        if (weight == 1.0) {
            pieces.push_back("(" + *rate + ")");
        } else if (weight == -1.0) {
            pieces.push_back("-(" + *rate + ")");
        } else {
            pieces.push_back("(" + format_number(weight) + ") * (" + *rate + ")");
        }
    }
    return join_plus(pieces);
}

FastReactionOutcome reduce_to_completion(SBMLModel& model,
                                         const SBMLReaction& reaction,
                                         const SBMLSpeciesReference& reactant,
                                         const SBMLSpeciesReference& product,
                                         double reactant_stoichiometry,
                                         double product_stoichiometry,
                                         const RateTerm& term) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    double coefficient = term.coefficient;
    bool depends_on_reactant = term.species.count(reactant.species) > 0;
    bool depends_on_product = term.species.count(product.species) > 0;
    std::string consumed, produced;
    double consumed_stoichiometry = 0.0, produced_stoichiometry = 0.0;
    if (coefficient > 0.0) {
        if (!depends_on_reactant) {
            return refuse("the fast reaction's rate runs forwards from the species it produces");
        }
        consumed = reactant.species;
        produced = product.species;
        consumed_stoichiometry = reactant_stoichiometry;
        produced_stoichiometry = product_stoichiometry;
    } else {
        if (!depends_on_product) {
            return refuse("the fast reaction's rate runs backwards from the species it consumes");
        }
        consumed = product.species;
        produced = reactant.species;
        consumed_stoichiometry = product_stoichiometry;
        produced_stoichiometry = reactant_stoichiometry;
    }

    auto consumed_it = model.species.find(consumed);
    auto produced_it = model.species.find(produced);
    if (consumed_it == model.species.end() || produced_it == model.species.end()) {
        return refuse("the fast reaction refers to a species the model does not define");
    }
    if (consumed == produced) {
        return refuse("the fast reaction converts a species into itself");
    }
    for (const auto& mod : reaction.modifiers) {
        if (mod == consumed || mod == produced) {
            return refuse("species \"" + mod +
                          "\" is a modifier of the fast reaction, so the reaction does not change it");
        }
    }
    for (const SBMLSpecies* sp : {&consumed_it->second, &produced_it->second}) {
        if (sp->constant) {
            return refuse("species \"" + sp->id + "\" is constant");
        }
        if (sp->boundary_condition) {
            return refuse("species \"" + sp->id + "\" is a bound" "ary species");
        }
        if (!(sp->initial_amount_set.value_or(false) ||
              sp->initial_concentration_set.value_or(false))) {
            return refuse("species \"" + sp->id + "\" has no initial value");
        }
        if (!sp->compartment.empty()) {
            auto cit = model.compartments.find(sp->compartment);
            if (cit != model.compartments.end() && !cit->second.constant) {
                return refuse("compartment \"" + cit->second.id + "\" is not constant");
            }
        }
    }
    auto consumed_factor = conversion_factor(model, consumed);
    auto produced_factor = conversion_factor(model, produced);
    if (!consumed_factor.has_value() || !produced_factor.has_value()) {
        return refuse("the fast reaction's species declare a conversion factor that is not a constant value");
    }

    for (const auto& [oid, other] : model.reactions) {
        if (oid == reaction.id) {
            continue;
        }
        for (const auto& ref : other.reactants) {
            if (ref.species == consumed) {
                return refuse("species \"" + consumed + "\" also takes part in reaction \"" + other.id + "\"");
            }
        }
        for (const auto& ref : other.products) {
            if (ref.species == consumed) {
                return refuse("species \"" + consumed + "\" also takes part in reaction \"" + other.id + "\"");
            }
        }
        for (const auto& mod : other.modifiers) {
            if (mod == consumed) {
                return refuse("species \"" + consumed + "\" is a modifier of reaction \"" + other.id + "\"");
            }
        }
    }

    auto controlled = controlled_symbols(model);
    for (const auto& identifier : {consumed, produced}) {
        if (controlled.count(standardize_name(identifier)) > 0) {
            return refuse("species \"" + identifier +
                          "\" is reassigned by a rule, an initial assignment, or an event");
        }
    }

    auto delayed = delayed_species(model);
    for (const auto& identifier : {consumed, produced}) {
        if (delayed.count(standardize_name(identifier)) > 0 &&
            !delay_is_rewritable(model, identifier)) {
            return refuse("species \"" + identifier +
                          "\" is read by a delay expression, whose value before the delay elapses is the species' declared initial value");
        }
    }

    auto consumed_amount = species_amount(model, consumed_it->second);
    auto produced_amount = species_amount(model, produced_it->second);
    if (!consumed_amount.has_value() || !produced_amount.has_value()) {
        return refuse("the fast reaction's species have no usable initial amount");
    }
    for (const auto& [factor_sid, _] : term.species) {
        if (factor_sid == consumed) {
            continue;
        }
        auto fit = model.species.find(factor_sid);
        std::optional<double> factor_amount =
            (fit != model.species.end()) ? species_amount(model, fit->second) : std::nullopt;
        if (!factor_amount.has_value() || *factor_amount <= 0.0) {
            return refuse("the fast reaction's rate vanishes because species \"" + factor_sid +
                          "\" starts at zero");
        }
    }

    double extent = *consumed_amount / ((*consumed_factor) * consumed_stoichiometry);
    double reduced_produced = *produced_amount + (*produced_factor) * produced_stoichiometry * extent;
    double vol = compartment_volume(model, consumed_it->second);
    set_species_amount(model, model.species[consumed], 0.0);
    set_species_amount(model, model.species[produced], reduced_produced);
    std::unordered_map<std::string, double> orig_amounts{{consumed, *consumed_amount},
                                                         {produced, *produced_amount}};
    std::unordered_map<std::string, std::string> red_exprs{{consumed, "0"},
                                                           {produced, format_number(reduced_produced)}};
    rewrite_fast_reduction_delays(model, orig_amounts, vol, &red_exprs);
    return FastReactionOutcome{
        reaction.id,
        true,
        "species \"" + consumed + "\" is held at zero and its initial amount is transferred to \"" +
            produced + "\"",
        "",
    };
}

FastReactionOutcome reduce_to_balance(SBMLModel& model,
                                      const SBMLReaction& reaction,
                                      const SBMLSpeciesReference& reactant,
                                      const SBMLSpeciesReference& product,
                                      double reactant_stoichiometry,
                                      double product_stoichiometry,
                                      const std::vector<RateTerm>& terms) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    std::vector<RateTerm> positive, negative;
    for (const auto& t : terms) {
        if (t.coefficient > 0.0) {
            positive.push_back(t);
        } else if (t.coefficient < 0.0) {
            negative.push_back(t);
        }
    }
    if (positive.size() != 1 || negative.size() != 1) {
        return refuse("the fast reaction's rate does not separate into one term per species it converts");
    }
    const RateTerm& forward = positive[0];
    const RateTerm& backward = negative[0];
    if (forward.species.size() != 1 || backward.species.size() != 1) {
        return refuse("the fast reaction's rate is not proportional to one species each");
    }
    const std::string& pinned_id = forward.species.begin()->first;
    const std::string& other_id = backward.species.begin()->first;
    if (pinned_id == other_id) {
        return refuse("the fast reaction's rate balances a species against itself");
    }
    int fwd_exp = forward.species.begin()->second;
    int bwd_exp = backward.species.begin()->second;
    if (fwd_exp != 1 || bwd_exp != 1) {
        if (pinned_id == reactant.species && other_id == product.species &&
            reactant_stoichiometry == 2.0 && product_stoichiometry == 1.0 &&
            fwd_exp == 2 && bwd_exp == 1) {
            return reduce_homodimer_equilibrium(
                model, reaction, reactant.species, product.species,
                (-backward.coefficient) / forward.coefficient);
        }
        if (pinned_id == reactant.species && other_id == product.species &&
            reactant_stoichiometry == 1.0 && product_stoichiometry == 2.0 &&
            fwd_exp == 1 && bwd_exp == 2) {
            return reduce_homodimer_equilibrium(
                model, reaction, product.species, reactant.species,
                forward.coefficient / (-backward.coefficient));
        }
        return refuse("the fast reaction's rate is not linear in the species it converts");
    }
    if ((pinned_id != reactant.species && pinned_id != product.species) ||
        (other_id != reactant.species && other_id != product.species)) {
        return refuse("the fast reaction's rate depends on a species it does not convert");
    }

    auto pinned_it = model.species.find(pinned_id);
    auto other_it = model.species.find(other_id);
    if (pinned_it == model.species.end() || other_it == model.species.end()) {
        return refuse("the fast reaction refers to a species the model does not define");
    }
    const SBMLSpecies* pinned_sp = &pinned_it->second;
    const SBMLSpecies* other_sp = &other_it->second;
    if (pinned_sp->has_only_substance_units != other_sp->has_only_substance_units) {
        return refuse("the fast reaction's two species do not carry the same kind of quantity, so their balance is not a single algebraic condition");
    }
    if (pinned_sp->compartment != other_sp->compartment) {
        return refuse("the fast reaction's two species are in different compartments, so their balance is not a single algebraic condition");
    }
    for (const SBMLSpecies* sp : {pinned_sp, other_sp}) {
        if (sp->constant) {
            return refuse("species \"" + sp->id + "\" is constant");
        }
        if ((sp->conversion_factor.has_value() && !sp->conversion_factor->empty()) ||
            (model.conversion_factor.has_value() && !model.conversion_factor->empty())) {
            return refuse("species \"" + sp->id + "\" declares a conversion factor");
        }
        if (!(sp->initial_amount_set.value_or(false) ||
              sp->initial_concentration_set.value_or(false))) {
            return refuse("species \"" + sp->id + "\" has no initial value");
        }
    }
    auto comp_it = model.compartments.find(pinned_sp->compartment);
    if (comp_it == model.compartments.end()) {
        return refuse("the fast reaction's species have no compartment");
    }
    if (!comp_it->second.constant) {
        return refuse("compartment \"" + comp_it->second.id + "\" is not constant");
    }
    auto controlled = controlled_symbols(model);
    if (controlled.count(standardize_name(comp_it->second.id)) > 0) {
        return refuse("compartment \"" + comp_it->second.id +
                      "\" is reassigned by a rule, an initial assignment, or an event");
    }

    auto pinned_val_opt = species_value(model, *pinned_sp);
    auto other_val_opt = species_value(model, *other_sp);
    if (!pinned_val_opt.has_value() || !other_val_opt.has_value()) {
        return refuse("the fast reaction's species have no usable initial value");
    }
    double pinned_value = *pinned_val_opt;
    double other_value = *other_val_opt;
    double pinned_coefficient = forward.coefficient;
    double other_coefficient = -backward.coefficient;

    double pinned_stoichiometry = 0.0, other_stoichiometry = 0.0;
    double pinned_signed = 0.0, other_signed = 0.0;
    if (pinned_id == reactant.species) {
        pinned_stoichiometry = reactant_stoichiometry;
        other_stoichiometry = product_stoichiometry;
        pinned_signed = -reactant_stoichiometry;
        other_signed = product_stoichiometry;
    } else {
        pinned_stoichiometry = product_stoichiometry;
        other_stoichiometry = reactant_stoichiometry;
        pinned_signed = product_stoichiometry;
        other_signed = -reactant_stoichiometry;
    }

    bool pinned_boundary = pinned_sp->boundary_condition;
    bool other_boundary = other_sp->boundary_condition;
    if (pinned_boundary && other_boundary) {
        return refuse("both species the fast reaction converts are bound" "ary species, so the fast subsystem has no algebraic condition to satisfy");
    }
    bool frozen = pinned_boundary || other_boundary;
    if (frozen) {
        const std::string& frozen_id = pinned_boundary ? other_id : pinned_id;
        for (const auto& [oid, other] : model.reactions) {
            if (oid == reaction.id) {
                continue;
            }
            for (const auto& ref : other.reactants) {
                if (ref.species == frozen_id) {
                    return refuse("species \"" + frozen_id + "\" also takes part in reaction \"" +
                                  other.id + "\", so it does not stay on the fast reaction's balance");
                }
            }
            for (const auto& ref : other.products) {
                if (ref.species == frozen_id) {
                    return refuse("species \"" + frozen_id + "\" also takes part in reaction \"" +
                                  other.id + "\", so it does not stay on the fast reaction's balance");
                }
            }
        }
    }
    if (pinned_boundary) {
        other_value = pinned_coefficient * pinned_value / other_coefficient;
    } else if (other_boundary) {
        pinned_value = other_coefficient * other_value / pinned_coefficient;
    } else {
        double invariant = other_stoichiometry * pinned_value + pinned_stoichiometry * other_value;
        double denominator =
            other_coefficient * other_stoichiometry + pinned_coefficient * pinned_stoichiometry;
        pinned_value = invariant * other_coefficient / denominator;
        other_value = invariant * pinned_coefficient / denominator;
    }

    double volume = compartment_volume(model, *pinned_sp);
    if (!std::isfinite(volume) || volume <= 0.0) {
        return refuse("the fast reaction's compartment has no usable volume");
    }
    bool substance_units = pinned_sp->has_only_substance_units;

    double stiffness = pinned_coefficient * pinned_signed - other_coefficient * other_signed;
    if (stiffness == 0.0) {
        return refuse("the fast reaction's balance does not constrain the slow dynamics");
    }
    if (stiffness > 0.0) {
        return refuse("the fast reaction's algebraic balance is unstable (repelling eigenvalue)");
    }
    for (const auto& [oid, other] : model.reactions) {
        if (oid == reaction.id) {
            continue;
        }
        for (const auto& ref : other.reactants) {
            if ((ref.species == pinned_id || ref.species == other_id) && ref.variable_stoichiometry) {
                return refuse("slow reaction \"" + other.id + "\" has variable stoichiometry for \"" +
                              ref.species + "\"");
            }
        }
        for (const auto& ref : other.products) {
            if ((ref.species == pinned_id || ref.species == other_id) && ref.variable_stoichiometry) {
                return refuse("slow reaction \"" + other.id + "\" has variable stoichiometry for \"" +
                              ref.species + "\"");
            }
        }
    }

    auto terms_expression = slow_invariant_expression(
        model, reaction, pinned_id, other_id, pinned_signed, other_signed);
    if (!terms_expression.has_value()) {
        return refuse("the fast reaction's slow reactions do not have a kinetic law the balance can use");
    }
    std::string rhs_expr = *terms_expression;
    if (!substance_units) {
        rhs_expr = "(" + rhs_expr + ") / " + format_number(volume);
    }

    std::string pinned_rule = "(" + format_number(other_coefficient) + " / " +
                              format_number(stiffness) + ") * (" + rhs_expr + ")";
    std::string other_rule = "(" + format_number(pinned_coefficient) + " / " +
                             format_number(stiffness) + ") * (" + rhs_expr + ")";

    auto delayed = delayed_species(model);
    for (const auto& identifier : {pinned_id, other_id}) {
        if (controlled.count(standardize_name(identifier)) > 0) {
            return refuse("species \"" + identifier +
                          "\" is reassigned by a rule, an initial assignment, or an event");
        }
        if (delayed.count(standardize_name(identifier)) > 0) {
            return refuse("species \"" + identifier +
                          "\" is read by a delay expression, whose value before the delay elapses is the species' declared initial value");
        }
    }

    for (const auto& [oid, other] : model.reactions) {
        if (oid == reaction.id) {
            continue;
        }
        std::vector<std::string> participants;
        for (const auto& ref : other.reactants) {
            if (!is_ghost_empty_set(ref.species, &model)) {
                participants.push_back(ref.species);
            }
        }
        for (const auto& ref : other.products) {
            if (!is_ghost_empty_set(ref.species, &model)) {
                participants.push_back(ref.species);
            }
        }
        if (participants.empty()) {
            continue;
        }
        bool subset = std::all_of(participants.begin(), participants.end(), [&](const std::string& s) {
            return s == pinned_id || s == other_id;
        });
        if (!subset) {
            continue;
        }
        return refuse("reaction \"" + other.id +
                      "\" only converts the species the fast reaction converts, so the balance leaves it without a participant");
    }

    set_species_value(model, model.species[pinned_id], pinned_value);
    set_species_value(model, model.species[other_id], other_value);
    if (!frozen) {
        add_rate_rule(model, pinned_id, pinned_rule);
        add_rate_rule(model, other_id, other_rule);
    }
    return FastReactionOutcome{
        reaction.id,
        true,
        "the fast subsystem is held on the balance " + format_number(pinned_coefficient) + "*" +
            pinned_id + " = " + format_number(other_coefficient) + "*" + other_id +
            ", and the slow reactions move along it",
        "",
    };
}

// ---------------------------------------------------------------------------
// Pool-based time-varying / event-varying reductions
// ---------------------------------------------------------------------------

struct SymbolicTerm {
    std::map<std::string, int> species;
    double coefficient = 0.0;
    std::vector<MathExprPtr> factors;

    std::vector<std::string> species_ids() const {
        std::vector<std::string> ids;
        ids.reserve(species.size());
        for (const auto& [sid, _] : species) {
            ids.push_back(sid);
        }
        return ids;
    }
};

std::string flip_sign(std::string_view sign) {
    if (sign == "+") return "-";
    if (sign == "-") return "+";
    if (sign == "0+") return "0-";
    return "0+";
}

std::string combine_signs(std::string_view left, std::string_view right) {
    bool zero = (!left.empty() && left.front() == '0') || (!right.empty() && right.front() == '0');
    bool negative = (!left.empty() && left.back() == '-') != (!right.empty() && right.back() == '-');
    return std::string(zero ? "0" : "") + (negative ? "-" : "+");
}

class SymbolAnalysis {
public:
    SymbolAnalysis(const SBMLModel& model,
                   const SBMLReaction& reaction,
                   const ConstantResolver& resolver,
                   const std::vector<std::string>& fast_species)
        : model_(model), resolver_(resolver) {
        for (const auto& [sid, _] : model.species) {
            species_.insert(standardize_name(sid));
        }
        for (const auto& fs : fast_species) {
            fast_.insert(standardize_name(fs));
        }
        for (const auto& [rid, _] : model.reactions) {
            reactions_.insert(standardize_name(rid));
        }
        for (const auto& rule : model.rules) {
            if (!rule.variable || rule.variable->empty()) {
                continue;
            }
            std::string key = standardize_name(*rule.variable);
            if (rule.type == "assignment") {
                assignment_rules_[key] = rule.math;
            } else if (rule.type == "rate") {
                rate_rules_.insert(key);
            }
        }
        for (const auto& ev : model.events) {
            for (const auto& ea : ev.assignments) {
                if (!ea.variable.empty()) {
                    event_values_[standardize_name(ea.variable)].push_back(ea.math);
                }
            }
        }
        if (reaction.kinetic_law) {
            for (const auto& lp : reaction.kinetic_law->local_parameters) {
                local_.insert(standardize_name(lp.id));
            }
        }
    }

    const ConstantResolver& resolver() const noexcept { return resolver_; }
    const std::unordered_map<std::string, std::string>& assignment_rules() const noexcept {
        return assignment_rules_;
    }
    const std::unordered_set<std::string>& rate_rules() const noexcept { return rate_rules_; }
    const std::unordered_map<std::string, std::vector<std::string>>& event_values() const noexcept {
        return event_values_;
    }

    bool is_fast_species(std::string_view name) const {
        return fast_.count(standardize_name(trim_copy(name))) > 0;
    }

    bool is_species_free(std::string_view name,
                         const std::vector<std::string>& stack = {}) const {
        std::string text = trim_copy(name);
        if (ascii_lower(text) == "time") {
            return true;
        }
        std::string key = standardize_name(text);
        if (fast_.count(key) > 0 || reactions_.count(key) > 0) {
            return false;
        }
        if (resolver_.value(text).has_value() || local_.count(key) > 0) {
            return true;
        }
        if (std::find(stack.begin(), stack.end(), key) != stack.end()) {
            return false;
        }
        auto ar_it = assignment_rules_.find(key);
        if (ar_it != assignment_rules_.end()) {
            MathExprPtr expr = parse_expression(ar_it->second);
            if (!expr) {
                return false;
            }
            std::vector<std::string> next_stack = stack;
            next_stack.push_back(key);
            for (const auto& inner : collect_symbols(expr)) {
                if (!is_species_free(inner, next_stack)) {
                    return false;
                }
            }
            return true;
        }
        if (species_.count(key) > 0) {
            return true;
        }
        for (const auto& [pid, _] : model_.parameters) {
            if (standardize_name(pid) == key) {
                return true;
            }
        }
        for (const auto& [cid, _] : model_.compartments) {
            if (standardize_name(cid) == key) {
                return true;
            }
        }
        return false;
    }

    std::optional<double> initial_value(const MathExprPtr& node) const {
        if (!node) {
            return std::nullopt;
        }
        if (const auto* num = std::get_if<NumberExpr>(&node->node)) {
            return num->value;
        }
        if (const auto* un = std::get_if<UnaryOpExpr>(&node->node)) {
            if (un->op == UnaryOpKind::Minus) {
                auto inner = initial_value(un->operand);
                return inner.has_value() ? std::optional<double>(-(*inner)) : std::nullopt;
            }
            if (un->op == UnaryOpKind::Plus) {
                return initial_value(un->operand);
            }
            return std::nullopt;
        }
        if (const auto* bin = std::get_if<BinOpExpr>(&node->node)) {
            if (bin->op == BinOpKind::Mul || bin->op == BinOpKind::Div) {
                auto left = initial_value(bin->left);
                auto right = initial_value(bin->right);
                if (!left.has_value() || !right.has_value()) {
                    return std::nullopt;
                }
                if (bin->op == BinOpKind::Mul) {
                    return (*left) * (*right);
                }
                return (*right == 0.0) ? std::nullopt : std::optional<double>((*left) / (*right));
            }
            return std::nullopt;
        }
        if (const auto* sym = std::get_if<SymbolExpr>(&node->node)) {
            if (auto v = resolver_.value(sym->name); v.has_value()) {
                return v;
            }
            std::string key = standardize_name(sym->name);
            auto pit = model_.parameters.find(sym->name);
            if (pit == model_.parameters.end() || assignment_rules_.count(key) > 0 ||
                !pit->second.value_set) {
                return std::nullopt;
            }
            for (const auto& ia : model_.initial_assignments) {
                if (standardize_name(ia.symbol) == key) {
                    return std::nullopt;
                }
            }
            return pit->second.value;
        }
        return std::nullopt;
    }

    std::optional<std::string> sign(const MathExprPtr& node) const {
        if (!node) {
            return std::nullopt;
        }
        if (const auto* num = std::get_if<NumberExpr>(&node->node)) {
            if (num->value > 0.0) return std::string("+");
            if (num->value < 0.0) return std::string("-");
            return std::nullopt;
        }
        if (const auto* un = std::get_if<UnaryOpExpr>(&node->node)) {
            if (un->op == UnaryOpKind::Minus) {
                auto inner = sign(un->operand);
                return inner.has_value() ? std::optional<std::string>(flip_sign(*inner))
                                         : std::nullopt;
            }
            return std::nullopt;
        }
        if (const auto* bin = std::get_if<BinOpExpr>(&node->node)) {
            if (bin->op == BinOpKind::Mul || bin->op == BinOpKind::Div) {
                auto left = sign(bin->left);
                auto right = sign(bin->right);
                if (!left.has_value() || !right.has_value()) {
                    return std::nullopt;
                }
                if (bin->op == BinOpKind::Div && !right->empty() && right->front() == '0') {
                    return std::nullopt;
                }
                return combine_signs(*left, *right);
            }
            if (bin->op == BinOpKind::Pow) {
                auto base = sign(bin->left);
                const auto* exp_num = std::get_if<NumberExpr>(&bin->right->node);
                if (base.has_value() && exp_num != nullptr &&
                    std::isfinite(exp_num->value) &&
                    std::floor(exp_num->value) == exp_num->value &&
                    exp_num->value >= 1.0 && exp_num->value <= 1e9) {
                    int count = static_cast<int>(exp_num->value);
                    if (count % 2 == 0) {
                        return (!base->empty() && base->front() == '0') ? std::string("0+")
                                                                         : std::string("+");
                    }
                    return base;
                }
                return std::nullopt;
            }
            return std::nullopt;
        }
        if (const auto* sym = std::get_if<SymbolExpr>(&node->node)) {
            return name_sign(sym->name);
        }
        return std::nullopt;
    }

    bool can_vanish_on_an_interval(const std::vector<MathExprPtr>& factors) const {
        for (const auto& factor : factors) {
            for (const auto& name : collect_symbols(factor)) {
                std::string key = standardize_name(name);
                if (assignment_rules_.count(key) > 0 || rate_rules_.count(key) > 0) {
                    continue;
                }
                auto pit = model_.parameters.find(name);
                if (pit != model_.parameters.end() && event_values_.count(key) > 0) {
                    if (pit->second.value == 0.0) {
                        return true;
                    }
                    for (const auto& text : event_values_.at(key)) {
                        auto c = constant_value(text, resolver_);
                        if (c.has_value() && *c == 0.0) {
                            return true;
                        }
                    }
                }
            }
        }
        return false;
    }

private:
    const SBMLModel& model_;
    const ConstantResolver& resolver_;
    std::unordered_set<std::string> species_;
    std::unordered_set<std::string> fast_;
    std::unordered_set<std::string> reactions_;
    std::unordered_map<std::string, std::string> assignment_rules_;
    std::unordered_set<std::string> rate_rules_;
    std::unordered_map<std::string, std::vector<std::string>> event_values_;
    std::unordered_set<std::string> local_;

    std::optional<std::string> name_sign(std::string_view name) const {
        auto val = resolver_.value(name);
        std::string key = standardize_name(name);
        if (val.has_value()) {
            if (*val > 0.0) return std::string("+");
            if (*val < 0.0) return std::string("-");
            return std::nullopt;
        }
        if (assignment_rules_.count(key) > 0 || rate_rules_.count(key) > 0) {
            return std::nullopt;
        }
        auto pit = model_.parameters.find(std::string(name));
        auto evit = event_values_.find(key);
        if (pit == model_.parameters.end() || evit == event_values_.end()) {
            return std::nullopt;
        }
        std::vector<double> values;
        values.push_back(pit->second.value);
        for (const auto& text : evit->second) {
            auto assigned = constant_value(text, resolver_);
            if (!assigned.has_value()) {
                return std::nullopt;
            }
            values.push_back(*assigned);
        }
        if (std::all_of(values.begin(), values.end(), [](double v) { return v > 0.0; })) {
            return std::string("+");
        }
        if (std::all_of(values.begin(), values.end(), [](double v) { return v < 0.0; })) {
            return std::string("-");
        }
        if (std::all_of(values.begin(), values.end(), [](double v) { return v >= 0.0; })) {
            return std::string("0+");
        }
        if (std::all_of(values.begin(), values.end(), [](double v) { return v <= 0.0; })) {
            return std::string("0-");
        }
        return std::nullopt;
    }
};

std::optional<std::vector<SymbolicTerm>> extract_symbolic_terms(const MathExprPtr& node,
                                                                const ConstantResolver& resolver,
                                                                const SymbolAnalysis& analysis) {
    if (!node) {
        return std::nullopt;
    }
    auto species_free = [&](const MathExprPtr& inner) -> bool {
        for (const auto& name : collect_symbols(inner)) {
            if (analysis.is_fast_species(name)) {
                return false;
            }
            if (!analysis.is_species_free(name)) {
                return false;
            }
        }
        return true;
    };
    auto make_factor = [&](const MathExprPtr& inner) -> std::vector<SymbolicTerm> {
        auto constant = extract_rate_terms(inner, resolver.model(), resolver);
        if (constant.has_value() && constant->size() == 1 && (*constant)[0].species.empty()) {
            return {SymbolicTerm{{}, (*constant)[0].coefficient, {}}};
        }
        return {SymbolicTerm{{}, 1.0, {inner}}};
    };
    auto scale = [](std::vector<SymbolicTerm> terms, double value) -> std::vector<SymbolicTerm> {
        for (auto& t : terms) {
            t.coefficient *= value;
        }
        return terms;
    };
    auto multiply = [](const SymbolicTerm& left, const SymbolicTerm& right) -> SymbolicTerm {
        SymbolicTerm out;
        out.species = merge_species_maps(left.species, right.species);
        out.coefficient = left.coefficient * right.coefficient;
        out.factors = left.factors;
        out.factors.insert(out.factors.end(), right.factors.begin(), right.factors.end());
        return out;
    };

    std::function<std::optional<std::vector<SymbolicTerm>>(const MathExprPtr&)> visit;
    visit = [&](const MathExprPtr& inner) -> std::optional<std::vector<SymbolicTerm>> {
        if (!inner) {
            return std::nullopt;
        }
        if (const auto* sym = std::get_if<SymbolExpr>(&inner->node)) {
            if (analysis.is_fast_species(sym->name)) {
                if (auto sid = resolver.species_id(sym->name); sid.has_value()) {
                    return std::vector<SymbolicTerm>{SymbolicTerm{{{*sid, 1}}, 1.0, {}}};
                }
            }
        }
        if (species_free(inner)) {
            return make_factor(inner);
        }
        if (const auto* un = std::get_if<UnaryOpExpr>(&inner->node)) {
            if (un->op == UnaryOpKind::Plus) {
                return visit(un->operand);
            }
            if (un->op == UnaryOpKind::Minus) {
                auto res = visit(un->operand);
                if (!res.has_value()) {
                    return std::nullopt;
                }
                return scale(std::move(*res), -1.0);
            }
            return std::nullopt;
        }
        const auto* bin = std::get_if<BinOpExpr>(&inner->node);
        if (bin == nullptr) {
            return std::nullopt;
        }
        if (bin->op == BinOpKind::Add || bin->op == BinOpKind::Sub) {
            auto left = visit(bin->left);
            auto right = visit(bin->right);
            if (!left.has_value() || !right.has_value()) {
                return std::nullopt;
            }
            if (bin->op == BinOpKind::Sub) {
                auto sright = scale(std::move(*right), -1.0);
                left->insert(left->end(), sright.begin(), sright.end());
            } else {
                left->insert(left->end(), right->begin(), right->end());
            }
            return left;
        }
        if (bin->op == BinOpKind::Mul) {
            auto left = visit(bin->left);
            auto right = visit(bin->right);
            if (!left.has_value() || !right.has_value()) {
                return std::nullopt;
            }
            if (left->size() == 1) {
                std::vector<SymbolicTerm> out;
                out.reserve(right->size());
                for (const auto& t : *right) {
                    out.push_back(multiply((*left)[0], t));
                }
                return out;
            }
            if (right->size() == 1) {
                std::vector<SymbolicTerm> out;
                out.reserve(left->size());
                for (const auto& t : *left) {
                    out.push_back(multiply(t, (*right)[0]));
                }
                return out;
            }
            return std::nullopt;
        }
        if (bin->op == BinOpKind::Div) {
            if (!species_free(bin->right)) {
                return std::nullopt;
            }
            auto left = visit(bin->left);
            if (!left.has_value()) {
                return std::nullopt;
            }
            auto denom = make_factor(bin->right)[0];
            if (denom.factors.empty()) {
                if (denom.coefficient == 0.0) {
                    return std::nullopt;
                }
                return scale(std::move(*left), 1.0 / denom.coefficient);
            }
            MathExprPtr reciprocal = make_binop(BinOpKind::Div, make_number(1.0, "1.0", false), bin->right);
            for (auto& t : *left) {
                t.factors.push_back(reciprocal);
            }
            return left;
        }
        if (bin->op == BinOpKind::Pow) {
            const auto* exp_num = std::get_if<NumberExpr>(&bin->right->node);
            if (exp_num == nullptr || !std::isfinite(exp_num->value) ||
                std::floor(exp_num->value) != exp_num->value ||
                exp_num->value < 1.0 || exp_num->value > 1e9) {
                return std::nullopt;
            }
            auto base = visit(bin->left);
            if (!base.has_value() || base->size() != 1) {
                return std::nullopt;
            }
            const SymbolicTerm& term = (*base)[0];
            int count = static_cast<int>(exp_num->value);
            if (!term.factors.empty() || term.coefficient != 1.0) {
                return std::nullopt;
            }
            SymbolicTerm out;
            for (const auto& [name, p] : term.species) {
                out.species[name] = p * count;
            }
            out.coefficient = 1.0;
            return std::vector<SymbolicTerm>{std::move(out)};
        }
        return std::nullopt;
    };

    return visit(node);
}

std::string coefficient_text(const SymbolicTerm& term) {
    std::string out = format_number(term.coefficient);
    for (const auto& factor : term.factors) {
        out += " * (" + infix(factor) + ")";
    }
    return out;
}

std::optional<std::string> term_sign(const SymbolicTerm& term, const SymbolAnalysis& analysis) {
    std::string sign = term.coefficient > 0.0 ? "+" : "-";
    for (const auto& factor : term.factors) {
        auto fsign = analysis.sign(factor);
        if (!fsign.has_value()) {
            return std::nullopt;
        }
        sign = combine_signs(sign, *fsign);
    }
    return sign;
}

std::optional<double> initial_coefficient(const SymbolicTerm& term, const SymbolAnalysis& analysis) {
    double value = term.coefficient;
    for (const auto& factor : term.factors) {
        auto fv = analysis.initial_value(factor);
        if (!fv.has_value()) {
            return std::nullopt;
        }
        value *= *fv;
    }
    return value;
}

struct SteadyStatePlan {
    std::string kind; // "forward", "backward", "switch", "balance"
    std::string description;
    std::string coefficient;
    std::string forward;
    std::string backward;
    double forward_value = 0.0;
    double backward_value = 0.0;

    std::pair<std::string, std::string> amounts(const std::string& pool,
                                                const std::string& nu_r,
                                                const std::string& nu_p) const {
        if (kind == "forward") {
            return {"0", pool + " / (" + nu_r + ")"};
        }
        if (kind == "backward") {
            return {pool + " / (" + nu_p + ")", "0"};
        }
        if (kind == "switch") {
            return {
                "if(gt(" + coefficient + ", 0), 0, " + pool + " / (" + nu_p + "))",
                "if(gt(" + coefficient + ", 0), " + pool + " / (" + nu_r + "), 0)",
            };
        }
        std::string denominator = "(" + nu_p + ") * (" + backward + ") + (" + nu_r + ") * (" + forward + ")";
        return {
            "(" + backward + ") * " + pool + " / (" + denominator + ")",
            "(" + forward + ") * " + pool + " / (" + denominator + ")",
        };
    }
};

std::optional<SteadyStatePlan> piecewise_switch_plan(const MathExprPtr& node,
                                                     const std::string& reactant_id,
                                                     const std::string& product_id,
                                                     const ConstantResolver& resolver,
                                                     const SymbolAnalysis& analysis) {
    if (!node) {
        return std::nullopt;
    }
    const auto* call = std::get_if<CallExpr>(&node->node);
    if (call == nullptr || call->args.size() != 3) {
        return std::nullopt;
    }
    std::string fn_low = ascii_lower(call->func);
    MathExprPtr cond_node, true_branch, false_branch;
    if (fn_low == "if" || fn_low == "bng_if") {
        cond_node = call->args[0];
        true_branch = call->args[1];
        false_branch = call->args[2];
    } else if (fn_low == "piecewise") {
        true_branch = call->args[0];
        cond_node = call->args[1];
        false_branch = call->args[2];
    } else {
        return std::nullopt;
    }

    auto is_zero = [&](const MathExprPtr& expr) -> bool {
        auto v = constant_value(infix(expr), resolver);
        return v.has_value() && *v == 0.0;
    };
    auto is_species_free_expr = [&](const MathExprPtr& expr) -> bool {
        for (const auto& name : collect_symbols(expr)) {
            if (analysis.is_fast_species(name) || !analysis.is_species_free(name)) {
                return false;
            }
        }
        return true;
    };

    MathExprPtr coeff_node;
    bool true_is_positive = true;
    if (const auto* ccall = std::get_if<CallExpr>(&cond_node->node);
        ccall != nullptr && ccall->args.size() == 2) {
        std::string op = ascii_lower(ccall->func);
        const auto& left = ccall->args[0];
        const auto& right = ccall->args[1];
        if (op == "gt" || op == "geq") {
            if (is_zero(right)) {
                coeff_node = left;
                true_is_positive = true;
            } else if (is_zero(left)) {
                coeff_node = right;
                true_is_positive = false;
            }
        } else if (op == "lt" || op == "leq") {
            if (is_zero(right)) {
                coeff_node = left;
                true_is_positive = false;
            } else if (is_zero(left)) {
                coeff_node = right;
                true_is_positive = true;
            }
        }
    } else if (const auto* cmp = std::get_if<CompareExpr>(&cond_node->node);
               cmp != nullptr && cmp->ops.size() == 1 && cmp->operands.size() == 2) {
        CmpOpKind op = cmp->ops[0];
        const auto& left = cmp->operands[0];
        const auto& right = cmp->operands[1];
        if (op == CmpOpKind::Gt || op == CmpOpKind::Ge) {
            if (is_zero(right)) {
                coeff_node = left;
                true_is_positive = true;
            } else if (is_zero(left)) {
                coeff_node = right;
                true_is_positive = false;
            }
        } else if (op == CmpOpKind::Lt || op == CmpOpKind::Le) {
            if (is_zero(right)) {
                coeff_node = left;
                true_is_positive = false;
            } else if (is_zero(left)) {
                coeff_node = right;
                true_is_positive = true;
            }
        }
    }

    if (!coeff_node || !is_species_free_expr(coeff_node)) {
        return std::nullopt;
    }
    if (analysis.can_vanish_on_an_interval({coeff_node})) {
        return std::nullopt;
    }

    MathExprPtr pos_branch = true_is_positive ? true_branch : false_branch;
    MathExprPtr neg_branch = true_is_positive ? false_branch : true_branch;
    auto pos_terms = extract_symbolic_terms(pos_branch, resolver, analysis);
    auto neg_terms = extract_symbolic_terms(neg_branch, resolver, analysis);
    if (!pos_terms.has_value() || !neg_terms.has_value()) {
        return std::nullopt;
    }
    std::vector<SymbolicTerm> pos_active, neg_active;
    for (const auto& t : *pos_terms) {
        if (t.coefficient != 0.0) pos_active.push_back(t);
    }
    for (const auto& t : *neg_terms) {
        if (t.coefficient != 0.0) neg_active.push_back(t);
    }
    if (pos_active.size() != 1 || neg_active.size() != 1) {
        return std::nullopt;
    }
    const SymbolicTerm& pos_term = pos_active[0];
    const SymbolicTerm& neg_term = neg_active[0];
    for (const auto& sid : pos_term.species_ids()) {
        if (sid != reactant_id && sid != product_id) return std::nullopt;
    }
    for (const auto& sid : neg_term.species_ids()) {
        if (sid != reactant_id && sid != product_id) return std::nullopt;
    }
    auto pos_r_it = pos_term.species.find(reactant_id);
    auto neg_p_it = neg_term.species.find(product_id);
    if (pos_r_it == pos_term.species.end() || pos_r_it->second < 1 ||
        neg_p_it == neg_term.species.end() || neg_p_it->second < 1) {
        return std::nullopt;
    }

    auto branch_sign = [&](const SymbolicTerm& term, const std::string& coeff_sign)
        -> std::optional<std::string> {
        std::string s = term.coefficient > 0.0 ? "+" : "-";
        for (const auto& factor : term.factors) {
            std::string fsign;
            if (expr_equal(factor, coeff_node)) {
                fsign = coeff_sign;
            } else {
                auto maybe = analysis.sign(factor);
                if (!maybe.has_value() || (*maybe != "+" && *maybe != "-")) {
                    return std::nullopt;
                }
                fsign = *maybe;
            }
            s = combine_signs(s, fsign);
        }
        return s;
    };

    auto pos_bs = branch_sign(pos_term, "+");
    auto neg_bs = branch_sign(neg_term, "-");
    if (!pos_bs.has_value() || *pos_bs != "+" || !neg_bs.has_value() || *neg_bs != "-") {
        return std::nullopt;
    }
    std::string coeff_str = infix(coeff_node);
    SteadyStatePlan plan;
    plan.kind = "switch";
    plan.description = "the species the fast reaction holds at zero follows the sign of \"" +
                       coeff_str + "\": \"" + reactant_id + "\" while it is positive and \"" +
                       product_id + "\" while it is negative";
    plan.coefficient = std::move(coeff_str);
    return plan;
}

std::optional<std::string> zero_switch_coefficient(const SBMLModel& model,
                                                   const SymbolicTerm& term,
                                                   const SymbolAnalysis& analysis,
                                                   const std::string& reactant_id,
                                                   const SBMLSpecies& reactant_species) {
    if (term.species.size() != 1 || term.species.begin()->first != reactant_id ||
        term.species.begin()->second != 1) {
        return std::nullopt;
    }
    auto tsign = term_sign(term, analysis);
    if (!tsign.has_value() || *tsign != "0+") {
        return std::nullopt;
    }
    auto amt = species_amount(model, reactant_species);
    if (!amt.has_value() || *amt != 0.0) {
        return std::nullopt;
    }
    std::set<std::string> names;
    for (const auto& factor : term.factors) {
        collect_symbols(factor, names);
    }
    std::vector<std::string> candidates;
    for (const auto& name : names) {
        std::string key = standardize_name(name);
        if (analysis.rate_rules().count(key) > 0 || analysis.assignment_rules().count(key) > 0) {
            return std::nullopt;
        }
        auto evit = analysis.event_values().find(key);
        if (evit == analysis.event_values().end() || evit->second.empty()) {
            return std::nullopt;
        }
        std::vector<double> numbers;
        bool has_pos = false, has_zero = false;
        for (const auto& val_str : evit->second) {
            auto v = fast_number(val_str);
            if (!v.has_value() || *v < 0.0) {
                return std::nullopt;
            }
            if (*v > 0.0) has_pos = true;
            if (*v == 0.0) has_zero = true;
            numbers.push_back(*v);
        }
        if (!has_pos || !has_zero) {
            return std::nullopt;
        }
        candidates.push_back(name);
    }
    if (candidates.size() == 1) {
        return candidates[0];
    }
    return std::nullopt;
}

std::string weight_text(const std::string& nu_p, double sigma_r,
                        const std::string& nu_r, double sigma_p) {
    auto fp = fast_number(nu_p);
    auto fr = fast_number(nu_r);
    if (fp.has_value() && fr.has_value()) {
        return format_number((*fp) * sigma_r + (*fr) * sigma_p);
    }
    std::vector<std::string> parts;
    if (sigma_r != 0.0) {
        parts.push_back(nu_p + " * " + format_number(sigma_r));
    }
    if (sigma_p != 0.0) {
        parts.push_back(nu_r + " * " + format_number(sigma_p));
    }
    return join_plus(parts);
}

FastReactionOutcome reduce_zero_switch(
    SBMLModel& model,
    const SBMLReaction& reaction,
    const SBMLSpeciesReference& reactant,
    const SBMLSpeciesReference& product,
    const std::string& coefficient,
    OrderedMap<std::string, std::pair<double, double>>* event_affine_source_trajectory) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    const std::string& reactant_id = reactant.species;
    const std::string& product_id = product.species;
    auto r_it = model.species.find(reactant_id);
    auto p_it = model.species.find(product_id);
    if (r_it == model.species.end() || p_it == model.species.end()) {
        return refuse("undefined fast species");
    }
    if (reactant_id == product_id) {
        return refuse("the fast reaction converts a species into itself");
    }
    for (const auto& mod : reaction.modifiers) {
        if (mod == reactant_id || mod == product_id) {
            return refuse("species \"" + mod +
                          "\" is a modifier of the fast reaction, so the reaction does not change it");
        }
    }
    const SBMLSpecies* reactant_sp = &r_it->second;
    const SBMLSpecies* product_sp = &p_it->second;
    if (reactant_sp->compartment != product_sp->compartment) {
        return refuse("the fast species are in different compartments");
    }
    if (reactant_sp->has_only_substance_units != product_sp->has_only_substance_units) {
        return refuse("the fast reaction's two species do not carry the same kind of quantity, so their steady state is not a single algebraic condition");
    }
    auto controlled = controlled_symbols(model);
    auto delayed = delayed_species(model);
    for (const SBMLSpecies* sp : {reactant_sp, product_sp}) {
        if (sp->constant) {
            return refuse("species \"" + sp->id + "\" is constant");
        }
        if (sp->boundary_condition) {
            return refuse("species \"" + sp->id + "\" has boundaryCondition=true");
        }
        if ((sp->conversion_factor.has_value() && !sp->conversion_factor->empty()) ||
            (model.conversion_factor.has_value() && !model.conversion_factor->empty())) {
            return refuse("species \"" + sp->id + "\" declares a conversion factor");
        }
        if (!(sp->initial_amount_set.value_or(false) ||
              sp->initial_concentration_set.value_or(false))) {
            return refuse("species \"" + sp->id + "\" has no initial value");
        }
        std::string norm = standardize_name(sp->id);
        if (controlled.count(norm) > 0) {
            return refuse("species \"" + sp->id +
                          "\" is reassigned by a rule, an initial assignment, or an event");
        }
        if (delayed.count(norm) > 0) {
            return refuse("species \"" + sp->id +
                          "\" is read by a delay expression, whose value before the delay elapses is the species' declared initial value");
        }
    }
    if (!reactant_sp->compartment.empty()) {
        auto comp_it = model.compartments.find(reactant_sp->compartment);
        if (comp_it != model.compartments.end()) {
            if (!comp_it->second.constant) {
                return refuse("compartment \"" + comp_it->second.id + "\" is not constant");
            }
            if (controlled.count(standardize_name(comp_it->second.id)) > 0) {
                return refuse("compartment \"" + comp_it->second.id +
                              "\" is reassigned by a rule, an initial assignment, or an event");
            }
        }
    }
    double volume = compartment_volume(model, *reactant_sp);
    if (!std::isfinite(volume) || volume <= 0.0) {
        return refuse("the fast reaction's compartment has no usable volume");
    }
    if (reactant.variable_stoichiometry || product.variable_stoichiometry) {
        return refuse("the fast reaction's stoichiometry is not a constant");
    }
    double nu_r_value = reactant.stoichiometry;
    double nu_p_value = product.stoichiometry;
    if (!std::isfinite(nu_r_value) || !std::isfinite(nu_p_value) ||
        nu_r_value <= 0.0 || nu_p_value <= 0.0) {
        return refuse("invalid stoichiometry");
    }
    std::string nu_r_text = format_number(nu_r_value);
    std::string nu_p_text = format_number(nu_p_value);

    for (const auto& expr : model_expressions(model)) {
        auto names = extract_ident_tokens(expr);
        if (names.count(reaction.id) > 0) {
            return refuse("an expression reads the fast reaction \"" + reaction.id +
                          "\"'s rate, which its steady state does not define");
        }
        if (names.count("rateOf") > 0 &&
            (names.count(reactant_id) > 0 || names.count(product_id) > 0)) {
            return refuse("an expression reads the rate of change of a species the fast reaction converts");
        }
    }

    auto amount_r = species_amount(model, *reactant_sp);
    auto amount_p = species_amount(model, *product_sp);
    if (!amount_r.has_value() || !amount_p.has_value()) {
        return refuse("no usable initial amount");
    }

    struct SlowEntry {
        double sigma_r;
        double sigma_p;
        std::string law;
    };
    std::vector<SlowEntry> slow_entries;
    std::optional<double> constant_slow_r = 0.0;
    for (const auto& [oid, other] : model.reactions) {
        if (oid == reaction.id || other.fast) {
            continue;
        }
        for (const auto& ref : other.reactants) {
            if ((ref.species == reactant_id || ref.species == product_id) &&
                ref.variable_stoichiometry) {
                return refuse("reaction \"" + other.id + "\" changes species \"" + ref.species +
                              "\" with a stoichiometry that is not a constant");
            }
        }
        for (const auto& ref : other.products) {
            if ((ref.species == reactant_id || ref.species == product_id) &&
                ref.variable_stoichiometry) {
                return refuse("reaction \"" + other.id + "\" changes species \"" + ref.species +
                              "\" with a stoichiometry that is not a constant");
            }
        }
        double sigma_r = signed_stoichiometry(other, reactant_id);
        double sigma_p = signed_stoichiometry(other, product_id);
        if (sigma_r == 0.0 && sigma_p == 0.0) {
            continue;
        }
        auto law = global_kinetic_law(other);
        if (!law.has_value()) {
            return refuse("a slow reaction has no reducible rate");
        }
        slow_entries.push_back(SlowEntry{sigma_r, sigma_p, *law});
        if (sigma_r != 0.0 && constant_slow_r.has_value()) {
            ConstantResolver other_resolver(model, other);
            auto cval = constant_value(*law, other_resolver);
            if (!cval.has_value()) {
                constant_slow_r = std::nullopt;
            } else {
                *constant_slow_r += sigma_r * (*cval);
            }
        }
    }

    std::string target_coeff_norm = standardize_name(coefficient);
    std::vector<std::size_t> positive_event_indices;
    for (std::size_t idx = 0; idx < model.events.size(); ++idx) {
        const auto& ev = model.events[idx];
        for (const auto& ea : ev.assignments) {
            if (ea.variable.empty() || standardize_name(ea.variable) != target_coeff_norm) {
                continue;
            }
            auto val = fast_number(ea.math);
            if (!val.has_value()) {
                return refuse("an event assigns a non-constant fast coefficient");
            }
            if (*val > 0.0) {
                positive_event_indices.push_back(idx);
            }
        }
    }
    if (positive_event_indices.empty()) {
        return refuse("no event turns the fast coefficient on");
    }

    double initial_pool = nu_p_value * (*amount_r) + nu_r_value * (*amount_p);
    std::string pool = unique_identifier(model, "__fast_pool_" + standardize_name(reaction.id));

    auto weighted = [&](const std::string& wr, const std::string& wp) {
        std::vector<std::string> pieces;
        for (const auto& e : slow_entries) {
            std::string w = weight_text(wr, e.sigma_r, wp, e.sigma_p);
            if (w != "0") {
                pieces.push_back("(" + w + ") * (" + e.law + ")");
            }
        }
        return join_plus(pieces);
    };

    std::vector<std::string> slow_r_pieces;
    for (const auto& e : slow_entries) {
        if (e.sigma_r == 0.0) {
            continue;
        }
        if (e.sigma_r == 1.0) {
            slow_r_pieces.push_back("(" + e.law + ")");
        } else if (e.sigma_r == -1.0) {
            slow_r_pieces.push_back("-(" + e.law + ")");
        } else {
            slow_r_pieces.push_back("(" + format_number(e.sigma_r) + ") * (" + e.law + ")");
        }
    }
    std::string slow_r_expr = join_plus(slow_r_pieces);

    bool substance_units = reactant_sp->has_only_substance_units;
    std::string slow_r_rule_expr =
        substance_units ? slow_r_expr : ("(" + slow_r_expr + ") / " + format_number(volume));
    std::string product_expr;
    if (!substance_units) {
        product_expr = "(((" + pool + ") - (" + nu_p_text + ") * (" +
                       amount_symbol(*reactant_sp, volume) + ")) / (" + nu_r_text + ")) / " +
                       format_number(volume);
    } else {
        product_expr = "((" + pool + ") - (" + nu_p_text + ") * (" +
                       amount_symbol(*reactant_sp, 1.0) + ")) / (" + nu_r_text + ")";
    }

    const SBMLParameter* coeff_param = nullptr;
    for (const auto& [pid, p] : model.parameters) {
        if (standardize_name(pid) == target_coeff_norm) {
            coeff_param = &p;
            break;
        }
    }
    bool has_coeff_ia = false;
    for (const auto& ia : model.initial_assignments) {
        if (standardize_name(ia.symbol) == target_coeff_norm) {
            has_coeff_ia = true;
            break;
        }
    }
    bool coeff_starts_zero = !has_coeff_ia && coeff_param != nullptr && coeff_param->value == 0.0;
    if (event_affine_source_trajectory != nullptr && constant_slow_r.has_value() &&
        coeff_starts_zero && positive_event_indices.size() == 1) {
        double slope_val = substance_units ? *constant_slow_r : (*constant_slow_r / volume);
        event_affine_source_trajectory->insert_or_assign(reactant_id, std::pair{0.0, slope_val});
    }

    SBMLParameter pool_param;
    pool_param.id = pool;
    pool_param.name = pool;
    pool_param.value = initial_pool;
    pool_param.constant = false;
    pool_param.value_set = true;
    model.parameters.insert_or_assign(pool, std::move(pool_param));

    set_species_amount(model, model.species[reactant_id], 0.0);
    set_species_amount(model, model.species[product_id], initial_pool / nu_r_value);
    add_rate_rule(model, pool, weighted(nu_p_text, nu_r_text));
    add_rate_rule(model, reactant_id, "if(gt(" + coefficient + ", 0), 0, " + slow_r_rule_expr + ")");
    add_assignment_rule(model, product_id, product_expr);

    std::string reactant_norm = standardize_name(reactant_id);
    for (std::size_t ev_idx : positive_event_indices) {
        auto& ev = model.events[ev_idx];
        bool has_r = false;
        for (const auto& ea : ev.assignments) {
            if (standardize_name(ea.variable) == reactant_norm) {
                has_r = true;
                break;
            }
        }
        if (!has_r) {
            ev.assignments.push_back(SBMLEventAssignment{reactant_id, "0"});
        }
    }

    std::unordered_set<std::string> participants = {reactant_id, product_id};
    move_fast_species_to_modifiers(model, participants, &reaction.id);

    return FastReactionOutcome{
        reaction.id,
        true,
        "the fast reaction is inactive while \"" + coefficient + "\" is zero; \"" +
            reactant_id + "\" is held at zero when it turns on and the pool is conserved",
        "",
    };
}

std::string event_only_stoichiometry(const SBMLModel& model, const SBMLSpeciesReference& reference) {
    std::string identifier = reference.id.value_or("");
    if (identifier.empty() || !reference.stoichiometry_math.empty()) {
        return "the fast reaction's stoichiometry is not a constant";
    }
    std::string key = standardize_name(identifier);
    for (const auto& rule : model.rules) {
        if (rule.variable && standardize_name(*rule.variable) == key) {
            return "a rule sets the fast reaction's stoichiometry, so the fast subsystem's pool changes continuously";
        }
    }
    for (const auto& ia : model.initial_assignments) {
        if (standardize_name(ia.symbol) == key) {
            return "an initial assignment sets the fast reaction's stoichiometry, which the pooled reduction does not evaluate";
        }
    }
    if (model.parameters.contains(identifier) || model.species.contains(identifier)) {
        return "the fast reaction's stoichiometry \"" + identifier +
               "\" shares its identifier with another element";
    }
    return "";
}

std::variant<SteadyStatePlan, std::string> completion_plan(
    const SymbolicTerm& term,
    const std::string& reactant_id,
    const std::string& product_id,
    const SymbolAnalysis& analysis,
    const std::unordered_set<std::string>& sourced,
    const SBMLModel& model) {
    auto holds_from_the_start = [&](const std::string& sp, std::string_view wanted) -> bool {
        auto val = initial_coefficient(term, analysis);
        if (!val.has_value() || sourced.count(sp) > 0) {
            return false;
        }
        return wanted == "+" ? (*val > 0.0) : (*val < 0.0);
    };

    auto turns_on_from_zero = [&](const std::string& sp_empty_init, std::string_view wanted) -> bool {
        auto init_c = initial_coefficient(term, analysis);
        if (!init_c.has_value() || *init_c != 0.0) {
            return false;
        }
        if (sourced.count(sp_empty_init) > 0) {
            return false;
        }
        auto sit = model.species.find(sp_empty_init);
        if (sit != model.species.end()) {
            auto amt = species_amount(model, sit->second);
            if (!amt.has_value() || *amt != 0.0) {
                return false;
            }
        }
        for (const auto& factor : term.factors) {
            for (const auto& name : collect_symbols(factor)) {
                std::string key = standardize_name(name);
                if (analysis.assignment_rules().count(key) > 0 ||
                    analysis.rate_rules().count(key) > 0) {
                    return false;
                }
                auto evit = analysis.event_values().find(key);
                if (evit == analysis.event_values().end() || evit->second.empty()) {
                    return false;
                }
                std::vector<double> values;
                for (const auto& text : evit->second) {
                    auto assigned = constant_value(text, analysis.resolver());
                    if (!assigned.has_value()) {
                        return false;
                    }
                    values.push_back(*assigned);
                }
                if (values.empty()) {
                    return false;
                }
                if (wanted == "+") {
                    if (!std::all_of(values.begin(), values.end(), [](double v) { return v > 0.0; })) {
                        return false;
                    }
                } else {
                    if (!std::all_of(values.begin(), values.end(), [](double v) { return v < 0.0; })) {
                        return false;
                    }
                }
            }
        }
        return true;
    };

    auto r_it = term.species.find(reactant_id);
    auto p_it = term.species.find(product_id);
    bool depends_on_reactant = (r_it != term.species.end() && r_it->second >= 1);
    bool depends_on_product = (p_it != term.species.end() && p_it->second >= 1);
    if (!depends_on_reactant && !depends_on_product) {
        return std::string("the fast reaction's rate does not depend on the species it converts, so it has no steady state");
    }

    auto sign = term_sign(term, analysis);
    SteadyStatePlan forward;
    forward.kind = "forward";
    forward.description = "species \"" + reactant_id + "\" is held at zero and \"" + product_id +
                          "\" carries the fast subsystem's pool";
    SteadyStatePlan backward;
    backward.kind = "backward";
    backward.description = "species \"" + product_id + "\" is held at zero and \"" + reactant_id +
                           "\" carries the fast subsystem's pool";

    if (depends_on_reactant && depends_on_product) {
        if (sign.has_value() && *sign == "+") return forward;
        if (sign.has_value() && *sign == "-") return backward;
        if (analysis.can_vanish_on_an_interval(term.factors)) {
            return std::string("an event sets the fast reaction's rate constant to zero, so the fast reaction stops constraining its species over an interval and the two species are no longer a function of their pool");
        }
        SteadyStatePlan sw;
        sw.kind = "switch";
        sw.description = "the species the fast reaction holds at zero follows the sign of its rate constant: \"" +
                         reactant_id + "\" while it is positive and \"" + product_id +
                         "\" while it is negative";
        sw.coefficient = coefficient_text(term);
        return sw;
    }
    if (depends_on_reactant) {
        if ((sign.has_value() && *sign == "+") ||
            (sign.has_value() && *sign == "0+" && holds_from_the_start(reactant_id, "+"))) {
            return forward;
        }
        if (sign.has_value() && *sign == "0+" && turns_on_from_zero(product_id, "+")) {
            SteadyStatePlan sw;
            sw.kind = "switch";
            sw.description = "the species the fast reaction holds at zero follows the sign of its rate constant: \"" +
                             product_id + "\" while it is zero and \"" + reactant_id +
                             "\" while it is positive";
            sw.coefficient = coefficient_text(term);
            return sw;
        }
        return std::string("the fast reaction's rate depends only on the species it consumes, and its rate constant is not provably positive for the whole run, so its steady state is not defined at every instant");
    }
    if ((sign.has_value() && *sign == "-") ||
        (sign.has_value() && *sign == "0-" && holds_from_the_start(product_id, "-"))) {
        return backward;
    }
    return std::string("the fast reaction's rate depends only on the species it produces, and its rate constant is not provably negative for the whole run, so its steady state is not defined at every instant");
}

std::variant<SteadyStatePlan, std::string> balance_plan(const std::vector<SymbolicTerm>& terms,
                                                        const std::string& reactant_id,
                                                        const std::string& product_id,
                                                        const SymbolAnalysis& analysis) {
    std::unordered_map<std::string, SymbolicTerm> by_species;
    for (const auto& t : terms) {
        if (t.species.size() != 1 || t.species.begin()->second != 1) {
            return std::string("the fast reaction's rate is not linear in one species per term");
        }
        const std::string& identifier = t.species.begin()->first;
        if (by_species.count(identifier) > 0) {
            return std::string("the fast reaction's rate balances a species against itself");
        }
        by_species[identifier] = t;
    }
    if (by_species.size() != 2 || by_species.count(reactant_id) == 0 ||
        by_species.count(product_id) == 0) {
        return std::string("the fast reaction's rate depends on a species it does not convert");
    }
    const SymbolicTerm& forward = by_species.at(reactant_id);
    const SymbolicTerm& backward = by_species.at(product_id);
    auto forward_sign = term_sign(forward, analysis);
    auto backward_sign = term_sign(backward, analysis);
    if (!forward_sign.has_value() || !backward_sign.has_value()) {
        return std::string("the signs of the fast reaction's rate constants cannot be established for the whole run, so the stability of its balance is not known");
    }
    if (*forward_sign == "0+" || *forward_sign == "0-" ||
        *backward_sign == "0+" || *backward_sign == "0-") {
        return std::string("an event can set one of the fast reaction's rate constants to zero, so its balance is not provably a single algebraic condition for the whole run");
    }
    if (*forward_sign != "+" || *backward_sign != "-") {
        return std::string("the fast reaction's balance is not stable: its rate does not decrease as the reaction proceeds");
    }
    SymbolicTerm negated = backward;
    negated.coefficient = -negated.coefficient;
    SteadyStatePlan plan;
    plan.kind = "balance";
    plan.description = "the fast subsystem is held on the balance between \"" + reactant_id +
                       "\" and \"" + product_id +
                       "\", and the slow reactions move it along the balance";
    plan.forward = coefficient_text(forward);
    plan.backward = coefficient_text(negated);
    plan.forward_value = forward.coefficient;
    plan.backward_value = -backward.coefficient;
    return plan;
}

FastReactionOutcome reduce_with_pool(
    SBMLModel& model,
    const SBMLReaction& reaction,
    const SBMLSpeciesReference& reactant,
    const SBMLSpeciesReference& product,
    OrderedMap<std::string, std::pair<double, double>>* event_affine_source_trajectory) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    const std::string& reactant_id = reactant.species;
    const std::string& product_id = product.species;
    auto r_it = model.species.find(reactant_id);
    auto p_it = model.species.find(product_id);
    if (r_it == model.species.end() || p_it == model.species.end()) {
        return refuse("the fast reaction refers to a species the model does not define");
    }
    if (reactant_id == product_id) {
        return refuse("the fast reaction converts a species into itself");
    }
    for (const auto& mod : reaction.modifiers) {
        if (mod == reactant_id || mod == product_id) {
            return refuse("species \"" + mod +
                          "\" is a modifier of the fast reaction, so the reaction does not change it");
        }
    }
    const SBMLSpecies* reactant_sp = &r_it->second;
    const SBMLSpecies* product_sp = &p_it->second;
    if (reactant_sp->compartment != product_sp->compartment) {
        return refuse("the fast reaction's two species are in different compartments, so their pool is not a single amount");
    }
    if (reactant_sp->has_only_substance_units != product_sp->has_only_substance_units) {
        return refuse("the fast reaction's two species do not carry the same kind of quantity, so their steady state is not a single algebraic condition");
    }
    auto controlled = controlled_symbols(model);
    auto delayed = delayed_species(model);
    for (const SBMLSpecies* sp : {reactant_sp, product_sp}) {
        if (sp->constant) {
            return refuse("species \"" + sp->id + "\" is constant");
        }
        if (sp->boundary_condition) {
            return refuse("species \"" + sp->id + "\" is a bound" "ary species");
        }
        if ((sp->conversion_factor.has_value() && !sp->conversion_factor->empty()) ||
            (model.conversion_factor.has_value() && !model.conversion_factor->empty())) {
            return refuse("species \"" + sp->id +
                          "\" has a conversion factor, which the pooled reduction does not carry");
        }
        if (!(sp->initial_amount_set.value_or(false) ||
              sp->initial_concentration_set.value_or(false))) {
            return refuse("species \"" + sp->id + "\" has no initial value");
        }
        if (delayed.count(standardize_name(sp->id)) > 0 && !delay_is_rewritable(model, sp->id)) {
            return refuse("species \"" + sp->id +
                          "\" is read by a delay expression, whose value before the delay elapses is the species' declared initial value");
        }
    }
    if (!reactant_sp->compartment.empty()) {
        auto comp_it = model.compartments.find(reactant_sp->compartment);
        if (comp_it != model.compartments.end()) {
            if (!comp_it->second.constant) {
                return refuse("compartment \"" + comp_it->second.id + "\" is not constant");
            }
            if (controlled.count(standardize_name(comp_it->second.id)) > 0) {
                return refuse("compartment \"" + comp_it->second.id +
                              "\" is reassigned by a rule, an initial assignment, or an event");
            }
        }
    }
    double volume = compartment_volume(model, *reactant_sp);
    if (!std::isfinite(volume) || volume <= 0.0) {
        return refuse("the fast reaction's compartment has no usable volume");
    }

    struct StoichEntry {
        std::string text;
        double value = 0.0;
    };
    StoichEntry nu_r, nu_p;
    std::unordered_map<std::string, std::string> stoichiometry_ids;
    for (const auto& [role, ref_ptr] : {std::pair{std::string_view("reactant"), &reactant},
                                        std::pair{std::string_view("product"), &product}}) {
        double value = ref_ptr->stoichiometry;
        if (!std::isfinite(value) || value <= 0.0) {
            return refuse("the fast reaction's stoichiometry is not a positive value");
        }
        StoichEntry& dst = (role == "reactant") ? nu_r : nu_p;
        if (!ref_ptr->variable_stoichiometry) {
            dst = StoichEntry{format_number(value), value};
            continue;
        }
        std::string identifier = ref_ptr->id.value_or("");
        std::string problem = event_only_stoichiometry(model, *ref_ptr);
        if (!problem.empty()) {
            return refuse(problem);
        }
        dst = StoichEntry{identifier, value};
        stoichiometry_ids[std::string(role)] = identifier;
    }

    for (const auto& expr : model_expressions(model)) {
        auto names = extract_ident_tokens(expr);
        if (names.count(reaction.id) > 0) {
            return refuse("an expression reads the fast reaction \"" + reaction.id +
                          "\"'s rate, which its steady state does not define");
        }
        if (names.count("rateOf") > 0 &&
            (names.count(reactant_id) > 0 || names.count(product_id) > 0)) {
            return refuse("an expression reads the rate of change of a species the fast reaction converts");
        }
    }

    std::string rate_str = kinetic_law_math(reaction);
    MathExprPtr expr = parse_expression(rate_str);
    if (!expr) {
        return refuse("the fast reaction's kinetic law is not a supported expression");
    }
    expr = inline_function_calls(expr, model.function_definitions);
    if (reaction.kinetic_law && !reaction.kinetic_law->local_parameters.empty()) {
        std::unordered_map<std::string, MathExprPtr> local;
        for (const auto& lp : reaction.kinetic_law->local_parameters) {
            local[standardize_name(lp.id)] = make_number(lp.value);
        }
        expr = substitute_by_standardized_name(expr, local);
    }
    ConstantResolver resolver(model, reaction);
    SymbolAnalysis analysis(model, reaction, resolver, {reactant_id, product_id});
    auto terms = extract_symbolic_terms(expr, resolver, analysis);
    std::optional<SteadyStatePlan> piecewise_plan;
    if (!terms.has_value()) {
        piecewise_plan = piecewise_switch_plan(expr, reactant_id, product_id, resolver, analysis);
        if (!piecewise_plan.has_value()) {
            return refuse("the fast reaction's kinetic law is not a sum of species products with coefficients that do not depend on the species");
        }
    }

    SteadyStatePlan plan;
    bool varying = false;
    if (piecewise_plan.has_value()) {
        plan = *piecewise_plan;
        varying = true;
    } else {
        std::vector<SymbolicTerm> active;
        for (const auto& t : *terms) {
            if (t.coefficient != 0.0) {
                active.push_back(t);
            }
        }
        if (active.size() == 1) {
            if (auto zsc = zero_switch_coefficient(model, active[0], analysis, reactant_id, *reactant_sp);
                zsc.has_value()) {
                return reduce_zero_switch(model, reaction, reactant, product, *zsc,
                                          event_affine_source_trajectory);
            }
        }
        for (const auto& t : active) {
            for (const auto& sid : t.species_ids()) {
                if (sid != reactant_id && sid != product_id) {
                    return refuse("the fast reaction's rate depends on a species it does not convert");
                }
            }
        }
        if (active.empty()) {
            return FastReactionOutcome{
                reaction.id,
                true,
                "its kinetic law is zero for every state, so the reaction never carries a flux and is removed",
                "",
            };
        }
        std::variant<SteadyStatePlan, std::string> plan_or_err;
        if (active.size() == 1) {
            std::unordered_set<std::string> sourced;
            for (const auto& [oid, other] : model.reactions) {
                if (oid == reaction.id) {
                    continue;
                }
                for (const auto& id : {reactant_id, product_id}) {
                    if (signed_stoichiometry(other, id) > 0.0) {
                        sourced.insert(id);
                    }
                }
            }
            plan_or_err = completion_plan(active[0], reactant_id, product_id, analysis, sourced, model);
        } else if (active.size() == 2) {
            plan_or_err = balance_plan(active, reactant_id, product_id, analysis);
        } else {
            return refuse("the fast reaction's rate is a sum of more than two terms, so its pseudo steady state is a multi-term balance that needs an algebraic solve in the simulation engine");
        }
        if (const auto* err = std::get_if<std::string>(&plan_or_err)) {
            return refuse(*err);
        }
        plan = std::get<SteadyStatePlan>(plan_or_err);
        varying = std::any_of(active.begin(), active.end(),
                              [](const SymbolicTerm& t) { return !t.factors.empty(); });
    }

    const SBMLSpeciesReference* varying_reference =
        reactant.variable_stoichiometry ? &reactant
                                        : (product.variable_stoichiometry ? &product : nullptr);
    std::string stoich_id =
        (varying_reference != nullptr) ? varying_reference->id.value_or("") : std::string{};
    std::string held_id, state_id;
    if (plan.kind == "forward") {
        held_id = reactant_id;
        state_id = product_id;
    } else if (plan.kind == "backward") {
        held_id = product_id;
        state_id = reactant_id;
    }

    bool transfer_stoichiometry = false;
    for (const SBMLSpecies* sp : {reactant_sp, product_sp}) {
        if (controlled.count(standardize_name(sp->id)) == 0) {
            continue;
        }
        if (!held_id.empty() && !stoich_id.empty() &&
            standardize_name(sp->id) == standardize_name(held_id)) {
            transfer_stoichiometry = true;
            continue;
        }
        return refuse("species \"" + sp->id +
                      "\" is reassigned by a rule, an initial assignment, or an event");
    }
    if (!stoichiometry_ids.empty() && varying) {
        return refuse("an event changes the fast reaction's stoichiometry while its rate constants change during the run, so re-expressing the steady state at that event needs an assignment computed from the state, which the event lowering does not carry");
    }
    if (!stoichiometry_ids.empty() && plan.kind == "switch") {
        return refuse("an event changes the fast reaction's stoichiometry while the species it holds at zero can change, so re-expressing the steady state at that event needs an assignment computed from the state, which the event lowering does not carry");
    }

    struct SlowEntry {
        double sigma_r;
        double sigma_p;
        std::string law;
    };
    std::vector<SlowEntry> slow;
    for (const auto& [oid, other] : model.reactions) {
        if (oid == reaction.id) {
            continue;
        }
        for (const auto& ref : other.reactants) {
            if ((ref.species == reactant_id || ref.species == product_id) &&
                ref.variable_stoichiometry) {
                return refuse("reaction \"" + other.id + "\" changes species \"" + ref.species +
                              "\" with a stoichiometry that is not a constant");
            }
        }
        for (const auto& ref : other.products) {
            if ((ref.species == reactant_id || ref.species == product_id) &&
                ref.variable_stoichiometry) {
                return refuse("reaction \"" + other.id + "\" changes species \"" + ref.species +
                              "\" with a stoichiometry that is not a constant");
            }
        }
        double sigma_r = signed_stoichiometry(other, reactant_id);
        double sigma_p = signed_stoichiometry(other, product_id);
        if (sigma_r == 0.0 && sigma_p == 0.0) {
            continue;
        }
        auto law = global_kinetic_law(other);
        if (!law.has_value()) {
            return refuse("reaction \"" + other.id + "\" has no kinetic law the pooled reduction can use");
        }
        slow.push_back(SlowEntry{sigma_r, sigma_p, *law});
    }

    auto initial_r = species_amount(model, *reactant_sp);
    auto initial_p = species_amount(model, *product_sp);
    if (!initial_r.has_value() || !initial_p.has_value()) {
        return refuse("the fast reaction's species have no usable initial amount");
    }
    double initial_pool = nu_p.value * (*initial_r) + nu_r.value * (*initial_p);

    auto symbol_value = [&](const SBMLSpecies& sp, const std::string& amount) -> std::string {
        if (sp.has_only_substance_units) {
            return amount;
        }
        return "(" + amount + ") / " + format_number(volume);
    };
    auto weighted = [&](const std::string& wr, const std::string& wp) -> std::string {
        std::vector<std::string> pieces;
        for (const auto& e : slow) {
            std::string w = weight_text(wr, e.sigma_r, wp, e.sigma_p);
            if (w != "0") {
                pieces.push_back("(" + w + ") * (" + e.law + ")");
            }
        }
        return join_plus(pieces);
    };

    std::vector<SBMLRule> new_rules;
    if (!stoichiometry_ids.empty()) {
        std::string state_id_mut, other_id_mut;
        std::string state_rate, other_amount;
        double state_amount = 0.0;
        if (plan.kind == "forward") {
            state_id_mut = product_id;
            other_id_mut = reactant_id;
            state_rate = weighted("(" + nu_p.text + ") / (" + nu_r.text + ")", "1");
            state_amount = initial_pool / nu_r.value;
            other_amount = "0";
        } else if (plan.kind == "backward") {
            state_id_mut = reactant_id;
            other_id_mut = product_id;
            state_rate = weighted("1", "(" + nu_r.text + ") / (" + nu_p.text + ")");
            state_amount = initial_pool / nu_p.value;
            other_amount = "0";
        } else {
            state_id_mut = reactant_id;
            other_id_mut = product_id;
            std::string ratio = "(" + plan.forward + ") / (" + plan.backward + ")";
            std::string denominator = "((" + nu_p.text + ") + (" + nu_r.text + ") * " + ratio + ")";
            state_rate = slow.empty() ? "0" : ("(" + weighted(nu_p.text, nu_r.text) + ") / " + denominator);
            double ratio_value = plan.forward_value / plan.backward_value;
            state_amount = initial_pool / (nu_p.value + nu_r.value * ratio_value);
            other_amount = ratio + " * " + amount_symbol(model.species[state_id_mut], volume);
        }
        SBMLSpecies& state_sp_mut = model.species[state_id_mut];
        const SBMLSpecies& other_sp_ref = model.species[other_id_mut];
        set_species_amount(model, state_sp_mut, state_amount);
        new_rules.push_back(make_sbml_rule("rate", state_sp_mut.id, symbol_value(state_sp_mut, state_rate)));
        new_rules.push_back(make_sbml_rule("assignment", other_sp_ref.id, symbol_value(other_sp_ref, other_amount)));
        for (const auto& [role, identifier] : stoichiometry_ids) {
            double val = (role == "reactant") ? nu_r.value : nu_p.value;
            SBMLParameter p;
            p.id = identifier;
            p.name = identifier;
            p.value = val;
            p.constant = false;
            p.value_set = true;
            model.parameters.insert_or_assign(identifier, std::move(p));
        }
    } else {
        std::string pool = unique_identifier(model, "__fast_pool_" + standardize_name(reaction.id));
        auto [amount_r, amount_p] = plan.amounts(pool, nu_r.text, nu_p.text);
        SBMLParameter p;
        p.id = pool;
        p.name = pool;
        p.value = initial_pool;
        p.constant = false;
        p.value_set = true;
        model.parameters.insert_or_assign(pool, std::move(p));
        new_rules.push_back(make_sbml_rule("rate", pool, weighted(nu_p.text, nu_r.text)));
        new_rules.push_back(make_sbml_rule("assignment", reactant_sp->id, symbol_value(*reactant_sp, amount_r)));
        new_rules.push_back(make_sbml_rule("assignment", product_sp->id, symbol_value(*product_sp, amount_p)));
    }
    model.rules.insert(model.rules.end(),
                       std::make_move_iterator(new_rules.begin()),
                       std::make_move_iterator(new_rules.end()));
    std::unordered_map<std::string, double> orig_amounts{{reactant_id, *initial_r},
                                                         {product_id, *initial_p}};
    rewrite_fast_reduction_delays(model, orig_amounts, volume);
    if (transfer_stoichiometry &&
        !event_stoichiometry_transfer(model, held_id, state_id, stoich_id, volume)) {
        return refuse("an event changes the stoichiometry and the held species without a constant amount it can transfer to the pool state");
    }
    std::unordered_set<std::string> participants = {reactant_id, product_id};
    move_fast_species_to_modifiers(model, participants, &reaction.id);
    return FastReactionOutcome{reaction.id, true, plan.description, ""};
}

// ---------------------------------------------------------------------------
// Top-level per-reaction dispatcher & connected-component partitioning
// ---------------------------------------------------------------------------

std::unordered_map<std::string, std::vector<std::string>> shared_fast_species(
    const std::vector<SBMLReaction>& fast,
    const SBMLModel& model) {
    std::unordered_map<std::string, std::vector<std::string>> owners;
    for (const auto& rxn : fast) {
        for (const auto& sid : reaction_species_ids(rxn, &model)) {
            owners[sid].push_back(rxn.id);
        }
    }
    for (auto it = owners.begin(); it != owners.end();) {
        if (it->second.size() <= 1) {
            it = owners.erase(it);
        } else {
            ++it;
        }
    }
    return owners;
}

std::vector<std::vector<SBMLReaction>> fast_reaction_components(
    const std::vector<SBMLReaction>& fast,
    const SBMLModel& model) {
    std::unordered_map<std::string, const SBMLReaction*> by_id;
    std::unordered_map<std::string, std::vector<std::string>> species_to_rxns;
    for (const auto& rxn : fast) {
        by_id[rxn.id] = &rxn;
        for (const auto& sid : reaction_species_ids(rxn, &model)) {
            species_to_rxns[sid].push_back(rxn.id);
        }
    }
    std::unordered_set<std::string> visited;
    std::vector<std::vector<SBMLReaction>> components;
    for (const auto& rxn : fast) {
        if (visited.count(rxn.id) > 0) {
            continue;
        }
        std::vector<std::string> queue{rxn.id};
        visited.insert(rxn.id);
        std::vector<SBMLReaction> comp;
        for (std::size_t q = 0; q < queue.size(); ++q) {
            const std::string& cur = queue[q];
            const SBMLReaction* cur_rxn = by_id[cur];
            comp.push_back(*cur_rxn);
            for (const auto& sid : reaction_species_ids(*cur_rxn, &model)) {
                auto sit = species_to_rxns.find(sid);
                if (sit == species_to_rxns.end()) {
                    continue;
                }
                for (const auto& neighbor : sit->second) {
                    if (visited.insert(neighbor).second) {
                        queue.push_back(neighbor);
                    }
                }
            }
        }
        components.push_back(std::move(comp));
    }
    return components;
}

std::string format_shared_owners(const std::vector<std::string>& owners) {
    std::string out;
    for (std::size_t i = 0; i < owners.size(); ++i) {
        if (i > 0) out += ", ";
        out += "\"" + owners[i] + "\"";
    }
    return out;
}

FastReactionOutcome reduce_fast_reaction(
    SBMLModel& model,
    const SBMLReaction& reaction,
    const std::unordered_map<std::string, std::vector<std::string>>& shared,
    OrderedMap<std::string, std::pair<double, double>>* event_affine_source_trajectory) {
    auto refuse = [&](std::string reason) {
        return FastReactionOutcome{reaction.id, false, "", std::move(reason)};
    };

    if (reaction_id_is_referenced(model, reaction.id)) {
        return refuse("fast reaction \"" + reaction.id +
                      "\" is referenced by id in a model expression");
    }
    if (reaction.multi_intra_species) {
        return refuse("the fast reaction is an intra-species reaction");
    }
    std::vector<SBMLSpeciesReference> reactants, products;
    for (const auto& ref : reaction.reactants) {
        if (!is_ghost_empty_set(ref.species, &model)) {
            reactants.push_back(ref);
        }
    }
    for (const auto& ref : reaction.products) {
        if (!is_ghost_empty_set(ref.species, &model)) {
            products.push_back(ref);
        }
    }

    if ((reactants.size() == 2 && products.size() == 1) ||
        (reactants.size() == 1 && products.size() == 2)) {
        for (const auto& identifier : reaction_species_ids(reaction, &model)) {
            auto sit = shared.find(identifier);
            if (sit != shared.end()) {
                return refuse("species \"" + identifier + "\" also takes part in the fast reaction " +
                              format_shared_owners(sit->second) +
                              ", so the fast subsystem is not an isolated equilibrium");
            }
        }
        if (reactants.size() == 2) {
            return reduce_bimolecular_equilibrium(model, reaction, reactants, products[0], false);
        }
        return reduce_bimolecular_equilibrium(model, reaction, products, reactants[0], true);
    }

    if (reactants.size() == 2 && products.size() == 2) {
        for (const auto& identifier : reaction_species_ids(reaction, &model)) {
            auto sit = shared.find(identifier);
            if (sit != shared.end()) {
                return refuse("species \"" + identifier + "\" also takes part in the fast reaction " +
                              format_shared_owners(sit->second) +
                              ", so the fast subsystem is not an isolated equilibrium");
            }
        }
        return reduce_bimolecular_exchange_equilibrium(model, reaction, reactants, products);
    }

    if (reactants.size() != 1 || products.size() != 1) {
        return refuse("the fast reaction does not convert exactly one species into exactly one species");
    }

    const SBMLSpeciesReference& reactant = reactants[0];
    const SBMLSpeciesReference& product = products[0];
    for (const auto& identifier : {reactant.species, product.species}) {
        auto sit = shared.find(identifier);
        if (sit != shared.end()) {
            return refuse("species \"" + identifier + "\" also takes part in the fast reaction " +
                          format_shared_owners(sit->second) +
                          ", so the fast subsystem is a multi-species balance; reproducing it needs an algebraic solve in the simulation engine, which is a separate feature rather than a missing diagnostic");
        }
    }

    if (reactant.variable_stoichiometry || product.variable_stoichiometry) {
        return reduce_with_pool(model, reaction, reactant, product,
                                event_affine_source_trajectory);
    }

    double reactant_stoichiometry = reactant.stoichiometry;
    double product_stoichiometry = product.stoichiometry;
    if (!std::isfinite(reactant_stoichiometry) || !std::isfinite(product_stoichiometry) ||
        reactant_stoichiometry <= 0.0 || product_stoichiometry <= 0.0) {
        return refuse("the fast reaction's stoichiometry is not a positive constant");
    }
    if (reactant_stoichiometry != std::round(reactant_stoichiometry) ||
        product_stoichiometry != std::round(product_stoichiometry)) {
        return refuse("the fast reaction's stoichiometry is not a positive integer count");
    }

    std::string rate = kinetic_law_math(reaction);
    if (trim_copy(rate).empty()) {
        return refuse("the fast reaction has no kinetic law");
    }
    MathExprPtr expression = parse_expression(rate);
    if (!expression) {
        return refuse("the fast reaction's kinetic law is not a supported expression");
    }
    expression = inline_function_calls(expression, model.function_definitions);

    ConstantResolver resolver(model, reaction);
    auto terms = extract_rate_terms(expression, model, resolver);
    if (!terms.has_value()) {
        for (const auto& name : collect_symbols(expression)) {
            if (resolver.is_time_dependent(name)) {
                return reduce_with_pool(model, reaction, reactant, product,
                                        event_affine_source_trajectory);
            }
        }
        return refuse("the fast reaction's kinetic law is not a supported expression");
    }

    std::vector<RateTerm> active;
    for (const auto& term : *terms) {
        if (term.coefficient != 0.0) {
            active.push_back(term);
        }
    }
    if (active.empty()) {
        return FastReactionOutcome{
            reaction.id,
            true,
            "its kinetic law is zero for every state, so the reaction never carries a flux and is removed",
            "",
        };
    }

    for (const auto& term : active) {
        for (const auto& identifier : term.species_ids()) {
            if (identifier != reactant.species && identifier != product.species) {
                return refuse("the fast reaction's rate depends on a species it does not convert");
            }
        }
    }
    if (active.size() == 1) {
        return reduce_to_completion(model, reaction, reactant, product,
                                    reactant_stoichiometry, product_stoichiometry, active[0]);
    }
    if (active.size() == 2) {
        return reduce_to_balance(model, reaction, reactant, product,
                                 reactant_stoichiometry, product_stoichiometry, active);
    }
    return refuse("the fast reaction's rate is a sum of more than two terms, so its pseudo steady state is a multi-term balance that needs an algebraic solve in the simulation engine");
}

} // namespace

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

std::string fast_reaction_rule_description(std::optional<int> level,
                                           std::optional<int> version) {
    if (level.has_value() && *level == 3 && version.has_value() && *version >= 2) {
        return "SBML Level 3 Version 2 Core Sec. 4.11 removed the fast attribute; a document that "
               "still sets it states the Level 3 Version 1 / Level 2 intent, whose rule asks for "
               "a pseudo steady-state approximation of such a reaction";
    }
    if (level.has_value() && *level == 3) {
        return "SBML Level 3 Version 1 Core Sec. 4.11 asks for a pseudo steady-state approximation "
               "of such a reaction";
    }
    if (level.has_value() && *level == 2) {
        if (version.has_value() && *version >= 2) {
            return "SBML Level 2 Sec. 4.13 asks for a pseudo steady-state approximation of such a "
                   "reaction";
        }
        return "SBML Level 2 Sec. 4.9 says that a fast reaction may be used to reduce the number "
               "of equations the model needs (a pseudo steady-state approximation of such a reaction)";
    }
    return "SBML asks for a pseudo steady-state approximation of such a reaction";
}

OrderedMap<std::string, FastReactionOutcome> lower_fast_reactions(
    SBMLModel& model,
    bool native_dae_runtime,
    OrderedMap<std::string, std::pair<double, double>>* event_affine_source_trajectory) {
    (void)native_dae_runtime;

    std::vector<SBMLReaction> fast;
    for (const auto& [_, rxn] : model.reactions) {
        if (rxn.fast) {
            fast.push_back(rxn);
        }
    }
    if (fast.empty()) {
        return {};
    }

    OrderedMap<std::string, FastReactionOutcome> outcomes;
    std::unordered_set<std::string> reduced;
    auto shared = shared_fast_species(fast, model);

    std::unordered_set<std::string> handled_coupled;
    if (!shared.empty()) {
        for (const auto& component : fast_reaction_components(fast, model)) {
            if (component.size() < 2) {
                continue;
            }
            bool any_ref = false;
            for (const auto& rxn : component) {
                if (reaction_id_is_referenced(model, rxn.id)) {
                    any_ref = true;
                    break;
                }
            }
            if (any_ref) {
                continue;
            }
            auto coupled_outcomes = reduce_coupled_linear_fast_component(model, component);
            if (coupled_outcomes.has_value()) {
                for (const auto& [rxn_id, outcome] : *coupled_outcomes) {
                    outcomes.insert_or_assign(rxn_id, outcome);
                    if (outcome.reduced) {
                        reduced.insert(rxn_id);
                        handled_coupled.insert(rxn_id);
                    }
                }
            }
        }
    }

    for (const auto& reaction : fast) {
        if (handled_coupled.count(reaction.id) > 0) {
            continue;
        }
        FastReactionOutcome outcome =
            reduce_fast_reaction(model, reaction, shared, event_affine_source_trajectory);
        bool is_reduced = outcome.reduced;
        outcomes.insert_or_assign(reaction.id, std::move(outcome));
        if (is_reduced) {
            reduced.insert(reaction.id);
        }
    }

    for (const auto& rid : reduced) {
        model.reactions.erase(rid);
    }
    return outcomes;
}

std::vector<SBMLImportWarning> format_fast_reaction_warnings(
    const OrderedMap<std::string, FastReactionOutcome>& outcomes,
    std::optional<int> level,
    std::optional<int> version) {
    std::vector<SBMLImportWarning> warnings;
    warnings.reserve(outcomes.size());
    std::string rule_text = fast_reaction_rule_description(level, version);
    for (const auto& [reaction_id, outcome] : outcomes) {
        if (outcome.reduced) {
            warnings.push_back(SBMLImportWarning{
                "fastReaction",
                "Reaction \"" + reaction_id + "\" is marked fast (fast=\"true\"); " + rule_text +
                    ", and this reaction reduces to one: " + outcome.detail + ".",
                1,
                "info",
            });
        } else {
            warnings.push_back(SBMLImportWarning{
                "fastReaction",
                "Reaction \"" + reaction_id + "\" is marked fast (fast=\"true\"); " + rule_text +
                    ", and " + outcome.reason +
                    ". BNG3 has no fast-equilibrium solve, so the reaction is kept as an ordin" "ary "
                    "reaction, and treating it as one changes the trajectory relative to the "
                    "source model's.",
                1,
                "approximated",
            });
        }
    }
    return warnings;
}

} // namespace bng::atomizer
