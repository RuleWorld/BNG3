#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "atomizer/ir.hpp"

namespace bng::atomizer {

class Species;

/**
 * Parse a numeric bond identifier (`"1"`, `"2"`, ...). Returns `std::nullopt`
 * for wildcards (`"+"`, `"?"`) or non-integer strings.
 */
std::optional<int> parse_bond_number(std::string_view value) noexcept;

/**
 * A BNGL binding or modification site.
 */
class Component {
public:
    std::string name;
    std::string idx;
    std::vector<std::string> states;
    std::vector<std::string> bonds;
    std::string active_state;

    Component() = default;
    explicit Component(std::string name_in,
                       std::string idx_in = "",
                       std::vector<std::string> bonds_in = {},
                       std::vector<std::string> states_in = {});

    Component copy() const;

    void add_state(std::string_view state, bool update = true);
    void add_states(const std::vector<std::string>& states_in, bool update = true);

    void add_bond(std::string_view bond);
    void add_bond(int bond);

    bool set_active_state(std::string_view state);
    const std::string& get_name() const noexcept { return name; }
    bool has_wildcard_bonds() const noexcept;
    void reset();

    std::string get_rule_str() const;
    std::string get_total_str() const;
    std::string str2() const;
    std::string to_string() const { return get_rule_str(); }
    const std::string& hash() const noexcept { return name; }

    bool operator==(const Component& other) const = default;
};

/**
 * A BNGL molecule instance or molecule type.
 */
class Molecule {
public:
    std::string name;
    std::string idx;
    std::vector<Component> components;
    std::string compartment;
    std::string true_name;
    int unique_identifier = 0;

    Molecule() = default;
    explicit Molecule(std::string name_in, std::string idx_in = "");

    Molecule copy() const;

    void add_component(Component component, bool overlap = false);
    void set_compartment(std::string_view comp);

    Component* get_component_by_id(std::string_view component_idx);
    const Component* get_component_by_id(std::string_view component_idx) const;

    std::vector<int> get_bond_numbers() const;

    Component* get_component(std::string_view component_name);
    const Component* get_component(std::string_view component_name) const;

    void remove_component(std::string_view component_name);
    void remove_components(const std::vector<Component>& to_remove);

    void add_bond(std::string_view component_name, int bond_name);

    std::vector<Component> get_component_with_bonds() const;
    bool contains(std::string_view component_name) const;
    bool has_wildcard_bonds() const;

    void extend(const Molecule& molecule);
    void update(const Molecule& molecule);
    void reset();

    int distance(const Molecule& other) const;
    void compare(Molecule& other);

    std::string to_string(bool full = false);
    std::string to_string(bool full = false) const;
    std::string str2();
    std::string str2() const;
    std::string str3() const;

    bool operator==(const Molecule& other) const = default;
};

struct AtomicPatternResult {
    OrderedMap<std::string, Species> atomic_patterns;
    std::vector<std::string> reaction_center;
    std::vector<std::string> context;
};

/**
 * A connected or disconnected BNGL species pattern.
 */
class Species {
public:
    std::vector<Molecule> molecules;
    std::vector<int> bond_numbers;
    std::vector<std::pair<std::string, std::string>> bonds;
    int identifier = 0;
    std::string idx;

    Species() = default;

    std::vector<int> get_bond_numbers() const;
    Species copy() const;

    Molecule* get_molecule_by_id(std::string_view mol_idx);
    const Molecule* get_molecule_by_id(std::string_view mol_idx) const;

    void add_molecule(Molecule molecule, bool concatenate = false, int iteration = 1);
    void add_compartment(std::string_view tags);
    void delete_molecule(std::string_view molecule_name);

    Molecule* get_molecule(std::string_view molecule_name);
    const Molecule* get_molecule(std::string_view molecule_name) const;

    std::size_t get_size() const noexcept { return molecules.size(); }
    std::vector<std::string> get_molecule_names() const;
    bool contains(std::string_view molecule_name) const;
    bool has_wildcard_bonds() const;

    AtomicPatternResult extract_atomic_patterns(std::string_view action,
                                                std::string_view site1,
                                                std::string_view site2,
                                                bool differentiate_dimers = false);

    OrderedMap<std::string, OrderedMap<std::string, std::vector<std::pair<std::string, std::string>>>>
    list_of_bonds(const OrderedMap<std::string, std::string>& name_dict) const;

    void extend(const Species& species, bool update = true);

    static double sequence_match_ratio(const std::vector<std::string>& left,
                                       const std::vector<std::string>& right);

    void update_bonds(const std::vector<int>& bond_nums);
    void delete_bond(const std::vector<std::string>& molecule_pair);
    void append(const Species& species);

    void sort();
    void renumber_bonds();

    std::string to_string(bool full = false);
    std::string to_string(bool full = false) const;
    std::string str2();
    std::string str2() const;
    void reset();

    bool operator==(const Species& other) const;
};

/**
 * A state, bond, or molecule operation attached to a reaction rule.
 */
class Action {
public:
    std::string action;
    std::string site1;
    std::string site2;

    Action() = default;
    Action(std::string action_in, std::string site1_in, std::string site2_in = "")
        : action(std::move(action_in))
        , site1(std::move(site1_in))
        , site2(std::move(site2_in)) {}

    void set_action(std::string action_in, std::string site1_in, std::string site2_in = "");
    std::string to_string() const;

    bool operator==(const Action& other) const = default;
};

/**
 * A rule-based reaction with structured patterns and actions.
 */
class Rule {
public:
    std::string label;
    std::vector<Species> reactants;
    std::vector<Species> products;
    std::vector<std::string> rates;
    bool bidirectional = false;
    std::vector<Action> actions;
    std::vector<std::pair<std::string, std::string>> mapping;

    Rule() = default;
    explicit Rule(std::string label_in) : label(std::move(label_in)) {}

    void add_reactant(Species reactant);
    void add_product(Species product);
    void add_reactant_list(const std::vector<Species>& reactant_list);
    void add_product_list(const std::vector<Species>& product_list);
    void add_rate(std::string rate);
    void add_mapping(std::pair<std::string, std::string> map_pair);
    void add_mapping_list(const std::vector<std::pair<std::string, std::string>>& mappings);
    void add_action_list(const std::vector<Action>& action_list);

    std::string to_string() const;

    bool operator==(const Rule& other) const = default;
};

/**
 * Container for translation and annotation lookup tables.
 */
class Databases {
public:
    OrderedMap<std::string, Species> translator;
    OrderedMap<std::string, std::string> synthesis_database;
    OrderedMap<std::string, std::string> catalysis_database;
    OrderedMap<std::string, std::string> raw_database;
    OrderedMap<std::string, std::string> label_dictionary;
    OrderedMap<std::string, std::string> synthesis_database2;

    Databases() = default;

    OrderedMap<std::string, std::string>& get_raw_database() noexcept { return raw_database; }
    const OrderedMap<std::string, std::string>& get_raw_database() const noexcept { return raw_database; }

    OrderedMap<std::string, std::string>& get_label_dictionary() noexcept { return label_dictionary; }
    const OrderedMap<std::string, std::string>& get_label_dictionary() const noexcept { return label_dictionary; }

    void add2_label_dictionary(const std::vector<std::string>& key, std::string value);

    OrderedMap<std::string, Species>& get_translator() noexcept { return translator; }
    const OrderedMap<std::string, Species>& get_translator() const noexcept { return translator; }
};

/**
 * Simple state descriptor retained for source compatibility.
 */
struct States {
    std::string name;
    std::string idx;

    States() = default;
    States(std::string name_in, std::string idx_in = "")
        : name(std::move(name_in)), idx(std::move(idx_in)) {}

    bool operator==(const States& other) const = default;
};

/**
 * Parse a BNGL pattern and report fragments that could not be parsed.
 */
std::pair<Species, std::vector<std::string>> read_from_string_with_diagnostics(
    std::string_view pattern_str);

/**
 * Parse a BNGL pattern, including species and molecule compartments.
 */
Species read_from_string(std::string_view pattern_str);

} // namespace bng::atomizer
