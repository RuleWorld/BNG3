#include "atomizer/structures.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <map>
#include <memory>
#include <set>
#include <unordered_map>
#include <unordered_set>

namespace bng::atomizer {

namespace {

std::string_view trim_sv(std::string_view s) noexcept {
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) {
        s.remove_prefix(1);
    }
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) {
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

std::string replace_dash_with_underscore(std::string_view s) {
    std::string out(s);
    for (char& c : out) {
        if (c == '-') {
            c = '_';
        }
    }
    return out;
}

std::string join_sv(const std::vector<std::string>& items, std::string_view sep) {
    std::string out;
    for (std::size_t i = 0; i < items.size(); ++i) {
        if (i > 0) {
            out.append(sep);
        }
        out.append(items[i]);
    }
    return out;
}

bool contains_str(const std::vector<std::string>& items, std::string_view target) noexcept {
    for (const auto& item : items) {
        if (item == target) {
            return true;
        }
    }
    return false;
}

bool is_ident_start(unsigned char c) noexcept {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

bool is_ident_char(unsigned char c) noexcept {
    return is_ident_start(c) || (c >= '0' && c <= '9');
}

std::vector<std::string_view> split_top_level(std::string_view value, char separator) {
    std::vector<std::string_view> parts;
    std::size_t start = 0;
    int depth = 0;
    for (std::size_t i = 0; i < value.size(); ++i) {
        char ch = value[i];
        if (ch == '(') {
            ++depth;
        } else if (ch == ')') {
            depth = std::max(depth - 1, 0);
        } else if (ch == separator && depth == 0) {
            parts.push_back(value.substr(start, i - start));
            start = i + 1;
        }
    }
    parts.push_back(value.substr(start));
    return parts;
}

std::string strip_trailing_c_suffix(std::string_view s) {
    std::size_t pos = s.rfind("_C");
    if (pos == std::string_view::npos) {
        return std::string(s);
    }
    std::string_view tail = s.substr(pos + 2);
    if (tail.find('_') != std::string_view::npos) {
        return std::string(s);
    }
    return std::string(s.substr(0, pos));
}

std::string molecule_to_string_impl(const Molecule& mol, bool full) {
    std::vector<const Component*> sorted_components;
    sorted_components.reserve(mol.components.size());
    for (const auto& comp : mol.components) {
        sorted_components.push_back(&comp);
    }
    std::stable_sort(sorted_components.begin(), sorted_components.end(),
                     [](const Component* a, const Component* b) {
                         return a->name < b->name;
                     });

    std::vector<const Component*> interesting;
    interesting.reserve(sorted_components.size());
    if (full) {
        interesting = sorted_components;
    } else {
        for (const Component* comp : sorted_components) {
            if (!comp->bonds.empty() || !comp->active_state.empty()) {
                interesting.push_back(comp);
            }
        }
    }

    std::string result = mol.name;
    if (!interesting.empty()) {
        result.push_back('(');
        for (std::size_t i = 0; i < interesting.size(); ++i) {
            if (i > 0) {
                result.push_back(',');
            }
            result.append(interesting[i]->to_string());
        }
        result.push_back(')');
    } else if (full && !sorted_components.empty()) {
        result.push_back('(');
        for (std::size_t i = 0; i < sorted_components.size(); ++i) {
            if (i > 0) {
                result.push_back(',');
            }
            result.append(sorted_components[i]->to_string());
        }
        result.push_back(')');
    }
    if (!mol.compartment.empty()) {
        result.push_back('@');
        result.append(mol.compartment);
    }
    return result;
}

std::string molecule_str2_impl(const Molecule& mol) {
    std::vector<const Component*> sorted_components;
    sorted_components.reserve(mol.components.size());
    for (const auto& comp : mol.components) {
        sorted_components.push_back(&comp);
    }
    std::stable_sort(sorted_components.begin(), sorted_components.end(),
                     [](const Component* a, const Component* b) {
                         return a->name < b->name;
                     });

    std::string result = replace_dash_with_underscore(mol.name);
    if (!result.empty() && std::isdigit(static_cast<unsigned char>(result.front()))) {
        result.insert(0, "m__");
    }
    if (!sorted_components.empty()) {
        result.push_back('(');
        for (std::size_t i = 0; i < sorted_components.size(); ++i) {
            if (i > 0) {
                result.push_back(',');
            }
            result.append(sorted_components[i]->str2());
        }
        result.push_back(')');
    }
    return result;
}

struct MoleculeSortKey {
    int neg_component_count = 0;
    int min_bond = 999;
    int neg_bonded_component_count = 0;
    int neg_active_non_zero_count = 0;
    std::size_t mol_str_len = 0;
    std::string mol_str;

    bool operator<(const MoleculeSortKey& other) const noexcept {
        if (neg_component_count != other.neg_component_count) {
            return neg_component_count < other.neg_component_count;
        }
        if (min_bond != other.min_bond) {
            return min_bond < other.min_bond;
        }
        if (neg_bonded_component_count != other.neg_bonded_component_count) {
            return neg_bonded_component_count < other.neg_bonded_component_count;
        }
        if (neg_active_non_zero_count != other.neg_active_non_zero_count) {
            return neg_active_non_zero_count < other.neg_active_non_zero_count;
        }
        if (mol_str_len != other.mol_str_len) {
            return mol_str_len < other.mol_str_len;
        }
        return mol_str < other.mol_str;
    }
};

MoleculeSortKey make_molecule_sort_key(const Molecule& molecule) {
    MoleculeSortKey key;
    key.neg_component_count = -static_cast<int>(molecule.components.size());

    auto bonds = molecule.get_bond_numbers();
    if (!bonds.empty()) {
        key.min_bond = *std::min_element(bonds.begin(), bonds.end());
    }

    int bonded_components = 0;
    int active_non_zero = 0;
    for (const auto& comp : molecule.components) {
        if (!comp.bonds.empty()) {
            ++bonded_components;
        }
        if (!comp.active_state.empty() && comp.active_state != "0") {
            ++active_non_zero;
        }
    }
    key.neg_bonded_component_count = -bonded_components;
    key.neg_active_non_zero_count = -active_non_zero;
    key.mol_str = molecule_to_string_impl(molecule, false);
    key.mol_str_len = key.mol_str.size();
    return key;
}

} // namespace

std::optional<int> parse_bond_number(std::string_view value) noexcept {
    if (value == "+" || value == "?") {
        return std::nullopt;
    }
    std::string_view trimmed = trim_sv(value);
    if (trimmed.empty()) {
        return std::nullopt;
    }
    int parsed = 0;
    const char* begin = trimmed.data();
    const char* end = trimmed.data() + trimmed.size();
    auto [ptr, ec] = std::from_chars(begin, end, parsed);
    if (ec != std::errc{} || ptr != end) {
        return std::nullopt;
    }
    return parsed;
}

// ============================================================================
// Component
// ============================================================================

Component::Component(std::string name_in,
                     std::string idx_in,
                     std::vector<std::string> bonds_in,
                     std::vector<std::string> states_in)
    : name(std::move(name_in))
    , idx(idx_in.empty() ? name : std::move(idx_in))
    , states(std::move(states_in))
    , bonds(std::move(bonds_in)) {}

Component Component::copy() const {
    return *this;
}

void Component::add_state(std::string_view state, bool update) {
    if (!contains_str(states, state)) {
        states.emplace_back(state);
    }
    if (update) {
        set_active_state(state);
    }
    if (!contains_str(states, "0")) {
        states.emplace_back("0");
    }
}

void Component::add_states(const std::vector<std::string>& states_in, bool update) {
    for (const auto& state : states_in) {
        if (!contains_str(states, state)) {
            add_state(state, update);
        }
    }
}

void Component::add_bond(std::string_view bond) {
    if (!contains_str(bonds, bond)) {
        bonds.emplace_back(bond);
    }
}

void Component::add_bond(int bond) {
    add_bond(std::to_string(bond));
}

bool Component::set_active_state(std::string_view state) {
    if (!state.empty()) {
        if (!contains_str(states, state)) {
            states.emplace_back(state);
        }
        active_state.assign(state);
    } else {
        active_state.clear();
    }
    return true;
}

bool Component::has_wildcard_bonds() const noexcept {
    return contains_str(bonds, "+") || contains_str(bonds, "?");
}

void Component::reset() {
    bonds.clear();
    if (contains_str(states, "0")) {
        active_state = "0";
    }
}

std::string Component::get_rule_str() const {
    std::string result = name;
    if (!bonds.empty()) {
        result.push_back('!');
        result.append(join_sv(bonds, "!"));
    }
    if (!active_state.empty()) {
        result.push_back('~');
        result.append(active_state);
    }
    return result;
}

std::string Component::get_total_str() const {
    return name + "~" + join_sv(states, "~");
}

std::string Component::str2() const {
    std::string result = name;
    if (!bonds.empty()) {
        result.push_back('!');
        result.append(join_sv(bonds, "!"));
    }
    if (!states.empty()) {
        result.push_back('~');
        result.append(join_sv(states, "~"));
    }
    if (!result.empty() && std::isdigit(static_cast<unsigned char>(result.front()))) {
        result.insert(result.begin(), '_');
    }
    return result;
}

// ============================================================================
// Molecule
// ============================================================================

Molecule::Molecule(std::string name_in, std::string idx_in)
    : name(std::move(name_in))
    , idx(idx_in.empty() ? name : std::move(idx_in)) {}

Molecule Molecule::copy() const {
    return *this;
}

void Molecule::add_component(Component component, bool overlap) {
    if (!overlap) {
        components.push_back(std::move(component));
    } else {
        Component* existing = get_component(component.name);
        if (existing == nullptr) {
            components.push_back(std::move(component));
        } else {
            existing->add_states(component.states);
        }
    }
    std::stable_sort(components.begin(), components.end(),
                     [](const Component& a, const Component& b) {
                         return a.name < b.name;
                     });
}

void Molecule::set_compartment(std::string_view comp) {
    compartment.assign(comp);
}

Component* Molecule::get_component_by_id(std::string_view component_idx) {
    for (auto& comp : components) {
        if (comp.idx == component_idx) {
            return &comp;
        }
    }
    return nullptr;
}

const Component* Molecule::get_component_by_id(std::string_view component_idx) const {
    for (const auto& comp : components) {
        if (comp.idx == component_idx) {
            return &comp;
        }
    }
    return nullptr;
}

std::vector<int> Molecule::get_bond_numbers() const {
    std::vector<int> out;
    for (const auto& comp : components) {
        for (const auto& bond : comp.bonds) {
            if (auto num = parse_bond_number(bond)) {
                out.push_back(*num);
            }
        }
    }
    return out;
}

Component* Molecule::get_component(std::string_view component_name) {
    for (auto& comp : components) {
        if (comp.name == component_name) {
            return &comp;
        }
    }
    return nullptr;
}

const Component* Molecule::get_component(std::string_view component_name) const {
    for (const auto& comp : components) {
        if (comp.name == component_name) {
            return &comp;
        }
    }
    return nullptr;
}

void Molecule::remove_component(std::string_view component_name) {
    components.erase(
        std::remove_if(components.begin(), components.end(),
                       [component_name](const Component& c) {
                           return c.name == component_name;
                       }),
        components.end());
}

void Molecule::remove_components(const std::vector<Component>& to_remove) {
    for (const auto& elem : to_remove) {
        auto it = std::find(components.begin(), components.end(), elem);
        if (it != components.end()) {
            components.erase(it);
        }
    }
}

void Molecule::add_bond(std::string_view component_name, int bond_name) {
    auto existing_numbers = get_bond_numbers();
    while (std::find(existing_numbers.begin(), existing_numbers.end(), bond_name) !=
           existing_numbers.end()) {
        ++bond_name;
    }
    if (Component* comp = get_component(component_name)) {
        comp->add_bond(bond_name);
    }
}

std::vector<Component> Molecule::get_component_with_bonds() const {
    std::vector<Component> out;
    for (const auto& comp : components) {
        if (!comp.bonds.empty()) {
            out.push_back(comp);
        }
    }
    return out;
}

bool Molecule::contains(std::string_view component_name) const {
    return get_component(component_name) != nullptr;
}

bool Molecule::has_wildcard_bonds() const {
    for (const auto& comp : components) {
        if (comp.has_wildcard_bonds()) {
            return true;
        }
    }
    return false;
}

void Molecule::extend(const Molecule& molecule) {
    std::unordered_map<std::string, std::size_t> comp_index;
    comp_index.reserve(components.size());
    for (std::size_t i = 0; i < components.size(); ++i) {
        comp_index[components[i].name] = i;
    }
    for (const auto& incoming : molecule.components) {
        auto it = comp_index.find(incoming.name);
        if (it == comp_index.end()) {
            components.push_back(incoming.copy());
            comp_index[incoming.name] = components.size() - 1;
        } else {
            Component& existing = components[it->second];
            for (const auto& bond : incoming.bonds) {
                existing.add_bond(bond);
            }
            existing.add_states(incoming.states);
        }
    }
    std::stable_sort(components.begin(), components.end(),
                     [](const Component& a, const Component& b) {
                         return a.name < b.name;
                     });
}

void Molecule::update(const Molecule& molecule) {
    std::unordered_set<std::string> names;
    names.reserve(components.size());
    for (const auto& comp : components) {
        names.insert(comp.name);
    }
    for (const auto& incoming : molecule.components) {
        if (names.insert(incoming.name).second) {
            components.push_back(incoming.copy());
        }
    }
    std::stable_sort(components.begin(), components.end(),
                     [](const Component& a, const Component& b) {
                         return a.name < b.name;
                     });
}

void Molecule::reset() {
    for (auto& comp : components) {
        comp.reset();
    }
}

int Molecule::distance(const Molecule& other) const {
    int dist = (name != other.name) ? 10000 : 0;
    const std::size_t max_len = std::max(components.size(), other.components.size());
    for (std::size_t i = 0; i < max_len; ++i) {
        if (i >= components.size() || i >= other.components.size()) {
            ++dist;
            continue;
        }
        const Component& left = components[i];
        const Component& right = other.components[i];
        if (left.bonds != right.bonds) {
            ++dist;
        }
        if (left.active_state != right.active_state) {
            ++dist;
        }
    }
    return dist;
}

void Molecule::compare(Molecule& other) {
    std::stable_sort(components.begin(), components.end(),
                     [](const Component& a, const Component& b) {
                         return a.name < b.name;
                     });
    std::stable_sort(other.components.begin(), other.components.end(),
                     [](const Component& a, const Component& b) {
                         return a.name < b.name;
                     });
    const std::size_t n = std::min(components.size(), other.components.size());
    for (std::size_t i = 0; i < n; ++i) {
        if (components[i].active_state != other.components[i].active_state) {
            components[i].active_state.clear();
        }
    }
}

std::string Molecule::to_string(bool full) {
    std::stable_sort(components.begin(), components.end(),
                     [](const Component& a, const Component& b) {
                         return a.name < b.name;
                     });
    return molecule_to_string_impl(*this, full);
}

std::string Molecule::to_string(bool full) const {
    return molecule_to_string_impl(*this, full);
}

std::string Molecule::str2() {
    std::stable_sort(components.begin(), components.end(),
                     [](const Component& a, const Component& b) {
                         return a.name < b.name;
                     });
    return molecule_str2_impl(*this);
}

std::string Molecule::str2() const {
    return molecule_str2_impl(*this);
}

std::string Molecule::str3() const {
    if (!components.empty()) {
        return name + "(" + components.front().name + ")";
    }
    return name + "()";
}

// ============================================================================
// Species
// ============================================================================

std::vector<int> Species::get_bond_numbers() const {
    std::vector<int> out;
    out.push_back(0);
    for (const auto& mol : molecules) {
        auto mol_bonds = mol.get_bond_numbers();
        out.insert(out.end(), mol_bonds.begin(), mol_bonds.end());
    }
    return out;
}

Species Species::copy() const {
    return *this;
}

Molecule* Species::get_molecule_by_id(std::string_view mol_idx) {
    for (auto& mol : molecules) {
        if (mol.idx == mol_idx) {
            return &mol;
        }
    }
    return nullptr;
}

const Molecule* Species::get_molecule_by_id(std::string_view mol_idx) const {
    for (const auto& mol : molecules) {
        if (mol.idx == mol_idx) {
            return &mol;
        }
    }
    return nullptr;
}

void Species::add_molecule(Molecule molecule, bool concatenate, int iteration) {
    if (!concatenate) {
        molecules.push_back(std::move(molecule));
        return;
    }
    int count = 0;
    for (auto& existing : molecules) {
        if (existing.name == molecule.name) {
            ++count;
            if (count == iteration) {
                existing.extend(molecule);
                return;
            }
        }
    }
    molecules.push_back(std::move(molecule));
}

void Species::add_compartment(std::string_view tags) {
    for (auto& mol : molecules) {
        if (mol.compartment.empty()) {
            mol.set_compartment(tags);
        }
    }
}

void Species::delete_molecule(std::string_view molecule_name) {
    auto dead_it = std::find_if(molecules.begin(), molecules.end(),
                                [molecule_name](const Molecule& m) {
                                    return m.name == molecule_name;
                                });
    if (dead_it == molecules.end()) {
        return;
    }
    auto removed_vec = dead_it->get_bond_numbers();
    std::unordered_set<int> removed(removed_vec.begin(), removed_vec.end());
    molecules.erase(dead_it);

    for (auto& mol : molecules) {
        for (auto& comp : mol.components) {
            comp.bonds.erase(
                std::remove_if(comp.bonds.begin(), comp.bonds.end(),
                               [&removed](const std::string& bond) {
                                   auto num = parse_bond_number(bond);
                                   return num.has_value() && removed.count(*num) > 0;
                               }),
                comp.bonds.end());
        }
    }
}

Molecule* Species::get_molecule(std::string_view molecule_name) {
    for (auto& mol : molecules) {
        if (mol.name == molecule_name) {
            return &mol;
        }
    }
    return nullptr;
}

const Molecule* Species::get_molecule(std::string_view molecule_name) const {
    for (const auto& mol : molecules) {
        if (mol.name == molecule_name) {
            return &mol;
        }
    }
    return nullptr;
}

std::vector<std::string> Species::get_molecule_names() const {
    std::vector<std::string> names;
    names.reserve(molecules.size());
    for (const auto& mol : molecules) {
        names.push_back(mol.name);
    }
    return names;
}

bool Species::contains(std::string_view molecule_name) const {
    for (const auto& mol : molecules) {
        if (mol.name == molecule_name) {
            return true;
        }
    }
    return false;
}

bool Species::has_wildcard_bonds() const {
    for (const auto& mol : molecules) {
        if (mol.has_wildcard_bonds()) {
            return true;
        }
    }
    return false;
}

AtomicPatternResult Species::extract_atomic_patterns(std::string_view action,
                                                     std::string_view site1,
                                                     std::string_view site2,
                                                     bool differentiate_dimers) {
    AtomicPatternResult out;
    OrderedMap<std::string, std::shared_ptr<Species>> bonded_patterns;
    std::vector<std::shared_ptr<Species>> reaction_center_refs;
    std::vector<std::shared_ptr<Species>> context_refs;

    std::unordered_map<std::string, int> name_counter;
    for (const auto& mol : molecules) {
        name_counter[mol.name] += 1;
    }
    auto name_counter_copy = name_counter;
    sort();

    for (const auto& molecule : molecules) {
        int molecule_counter = name_counter[molecule.name] - name_counter_copy[molecule.name];
        name_counter_copy[molecule.name] -= 1;
        std::string mol_name = differentiate_dimers
            ? (molecule.name + "%" + std::to_string(molecule_counter))
            : molecule.name;

        for (const auto& component : molecule.components) {
            if (!component.active_state.empty()) {
                auto sp = std::make_shared<Species>();
                sp->bonds = bonds;
                Molecule mol_struct(mol_name, molecule.idx);
                Component comp_struct(component.name, component.idx);
                comp_struct.add_state(component.active_state);
                comp_struct.active_state = component.active_state;
                mol_struct.add_component(std::move(comp_struct));
                sp->add_molecule(std::move(mol_struct));

                const bool is_center =
                    (component.idx == site1 || component.idx == site2) &&
                    action == "StateChange";
                if (is_center) {
                    reaction_center_refs.push_back(sp);
                } else {
                    context_refs.push_back(sp);
                }
                std::string key = sp->to_string();
                out.atomic_patterns.insert_or_assign(std::move(key), *sp);
            }

            auto sp = std::make_shared<Species>();
            sp->bonds = bonds;
            Molecule mol_struct(mol_name, molecule.idx);
            Component comp_struct(component.name, component.idx);
            const std::string comp_idx = comp_struct.idx;

            if (component.bonds.empty()) {
                mol_struct.add_component(std::move(comp_struct));
                sp->add_molecule(std::move(mol_struct));
                std::string key = sp->to_string();
                out.atomic_patterns.insert_or_assign(std::move(key), *sp);
            } else {
                const std::string& bond_key = component.bonds.front();
                comp_struct.add_bond(bond_key == "+" ? std::string_view("+") : std::string_view("1"));
                mol_struct.add_component(std::move(comp_struct));
                sp->add_molecule(mol_struct);
                if (!bonded_patterns.contains(bond_key)) {
                    bonded_patterns.insert_or_assign(bond_key, sp);
                } else if (bond_key != "+" || bonded_patterns.at(bond_key)->molecules.empty()) {
                    bonded_patterns.at(bond_key)->add_molecule(std::move(mol_struct));
                }
            }

            if ((comp_idx == site1 || comp_idx == site2) && action != "StateChange") {
                reaction_center_refs.push_back(sp);
            } else if (!component.bonds.empty() || component.active_state.empty()) {
                context_refs.push_back(sp);
            }
        }
    }

    for (const auto& kv : bonded_patterns) {
        std::string key = kv.second->to_string();
        out.atomic_patterns.insert_or_assign(std::move(key), *kv.second);
    }

    for (const auto& ref : reaction_center_refs) {
        std::string key = ref->to_string();
        if (out.atomic_patterns.contains(key)) {
            out.reaction_center.push_back(std::move(key));
        }
    }
    for (const auto& ref : context_refs) {
        std::string key = ref->to_string();
        if (out.atomic_patterns.contains(key)) {
            out.context.push_back(std::move(key));
        }
    }
    return out;
}

OrderedMap<std::string, OrderedMap<std::string, std::vector<std::pair<std::string, std::string>>>>
Species::list_of_bonds(const OrderedMap<std::string, std::string>& name_dict) const {
    OrderedMap<std::string, OrderedMap<std::string, std::vector<std::pair<std::string, std::string>>>> result;
    auto lookup = [&name_dict](const std::string& key) -> std::string {
        auto it = name_dict.find(key);
        return it != name_dict.end() ? it->second : key;
    };
    for (const auto& [first, second] : bonds) {
        std::string molecule1 = strip_trailing_c_suffix(first);
        std::string molecule2 = strip_trailing_c_suffix(second);
        std::string molecule1_name = lookup(molecule1);
        std::string molecule2_name = lookup(molecule2);
        std::string first_name = lookup(first);
        std::string second_name = lookup(second);
        result[molecule1_name][first_name] = {{molecule2_name, second_name}};
        result[molecule2_name][second_name] = {{molecule1_name, first_name}};
    }
    return result;
}

void Species::extend(const Species& species, bool update) {
    if (molecules.size() == species.molecules.size()) {
        std::vector<Molecule*> left;
        left.reserve(molecules.size());
        for (auto& mol : molecules) {
            left.push_back(&mol);
        }
        std::vector<const Molecule*> right;
        right.reserve(species.molecules.size());
        for (const auto& mol : species.molecules) {
            right.push_back(&mol);
        }

        std::stable_sort(left.begin(), left.end(), [](const Molecule* a, const Molecule* b) {
            if (a->components.size() != b->components.size()) {
                return a->components.size() < b->components.size();
            }
            return a->name < b->name;
        });
        std::stable_sort(right.begin(), right.end(), [](const Molecule* a, const Molecule* b) {
            if (a->components.size() != b->components.size()) {
                return a->components.size() < b->components.size();
            }
            return a->name < b->name;
        });

        for (std::size_t i = 0; i < left.size(); ++i) {
            Molecule* current = left[i];
            const Molecule* incoming = right[i];

            std::unordered_map<std::string, int> incoming_counts;
            for (const auto& comp : incoming->components) {
                incoming_counts[comp.name] += 1;
            }
            std::unordered_map<std::string, int> current_counts;
            std::unordered_map<std::string, Component*> existing;
            for (auto& comp : current->components) {
                current_counts[comp.name] += 1;
                existing.try_emplace(comp.name, &comp);
            }
            for (const auto& comp : incoming->components) {
                if (current_counts[comp.name] < incoming_counts[comp.name]) {
                    current->components.push_back(comp.copy());
                    current_counts[comp.name] += 1;
                    // Refresh pointers in `existing` only if missing (vector may reallocate)
                    existing.clear();
                    for (auto& c : current->components) {
                        existing.try_emplace(c.name, &c);
                    }
                } else {
                    auto it = existing.find(comp.name);
                    if (it != existing.end() && it->second != nullptr) {
                        it->second->add_states(comp.states, update);
                    }
                }
            }
        }
        return;
    }

    for (const auto& incoming : species.molecules) {
        std::vector<Molecule*> candidates;
        for (auto& mol : molecules) {
            if (mol.name == incoming.name) {
                candidates.push_back(&mol);
            }
        }
        if (candidates.empty()) {
            add_molecule(incoming.copy());
            continue;
        }
        std::vector<std::string> incoming_bonds;
        for (const auto& comp : incoming.components) {
            for (const auto& bond : comp.bonds) {
                incoming_bonds.push_back(bond);
            }
        }
        Molecule* target = candidates.front();
        double best_score = -1.0;
        for (Molecule* cand : candidates) {
            std::vector<std::string> cand_bonds;
            for (const auto& comp : cand->components) {
                for (const auto& bond : comp.bonds) {
                    cand_bonds.push_back(bond);
                }
            }
            double score = sequence_match_ratio(cand_bonds, incoming_bonds);
            if (score > best_score) {
                best_score = score;
                target = cand;
            }
        }
        for (const auto& comp : incoming.components) {
            Component* existing = target->get_component(comp.name);
            if (existing == nullptr) {
                target->add_component(comp.copy(), update);
            } else {
                existing->add_states(comp.states, update);
            }
        }
    }
}

double Species::sequence_match_ratio(const std::vector<std::string>& left,
                                     const std::vector<std::string>& right) {
    if (left.empty() && right.empty()) {
        return 1.0;
    }
    if (left.empty() || right.empty()) {
        return 0.0;
    }
    std::unordered_set<std::string> right_set(right.begin(), right.end());
    std::size_t matches = 0;
    for (const auto& item : left) {
        if (right_set.count(item) > 0) {
            ++matches;
        }
    }
    return (2.0 * static_cast<double>(matches)) /
           static_cast<double>(left.size() + right.size());
}

void Species::update_bonds(const std::vector<int>& bond_nums) {
    int max_bond = 0;
    if (!bond_nums.empty()) {
        max_bond = *std::max_element(bond_nums.begin(), bond_nums.end());
    }
    const int offset = max_bond + 1;
    for (auto& mol : molecules) {
        for (auto& comp : mol.components) {
            for (auto& bond : comp.bonds) {
                if (bond == "+" || bond == "?") {
                    continue;
                }
                if (auto num = parse_bond_number(bond)) {
                    bond = std::to_string(*num + offset);
                }
            }
        }
    }
}

void Species::delete_bond(const std::vector<std::string>& molecule_pair) {
    for (auto& mol : molecules) {
        if (!contains_str(molecule_pair, mol.name)) {
            continue;
        }
        std::vector<std::string> partners = molecule_pair;
        auto it = std::find(partners.begin(), partners.end(), mol.name);
        if (it != partners.end()) {
            partners.erase(it);
        }
        std::unordered_set<std::string> partner_names;
        partner_names.reserve(partners.size());
        for (const auto& p : partners) {
            partner_names.insert(ascii_lower(p));
        }
        for (auto& comp : mol.components) {
            if (partner_names.count(ascii_lower(comp.name)) > 0) {
                comp.bonds.clear();
            }
        }
    }
}

void Species::append(const Species& species) {
    Species incoming = species.copy();
    incoming.update_bonds(get_bond_numbers());
    for (auto& mol : incoming.molecules) {
        molecules.push_back(std::move(mol));
    }
}

void Species::sort() {
    std::vector<std::pair<MoleculeSortKey, Molecule>> keyed;
    keyed.reserve(molecules.size());
    for (auto& mol : molecules) {
        MoleculeSortKey key = make_molecule_sort_key(mol);
        keyed.emplace_back(std::move(key), std::move(mol));
    }
    std::stable_sort(keyed.begin(), keyed.end(),
                     [](const auto& a, const auto& b) {
                         return a.first < b.first;
                     });
    molecules.clear();
    for (auto& kv : keyed) {
        molecules.push_back(std::move(kv.second));
    }
}

void Species::renumber_bonds() {
    std::unordered_map<std::string, int> mapping;
    int next_bond = 1;
    for (auto& mol : molecules) {
        for (auto& comp : mol.components) {
            for (auto& bond : comp.bonds) {
                if (bond == "+" || bond == "?") {
                    continue;
                }
                auto [it, inserted] = mapping.emplace(bond, next_bond);
                if (inserted) {
                    ++next_bond;
                }
                bond = std::to_string(it->second);
            }
        }
    }
}

std::string Species::to_string(bool full) {
    sort();
    std::string out;
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (i > 0) {
            out.push_back('.');
        }
        out.append(replace_dash_with_underscore(molecules[i].to_string(full)));
    }
    return out;
}

std::string Species::to_string(bool full) const {
    std::vector<std::pair<MoleculeSortKey, const Molecule*>> keyed;
    keyed.reserve(molecules.size());
    for (const auto& mol : molecules) {
        keyed.emplace_back(make_molecule_sort_key(mol), &mol);
    }
    std::stable_sort(keyed.begin(), keyed.end(),
                     [](const auto& a, const auto& b) {
                         return a.first < b.first;
                     });
    std::string out;
    for (std::size_t i = 0; i < keyed.size(); ++i) {
        if (i > 0) {
            out.push_back('.');
        }
        out.append(replace_dash_with_underscore(keyed[i].second->to_string(full)));
    }
    return out;
}

std::string Species::str2() {
    sort();
    std::string out;
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (i > 0) {
            out.push_back('.');
        }
        out.append(replace_dash_with_underscore(molecules[i].str2()));
    }
    return out;
}

std::string Species::str2() const {
    std::vector<std::pair<MoleculeSortKey, const Molecule*>> keyed;
    keyed.reserve(molecules.size());
    for (const auto& mol : molecules) {
        keyed.emplace_back(make_molecule_sort_key(mol), &mol);
    }
    std::stable_sort(keyed.begin(), keyed.end(),
                     [](const auto& a, const auto& b) {
                         return a.first < b.first;
                     });
    std::string out;
    for (std::size_t i = 0; i < keyed.size(); ++i) {
        if (i > 0) {
            out.push_back('.');
        }
        out.append(replace_dash_with_underscore(keyed[i].second->str2()));
    }
    return out;
}

void Species::reset() {
    for (auto& mol : molecules) {
        mol.reset();
    }
}

bool Species::operator==(const Species& other) const {
    return to_string() == other.to_string();
}

// ============================================================================
// Action
// ============================================================================

void Action::set_action(std::string action_in, std::string site1_in, std::string site2_in) {
    action = std::move(action_in);
    site1 = std::move(site1_in);
    site2 = std::move(site2_in);
}

std::string Action::to_string() const {
    return action + ", " + site1 + ", " + site2;
}

// ============================================================================
// Rule
// ============================================================================

void Rule::add_reactant(Species reactant) {
    reactants.push_back(std::move(reactant));
}

void Rule::add_product(Species product) {
    products.push_back(std::move(product));
}

void Rule::add_reactant_list(const std::vector<Species>& reactant_list) {
    reactants.insert(reactants.end(), reactant_list.begin(), reactant_list.end());
}

void Rule::add_product_list(const std::vector<Species>& product_list) {
    products.insert(products.end(), product_list.begin(), product_list.end());
}

void Rule::add_rate(std::string rate) {
    rates.push_back(std::move(rate));
}

void Rule::add_mapping(std::pair<std::string, std::string> map_pair) {
    mapping.push_back(std::move(map_pair));
}

void Rule::add_mapping_list(const std::vector<std::pair<std::string, std::string>>& mappings) {
    mapping.insert(mapping.end(), mappings.begin(), mappings.end());
}

void Rule::add_action_list(const std::vector<Action>& action_list) {
    actions.insert(actions.end(), action_list.begin(), action_list.end());
}

std::string Rule::to_string() const {
    std::string out;
    if (!label.empty()) {
        out.append(label);
        out.append(": ");
    }
    for (std::size_t i = 0; i < reactants.size(); ++i) {
        if (i > 0) {
            out.append(" + ");
        }
        out.append(reactants[i].to_string());
    }
    out.append(bidirectional ? " <-> " : " -> ");
    for (std::size_t i = 0; i < products.size(); ++i) {
        if (i > 0) {
            out.append(" + ");
        }
        out.append(products[i].to_string());
    }
    out.push_back(' ');
    out.append(join_sv(rates, ","));
    return out;
}

// ============================================================================
// Databases
// ============================================================================

void Databases::add2_label_dictionary(const std::vector<std::string>& key, std::string value) {
    std::vector<std::string> sorted_key = key;
    std::sort(sorted_key.begin(), sorted_key.end());
    label_dictionary.insert_or_assign(join_sv(sorted_key, ","), std::move(value));
}

// ============================================================================
// String Parser
// ============================================================================

std::pair<Species, std::vector<std::string>> read_from_string_with_diagnostics(
    std::string_view pattern_str) {
    Species species;
    std::vector<std::string> unparsed;

    std::string_view working = trim_sv(pattern_str);
    std::string_view species_compartment;
    if (working.size() >= 3 && working.front() == '@') {
        std::size_t sep = working.find("::", 1);
        if (sep != std::string_view::npos && sep > 1) {
            std::string_view candidate = working.substr(1, sep - 1);
            if (candidate.find(':') == std::string_view::npos) {
                species_compartment = candidate;
                working.remove_prefix(sep + 2);
            }
        }
    }

    for (std::string_view raw_mol : split_top_level(working, '.')) {
        std::string_view mol_text = trim_sv(raw_mol);
        if (mol_text.empty()) {
            continue;
        }

        // Match ^([A-Za-z_][A-Za-z0-9_]*)(?:\(([^)]*)\))?(?:@([A-Za-z_][A-Za-z0-9_]*))?$
        std::size_t pos = 0;
        if (pos >= mol_text.size() || !is_ident_start(static_cast<unsigned char>(mol_text[pos]))) {
            unparsed.emplace_back(mol_text);
            continue;
        }
        ++pos;
        while (pos < mol_text.size() && is_ident_char(static_cast<unsigned char>(mol_text[pos]))) {
            ++pos;
        }
        std::string_view mol_name = mol_text.substr(0, pos);

        std::string_view component_text;
        if (pos < mol_text.size() && mol_text[pos] == '(') {
            std::size_t close = mol_text.find(')', pos + 1);
            if (close == std::string_view::npos) {
                unparsed.emplace_back(mol_text);
                continue;
            }
            component_text = mol_text.substr(pos + 1, close - (pos + 1));
            pos = close + 1;
        }

        std::string_view mol_comp;
        if (pos < mol_text.size() && mol_text[pos] == '@') {
            ++pos;
            if (pos >= mol_text.size() || !is_ident_start(static_cast<unsigned char>(mol_text[pos]))) {
                unparsed.emplace_back(mol_text);
                continue;
            }
            std::size_t comp_start = pos;
            ++pos;
            while (pos < mol_text.size() && is_ident_char(static_cast<unsigned char>(mol_text[pos]))) {
                ++pos;
            }
            mol_comp = mol_text.substr(comp_start, pos - comp_start);
        }

        if (pos != mol_text.size()) {
            unparsed.emplace_back(mol_text);
            continue;
        }

        Molecule molecule{std::string(mol_name)};
        molecule.set_compartment(mol_comp.empty() ? species_compartment : mol_comp);

        if (!trim_sv(component_text).empty()) {
            for (std::string_view raw_comp : split_top_level(component_text, ',')) {
                std::string_view comp_def = trim_sv(raw_comp);
                std::vector<std::string_view> tokens;
                std::size_t seg_start = 0;
                for (std::size_t i = 0; i < comp_def.size(); ++i) {
                    if (comp_def[i] == '~' || comp_def[i] == '!') {
                        tokens.push_back(comp_def.substr(seg_start, i - seg_start));
                        tokens.push_back(comp_def.substr(i, 1));
                        seg_start = i + 1;
                    }
                }
                tokens.push_back(comp_def.substr(seg_start));

                if (tokens.empty() || tokens.front().empty()) {
                    continue;
                }
                Component component{std::string(tokens.front())};
                for (std::size_t idx = 1; idx + 1 < tokens.size(); idx += 2) {
                    std::string_view sep = tokens[idx];
                    std::string_view val = tokens[idx + 1];
                    if (sep == "~") {
                        component.add_state(val);
                    } else if (sep == "!") {
                        component.add_bond(val);
                    }
                }
                molecule.add_component(std::move(component));
            }
        }
        species.add_molecule(std::move(molecule));
    }

    return {std::move(species), std::move(unparsed)};
}

Species read_from_string(std::string_view pattern_str) {
    return read_from_string_with_diagnostics(pattern_str).first;
}

} // namespace bng::atomizer
