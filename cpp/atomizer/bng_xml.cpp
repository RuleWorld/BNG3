#include "atomizer/bng_xml.hpp"

#include <cctype>
#include <initializer_list>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "atomizer/xml_dom.hpp"
#include <optional>

namespace bng::atomizer {

namespace {

std::string ascii_lower(std::string_view s) {
    std::string out;
    out.reserve(s.size());
    for (unsigned char c : s) {
        out.push_back(static_cast<char>(std::tolower(c)));
    }
    return out;
}

std::string_view trim_sv(std::string_view s) noexcept {
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) {
        s.remove_prefix(1);
    }
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) {
        s.remove_suffix(1);
    }
    return s;
}

std::string escape_name(std::string_view value) {
    std::string out;
    out.reserve(value.size());
    bool in_ws = false;
    for (unsigned char c : value) {
        if (std::isspace(c)) {
            if (!out.empty() && !in_ws) {
                out.push_back(' ');
                in_ws = true;
            }
        } else {
            out.push_back(static_cast<char>(c));
            in_ws = false;
        }
    }
    if (!out.empty() && out.back() == ' ') {
        out.pop_back();
    }
    return out;
}

std::string join_strings(const std::vector<std::string>& items, std::string_view sep) {
    std::string out;
    for (std::size_t i = 0; i < items.size(); ++i) {
        if (i > 0) {
            out.append(sep);
        }
        out.append(items[i]);
    }
    return out;
}

bool name_matches_ci(std::string_view name, std::initializer_list<std::string_view> wanted) {
    std::string lower = ascii_lower(name);
    for (std::string_view target : wanted) {
        if (lower.size() == target.size()) {
            bool eq = true;
            for (std::size_t i = 0; i < target.size(); ++i) {
                if (lower[i] != static_cast<char>(std::tolower(static_cast<unsigned char>(target[i])))) {
                    eq = false;
                    break;
                }
            }
            if (eq) {
                return true;
            }
        }
    }
    return false;
}

void collect_descendants(const TiXmlElement* elem,
                         std::initializer_list<std::string_view> names,
                         std::vector<const TiXmlElement*>& out) {
    if (elem == nullptr) {
        return;
    }
    if (name_matches_ci(local_name(elem), names)) {
        out.push_back(elem);
    }
    for (const TiXmlElement* child = elem->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        collect_descendants(child, names, out);
    }
}

std::vector<const TiXmlElement*> descendants(const TiXmlElement* elem,
                                             std::initializer_list<std::string_view> names) {
    std::vector<const TiXmlElement*> out;
    collect_descendants(elem, names, out);
    return out;
}

const TiXmlElement* first_descendant(const TiXmlElement* elem,
                                     std::initializer_list<std::string_view> names) {
    if (elem == nullptr) {
        return nullptr;
    }
    if (name_matches_ci(local_name(elem), names)) {
        return elem;
    }
    for (const TiXmlElement* child = elem->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        if (const TiXmlElement* found = first_descendant(child, names)) {
            return found;
        }
    }
    return nullptr;
}

std::string attr_first(const TiXmlElement* elem,
                       std::initializer_list<std::string_view> names,
                       std::string_view default_val = "") {
    if (elem == nullptr) {
        return std::string(default_val);
    }
    for (std::string_view name : names) {
        auto val = attribute_opt(elem, name);
        if (val.has_value() && !val->empty()) {
            return *val;
        }
    }
    return std::string(default_val);
}

std::string trimmed_text(const TiXmlElement* elem) {
    if (elem == nullptr) {
        return {};
    }
    return std::string(trim_sv(text_content(elem)));
}

std::string pattern_to_string(const TiXmlElement* pattern, bool product = false) {
    std::unordered_map<std::string, int> bond_indices;
    int next_bond = 1;
    std::vector<const TiXmlElement*> bonds =
        descendants(first_descendant(pattern, {"ListOfBonds"}), {"Bond"});

    struct BondPair {
        std::string site1;
        std::string site2;
    };
    std::vector<BondPair> bond_pairs;
    bond_pairs.reserve(bonds.size());

    for (const TiXmlElement* bond : bonds) {
        std::string site1 = attr_first(bond, {"site1"});
        std::string site2 = attr_first(bond, {"site2"});
        if (site1.empty() || site2.empty()) {
            continue;
        }
        std::string key = site1 + "__" + site2;
        auto [it, inserted] = bond_indices.emplace(std::move(key), next_bond);
        int index = it->second;
        if (inserted) {
            ++next_bond;
        }
        bond_indices[site2 + "__" + site1] = index;
        bond_pairs.push_back(BondPair{std::move(site1), std::move(site2)});
    }

    std::vector<std::string> molecule_strings;
    for (const TiXmlElement* molecule : descendants(pattern, {"Molecule"})) {
        std::string molecule_name = attr_first(molecule, {"name"});
        std::string compartment = attr_first(molecule, {"compartment"});
        std::vector<std::string> component_strings;

        for (const TiXmlElement* component : descendants(molecule, {"Component"})) {
            std::string component_name = attr_first(component, {"name"});
            std::string component_id = attr_first(component, {"id"});
            std::string state = attr_first(component, {"state"});
            std::string value = component_name + (state.empty() ? "" : ("~" + state));

            std::optional<int> bond_index;
            if (!component_id.empty()) {
                for (const auto& bp : bond_pairs) {
                    if (component_id != bp.site1 && component_id != bp.site2) {
                        continue;
                    }
                    const std::string& partner =
                        (bp.site1 == component_id) ? bp.site2 : bp.site1;
                    auto it1 = bond_indices.find(component_id + "__" + partner);
                    if (it1 != bond_indices.end()) {
                        bond_index = it1->second;
                        break;
                    }
                    auto it2 = bond_indices.find(partner + "__" + component_id);
                    if (it2 != bond_indices.end()) {
                        bond_index = it2->second;
                        break;
                    }
                }
            }

            if (bond_index.has_value()) {
                value += "!" + std::to_string(*bond_index);
            } else {
                std::string number_of_bonds = attr_first(component, {"numberOfBonds"});
                std::string direct_bond = attr_first(component, {"bond"});
                if (number_of_bonds.find('+') != std::string::npos ||
                    direct_bond.find('+') != std::string::npos) {
                    value += "!+";
                } else if (number_of_bonds.find('?') != std::string::npos ||
                           direct_bond.find('?') != std::string::npos) {
                    value += "!?";
                } else if (!direct_bond.empty() && direct_bond != "0") {
                    value += "!" + direct_bond;
                }
            }
            if (!component_name.empty()) {
                component_strings.push_back(std::move(value));
            }
        }

        std::string base = component_strings.empty()
            ? (molecule_name + "()")
            : (molecule_name + "(" + join_strings(component_strings, ",") + ")");
        molecule_strings.push_back(compartment.empty() ? std::move(base)
                                                       : (base + "@" + compartment));
    }

    return join_strings(molecule_strings, product ? "." : " + ");
}

std::string reaction_rate(const TiXmlElement* reaction_rule,
                          const std::unordered_set<std::string>& parameter_names,
                          std::vector<BngXmlMessage>& messages) {
    const TiXmlElement* rate_law = first_descendant(reaction_rule, {"RateLaw"});
    if (rate_law == nullptr) {
        return {};
    }

    std::string rate_type = attr_first(rate_law, {"type"});
    std::string rate_type_lower = ascii_lower(rate_type);
    std::vector<const TiXmlElement*> rate_constants =
        descendants(rate_law, {"RateConstant"});

    if (rate_type_lower == "ele") {
        if (rate_constants.empty()) {
            return {};
        }
        return attr_first(rate_constants[0], {"value"}, trimmed_text(rate_constants[0]));
    }
    if (rate_type_lower == "function") {
        return attr_first(rate_law, {"name"});
    }
    if (rate_type == "MM" || rate_type == "Sat" ||
        rate_type == "Hill" || rate_type == "Arrhenius") {
        std::vector<std::string> arguments;
        arguments.reserve(rate_constants.size());
        for (const TiXmlElement* item : rate_constants) {
            std::string val = attr_first(item, {"value"}, trimmed_text(item));
            arguments.push_back(val.empty() ? "0" : std::move(val));
        }
        if ((rate_type == "MM" || rate_type == "Sat") && arguments.size() >= 2) {
            const TiXmlElement* reactant_list =
                first_descendant(reaction_rule, {"ListOfReactantPatterns"});
            std::string compartment;
            for (const TiXmlElement* reactant_molecule :
                 descendants(reactant_list, {"Molecule"})) {
                compartment = attr_first(reactant_molecule, {"compartment"});
                if (!compartment.empty()) {
                    break;
                }
            }
            if (!compartment.empty()) {
                std::string scale = compartment;
                if (parameter_names.count("NA") > 0) {
                    scale += " * NA";
                }
                arguments[1] = "(" + arguments[1] + " * " + scale + ")";
                messages.push_back(BngXmlMessage{
                    "INFO",
                    "BNGXML002",
                    "Scaled " + rate_type + " constant for " + compartment + ": " +
                        arguments[1],
                });
            }
        }
        return rate_type + "(" + join_strings(arguments, ",") + ")";
    }

    if (rate_constants.empty()) {
        return {};
    }
    return attr_first(rate_constants[0], {"value"}, trimmed_text(rate_constants[0]));
}

} // namespace

BngXmlConversionResult convert_bng_xml_to_bngl_with_diagnostics(std::string_view xml) {
    XmlDocument doc;
    std::string error;
    if (!doc.parse(xml, error)) {
        throw std::runtime_error(error.empty() ? "Failed to parse BNG-XML" : error);
    }

    const TiXmlElement* root = doc.root();
    const TiXmlElement* model = first_descendant(root, {"model"});
    if (model == nullptr) {
        throw std::invalid_argument("No <model> element found in SBML");
    }

    BngXmlConversionResult result;
    std::vector<std::string> lines;

    std::vector<const TiXmlElement*> parameters =
        descendants(first_descendant(model, {"ListOfParameters"}), {"Parameter"});
    std::unordered_set<std::string> parameter_names;
    for (const TiXmlElement* item : parameters) {
        parameter_names.insert(attr_first(item, {"id", "name"}));
    }
    if (!parameters.empty()) {
        lines.emplace_back("begin parameters");
        for (const TiXmlElement* parameter : parameters) {
            std::string identifier = attr_first(parameter, {"id", "name"}, "p");
            std::string value = attr_first(parameter, {"expr", "value"}, "");
            lines.emplace_back("    " + identifier + " " + value);
        }
        lines.emplace_back("end parameters");
        lines.emplace_back("");
    }

    std::vector<const TiXmlElement*> compartments =
        descendants(first_descendant(model, {"ListOfCompartments"}),
                    {"Compartment", "compartment"});
    if (!compartments.empty()) {
        lines.emplace_back("begin compartments");
        for (const TiXmlElement* compartment : compartments) {
            std::string identifier = attr_first(compartment, {"id", "name"}, "c");
            std::string size = attr_first(compartment, {"size"}, "1");
            lines.emplace_back("    " + identifier + " " + size);
        }
        lines.emplace_back("end compartments");
        lines.emplace_back("");
    }

    std::vector<const TiXmlElement*> molecule_types =
        descendants(first_descendant(model, {"ListOfMoleculeTypes"}), {"MoleculeType"});
    if (!molecule_types.empty()) {
        lines.emplace_back("begin molecule types");
        for (const TiXmlElement* molecule_type : molecule_types) {
            std::string identifier = attr_first(molecule_type, {"id"}, "M");
            std::vector<std::string> component_strings;
            for (const TiXmlElement* component :
                 descendants(molecule_type, {"ComponentType"})) {
                std::string name = attr_first(component, {"id", "name"}, "c");
                std::vector<std::string> states;
                for (const TiXmlElement* state :
                     descendants(component, {"AllowedState"})) {
                    std::string s = attr_first(state, {"id"}, trimmed_text(state));
                    if (!s.empty()) {
                        states.push_back(std::move(s));
                    }
                }
                if (!states.empty()) {
                    component_strings.emplace_back(name + "~" + join_strings(states, "~"));
                } else {
                    component_strings.push_back(std::move(name));
                }
            }
            lines.emplace_back("    " + identifier + "(" +
                               join_strings(component_strings, ",") + ")");
        }
        lines.emplace_back("end molecule types");
        lines.emplace_back("");
    }

    std::vector<const TiXmlElement*> species =
        descendants(first_descendant(model, {"ListOfSpecies"}), {"Species"});
    if (!species.empty()) {
        lines.emplace_back("begin seed species");
        for (const TiXmlElement* item : species) {
            std::string name = attr_first(item, {"name", "id"});
            std::string compartment = attr_first(item, {"compartment"});
            std::string concentration = attr_first(
                item, {"concentration", "initialConcentration", "initialAmount"}, "0");
            std::string full_name =
                compartment.empty() ? name : (name + "@" + compartment);
            lines.emplace_back("    " + escape_name(full_name) + "   " + concentration);
        }
        lines.emplace_back("end seed species");
        lines.emplace_back("");
    }

    std::vector<const TiXmlElement*> observables =
        descendants(first_descendant(model, {"ListOfObservables"}), {"Observable"});
    if (!observables.empty()) {
        lines.emplace_back("begin observables");
        for (const TiXmlElement* observable : observables) {
            std::string observable_type = attr_first(observable, {"type"}, "Molecules");
            std::string name = attr_first(observable, {"name", "id"}, "obs");
            const TiXmlElement* pattern = first_descendant(observable, {"Pattern"});
            std::string pattern_string =
                (pattern != nullptr) ? pattern_to_string(pattern) : "";
            lines.emplace_back("    " + observable_type + "    " + name + "    " +
                               pattern_string);
        }
        lines.emplace_back("end observables");
        lines.emplace_back("");
    }

    std::vector<const TiXmlElement*> functions =
        descendants(first_descendant(model, {"ListOfFunctions"}), {"Function"});
    if (!functions.empty()) {
        lines.emplace_back("begin functions");
        for (const TiXmlElement* function : functions) {
            std::string name = attr_first(function, {"id", "name"}, "f");
            const TiXmlElement* expression = first_descendant(function, {"Expression"});
            if (expression == nullptr) {
                expression = first_descendant(function, {"math"});
            }
            lines.emplace_back("    function " + name + " = " + trimmed_text(expression));
        }
        lines.emplace_back("end functions");
        lines.emplace_back("");
    }

    std::vector<const TiXmlElement*> reaction_rules =
        descendants(first_descendant(model, {"ListOfReactionRules"}), {"ReactionRule"});
    if (!reaction_rules.empty()) {
        lines.emplace_back("begin reaction rules");
        for (const TiXmlElement* reaction_rule : reaction_rules) {
            const TiXmlElement* reactant_list =
                first_descendant(reaction_rule, {"ListOfReactantPatterns"});
            const TiXmlElement* product_list =
                first_descendant(reaction_rule, {"ListOfProductPatterns"});
            std::vector<std::string> reactants;
            for (const TiXmlElement* pattern :
                 descendants(reactant_list, {"ReactantPattern"})) {
                reactants.push_back(pattern_to_string(pattern));
            }
            std::vector<std::string> products;
            for (const TiXmlElement* pattern :
                 descendants(product_list, {"ProductPattern"})) {
                products.push_back(pattern_to_string(pattern, true));
            }
            std::string reactant_string = join_strings(reactants, " + ");
            std::string product_string = join_strings(products, " + ");
            std::string rate =
                reaction_rate(reaction_rule, parameter_names, result.messages);
            lines.emplace_back("    " + reactant_string + " -> " + product_string +
                               "   " + rate);
        }
        lines.emplace_back("end reaction rules");
        lines.emplace_back("");
    }

    result.bngl = join_strings(lines, "\n");
    result.messages.push_back(BngXmlMessage{
        "INFO",
        "BNGXML001",
        "Converted BNG SBML to BNGL (fallback)",
    });
    return result;
}

std::string convert_bng_xml_to_bngl(std::string_view xml) {
    return convert_bng_xml_to_bngl_with_diagnostics(xml).bngl;
}

} // namespace bng::atomizer
