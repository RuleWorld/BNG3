#include "ContactMapWriter.hpp"

#include <sstream>
#include <algorithm>
#include <set>
#include <tuple>

#include "compile/Document.hpp"
#include "io/JsonUtils.hpp"

namespace bng::io {

namespace {

using ContactKey = std::tuple<std::string, std::string, std::string, std::string>;

ContactKey canonicalContact(std::string mol1, std::string comp1,
                            std::string mol2, std::string comp2) {
    if (std::tie(mol2, comp2) < std::tie(mol1, comp1)) {
        std::swap(mol1, mol2);
        std::swap(comp1, comp2);
    }
    return {std::move(mol1), std::move(comp1), std::move(mol2), std::move(comp2)};
}

void collectPatternContacts(const compile::Pattern& pattern,
                            const std::string& ruleName,
                            std::map<ContactKey, std::set<std::string>>& contacts) {
    struct Endpoint { std::string molecule; std::string component; };
    std::map<std::size_t, std::vector<Endpoint>> groups;
    for (const auto& molecule : pattern.molecules()) {
        for (const auto& site : molecule.sites) {
            const auto add = [&](compile::BondConstraintKind kind,
                                 compile::PatternBondGroupId group) {
                if (kind == compile::BondConstraintKind::Exact)
                    groups[group.value].push_back({molecule.moleculeType, site.componentName});
            };
            if (site.bondConstraints.empty()) add(site.bondKind, site.bondGroup);
            else for (const auto& bond : site.bondConstraints) add(bond.kind, bond.group);
        }
    }
    for (const auto& [group, endpoints] : groups) {
        (void)group;
        if (endpoints.size() != 2) continue;
        const auto key = canonicalContact(endpoints[0].molecule, endpoints[0].component,
                                          endpoints[1].molecule, endpoints[1].component);
        contacts[key].insert(ruleName);
    }
}

const compile::PatternSiteDescriptor* siteForRef(
    const compile::CompiledRuleDirection& direction,
    const compile::PatternSiteRef& ref,
    const compile::PatternMoleculeDescriptor** moleculeOut) {
    const auto& patterns = ref.side == compile::PatternSide::Reactant
        ? direction.reactantPatterns : direction.productPatterns;
    if (ref.patternIndex >= patterns.size()) return nullptr;
    const auto& molecules = patterns[ref.patternIndex].molecules();
    if (ref.moleculeIndex >= molecules.size()) return nullptr;
    const auto& molecule = molecules[ref.moleculeIndex];
    if (ref.siteIndex >= molecule.sites.size()) return nullptr;
    if (moleculeOut) *moleculeOut = &molecule;
    return &molecule.sites[ref.siteIndex];
}

void collectMutationContacts(const compile::CompiledRuleDirection& direction,
                             const std::string& ruleName,
                             std::map<ContactKey, std::set<std::string>>& contacts) {
    for (const auto& mutation : direction.mutations) {
        if (mutation.kind != compile::MutationKind::AddBond) continue;
        const compile::PatternMoleculeDescriptor* leftMol = nullptr;
        const compile::PatternMoleculeDescriptor* rightMol = nullptr;
        const auto* left = siteForRef(direction, mutation.source, &leftMol);
        const auto* right = siteForRef(direction, mutation.partner, &rightMol);
        if (!left || !right || !leftMol || !rightMol) continue;
        const auto key = canonicalContact(leftMol->moleculeType, left->componentName,
                                          rightMol->moleculeType, right->componentName);
        contacts[key].insert(ruleName);
    }
}

std::string escapeGmlString(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (unsigned char c : text) {
        if (c == '"') {
            out += "&quot;";
        } else if (c == '&') {
            out += "&amp;";
        } else if (c == '\r' || c == '\n' || c == '\0') {
            out.push_back(' ');
        } else {
            out.push_back(static_cast<char>(c));
        }
    }
    return out;
}

std::string escapeDotString(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (unsigned char c : text) {
        if (c == '\\' || c == '"') {
            out.push_back('\\');
            out.push_back(static_cast<char>(c));
        } else if (c == '\r' || c == '\n' || c == '\0') {
            out.push_back(' ');
        } else {
            out.push_back(static_cast<char>(c));
        }
    }
    return out;
}

} // namespace

ContactMapWriter::ContactMap ContactMapWriter::buildContactMap(
    const compile::CompiledModel& model) {
    ContactMap map;
    std::map<std::string, std::map<std::string, std::set<std::string>>> molCompStates;
    std::map<std::string, std::string> molCompartment;

    for (const auto& molecule : model.moleculeTypes()) {
        map.moleculeTypes.insert(molecule.name);
        auto& compMap = molCompStates[molecule.name];
        for (const auto& comp : molecule.components) {
            auto& states = compMap[comp.name];
            for (const auto& state : comp.stateNames) {
                states.insert(state);
            }
        }
    }

    auto collectRuleStructure = [&](const compile::Pattern& pattern) {
        for (const auto& molecule : pattern.molecules()) {
            if (molecule.moleculeType == "0") continue;
            map.moleculeTypes.insert(molecule.moleculeType);
            auto& compMap = molCompStates[molecule.moleculeType];
            if (!molecule.compartment.empty() && molCompartment.find(molecule.moleculeType) == molCompartment.end()) {
                molCompartment[molecule.moleculeType] = molecule.compartment;
            }
            for (const auto& site : molecule.sites) {
                auto& states = compMap[site.componentName];
                if (!site.stateConstraint.empty() && site.stateConstraint != "?") {
                    states.insert(site.stateConstraint);
                }
            }
        }
    };

    std::map<ContactKey, std::set<std::string>> contacts;
    std::size_t ruleIdx = 0;
    for (const auto& rule : model.rules()) {
        ++ruleIdx;
        std::string rName = rule.name().empty() ? ("Rule_" + std::to_string(ruleIdx)) : rule.name();
        map.ruleNames.push_back(rName);

        for (const auto& pattern : rule.forward().reactantPatterns) {
            collectRuleStructure(pattern);
            collectPatternContacts(pattern, rName, contacts);
        }
        for (const auto& pattern : rule.forward().productPatterns) {
            collectRuleStructure(pattern);
            collectPatternContacts(pattern, rName, contacts);
        }
        collectMutationContacts(rule.forward(), rName, contacts);
        if (rule.reverse().has_value()) {
            for (const auto& pattern : rule.reverse()->reactantPatterns) {
                collectRuleStructure(pattern);
                collectPatternContacts(pattern, rName, contacts);
            }
            for (const auto& pattern : rule.reverse()->productPatterns) {
                collectRuleStructure(pattern);
                collectPatternContacts(pattern, rName, contacts);
            }
            collectMutationContacts(*rule.reverse(), rName, contacts);
        }
    }

    for (const auto& molName : map.moleculeTypes) {
        MoleculeTypeInfo info;
        info.name = molName;
        auto compIt = molCompartment.find(molName);
        if (compIt != molCompartment.end()) {
            info.compartment = compIt->second;
        }
        auto compsIt = molCompStates.find(molName);
        if (compsIt != molCompStates.end()) {
            for (const auto& [compName, stateSet] : compsIt->second) {
                ComponentInfo ci;
                ci.name = compName;
                ci.states.assign(stateSet.begin(), stateSet.end());
                info.components.push_back(std::move(ci));
            }
        }
        map.moleculeDetails.push_back(std::move(info));
    }

    for (const auto& [key, rNames] : contacts) {
        const auto& [mol1, comp1, mol2, comp2] = key;
        Edge edge;
        edge.mol1 = mol1;
        edge.mol2 = mol2;
        edge.comp1 = comp1;
        edge.comp2 = comp2;
        edge.ruleNames.assign(rNames.begin(), rNames.end());
        map.edges.push_back(std::move(edge));
    }
    return map;
}

ContactMapWriter::ContactMap ContactMapWriter::buildContactMap(const ast::Model& model) {
    compile::Document document(model);
    if (!document.valid())
        throw std::runtime_error("cannot build contact map from invalid compiled model");
    return buildContactMap(document.model());
}

std::string ContactMapWriter::toGML(const ContactMap& contactMap) {
    std::ostringstream gml;

    gml << "graph [\n";
    gml << "  directed 0\n";

    // Write nodes
    int nodeId = 0;
    std::map<std::string, int> nodeIds;
    for (const auto& molType : contactMap.moleculeTypes) {
        gml << "  node [\n";
        gml << "    id " << nodeId << "\n";
        gml << "    label \"" << escapeGmlString(molType) << "\"\n";
        gml << "  ]\n";
        nodeIds[molType] = nodeId++;
    }

    // Write edges
    for (const auto& edge : contactMap.edges) {
        gml << "  edge [\n";
        gml << "    source " << nodeIds[edge.mol1] << "\n";
        gml << "    target " << nodeIds[edge.mol2] << "\n";
        gml << "    label \"" << escapeGmlString(edge.comp1) << "--" << escapeGmlString(edge.comp2) << "\"\n";
        gml << "  ]\n";
    }

    gml << "]\n";
    return gml.str();
}

std::string ContactMapWriter::toDOT(const ContactMap& contactMap) {
    std::ostringstream dot;

    dot << "graph ContactMap {\n";
    dot << "  node [shape=box];\n\n";

    // Write nodes
    for (const auto& molType : contactMap.moleculeTypes) {
        dot << "  \"" << escapeDotString(molType) << "\";\n";
    }

    dot << "\n";

    // Write edges
    for (const auto& edge : contactMap.edges) {
        dot << "  \"" << escapeDotString(edge.mol1) << "\" -- \"" << escapeDotString(edge.mol2)
            << "\" [label=\"" << escapeDotString(edge.comp1) << "--" << escapeDotString(edge.comp2) << "\"];\n";
    }

    dot << "}\n";
    return dot.str();
}

std::string ContactMapWriter::toJSON(const ContactMap& contactMap) {
    using detail::escapeJsonString;
    std::ostringstream json;
    json << "{\n";

    // Collect compartments
    std::set<std::string> compartments;
    for (const auto& mol : contactMap.moleculeDetails) {
        if (!mol.compartment.empty()) compartments.insert(mol.compartment);
    }

    // Build flat node list matching ContactMapViewer (compartment -> molecule -> component -> state)
    // and map (mol, comp) -> component node ID
    std::map<std::pair<std::string, std::string>, std::string> compNodeIds;
    std::map<std::string, std::string> molNodeIds;
    bool firstNode = true;
    auto emitComma = [&](bool& first) {
        if (!first) json << ",\n";
        first = false;
    };

    json << "  \"nodes\": [\n";
    for (const auto& compName : compartments) {
        emitComma(firstNode);
        json << "    {\"id\": \"compartment_" << escapeJsonString(compName)
             << "\", \"label\": \"" << escapeJsonString(compName)
             << "\", \"type\": \"compartment\", \"isGroup\": true}";
    }

    // Fallback if moleculeDetails wasn't populated manually
    std::vector<MoleculeTypeInfo> details = contactMap.moleculeDetails;
    if (details.empty() && !contactMap.moleculeTypes.empty()) {
        for (const auto& name : contactMap.moleculeTypes) {
            details.push_back(MoleculeTypeInfo{name, {}, {}});
        }
    }

    for (std::size_t mi = 0; mi < details.size(); ++mi) {
        const auto& mol = details[mi];
        const std::string molId = std::to_string(mi);
        molNodeIds[mol.name] = molId;
        emitComma(firstNode);
        json << "    {\"id\": \"" << molId
             << "\", \"label\": \"" << escapeJsonString(mol.name)
             << "\", \"type\": \"molecule\", \"isGroup\": "
             << (mol.components.empty() ? "false" : "true");
        if (!mol.compartment.empty()) {
            json << ", \"parent\": \"compartment_" << escapeJsonString(mol.compartment) << "\"";
        }
        json << "}";

        for (std::size_t ci = 0; ci < mol.components.size(); ++ci) {
            const auto& comp = mol.components[ci];
            const std::string compId = molId + "." + std::to_string(ci);
            compNodeIds[{mol.name, comp.name}] = compId;
            emitComma(firstNode);
            json << "    {\"id\": \"" << compId
                 << "\", \"label\": \"" << escapeJsonString(comp.name)
                 << "\", \"type\": \"component\", \"parent\": \"" << molId
                 << "\", \"isGroup\": " << (comp.states.empty() ? "false" : "true") << "}";

            for (std::size_t si = 0; si < comp.states.size(); ++si) {
                const std::string stateId = compId + "." + std::to_string(si);
                emitComma(firstNode);
                json << "    {\"id\": \"" << stateId
                     << "\", \"label\": \"" << escapeJsonString(comp.states[si])
                     << "\", \"type\": \"state\", \"parent\": \"" << compId << "\"}";
            }
        }
    }
    json << "\n  ],\n";

    json << "  \"edges\": [\n";
    for (std::size_t ei = 0; ei < contactMap.edges.size(); ++ei) {
        const auto& edge = contactMap.edges[ei];
        auto it1 = compNodeIds.find({edge.mol1, edge.comp1});
        auto it2 = compNodeIds.find({edge.mol2, edge.comp2});
        const std::string fromId = (it1 != compNodeIds.end()) ? it1->second
            : (molNodeIds.count(edge.mol1) ? molNodeIds[edge.mol1] : edge.mol1 + "_" + edge.comp1);
        const std::string toId = (it2 != compNodeIds.end()) ? it2->second
            : (molNodeIds.count(edge.mol2) ? molNodeIds[edge.mol2] : edge.mol2 + "_" + edge.comp2);
        if (ei > 0) json << ",\n";
        json << "    {\"from\": \"" << escapeJsonString(fromId)
             << "\", \"to\": \"" << escapeJsonString(toId)
             << "\", \"mol1\": \"" << escapeJsonString(edge.mol1)
             << "\", \"comp1\": \"" << escapeJsonString(edge.comp1)
             << "\", \"mol2\": \"" << escapeJsonString(edge.mol2)
             << "\", \"comp2\": \"" << escapeJsonString(edge.comp2)
             << "\", \"interactionType\": \"binding\""
             << ", \"componentPair\": [\"" << escapeJsonString(edge.comp1)
             << "\", \"" << escapeJsonString(edge.comp2) << "\"]"
             << ", \"ruleIds\": [";
        for (std::size_t ri = 0; ri < edge.ruleNames.size(); ++ri) {
            if (ri > 0) json << ", ";
            json << "\"" << escapeJsonString(edge.ruleNames[ri]) << "\"";
        }
        json << "], \"ruleLabels\": [";
        for (std::size_t ri = 0; ri < edge.ruleNames.size(); ++ri) {
            if (ri > 0) json << ", ";
            json << "\"" << escapeJsonString(edge.ruleNames[ri]) << "\"";
        }
        json << "]}";
    }
    json << "\n  ],\n";

    json << "  \"moleculeTypes\": [\n";
    for (std::size_t mi = 0; mi < details.size(); ++mi) {
        const auto& mol = details[mi];
        if (mi > 0) json << ",\n";
        json << "    {\"name\": \"" << escapeJsonString(mol.name) << "\"";
        if (!mol.compartment.empty()) {
            json << ", \"compartment\": \"" << escapeJsonString(mol.compartment) << "\"";
        }
        json << ", \"components\": [";
        for (std::size_t ci = 0; ci < mol.components.size(); ++ci) {
            const auto& comp = mol.components[ci];
            if (ci > 0) json << ", ";
            json << "{\"name\": \"" << escapeJsonString(comp.name) << "\", \"states\": [";
            for (std::size_t si = 0; si < comp.states.size(); ++si) {
                if (si > 0) json << ", ";
                json << "\"" << escapeJsonString(comp.states[si]) << "\"";
            }
            json << "]}";
        }
        json << "]}";
    }
    json << "\n  ],\n";

    json << "  \"rules\": [";
    for (std::size_t ri = 0; ri < contactMap.ruleNames.size(); ++ri) {
        if (ri > 0) json << ", ";
        json << "\"" << escapeJsonString(contactMap.ruleNames[ri]) << "\"";
    }
    json << "]\n";

    json << "}\n";
    return json.str();
}

std::string escapeGmlString(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (unsigned char c : text) {
        if (c == '"') {
            out += "&quot;";
        } else if (c == '&') {
            out += "&amp;";
        } else if (c == '\r' || c == '\n' || c == '\0') {
            out.push_back(' ');
        } else {
            out.push_back(static_cast<char>(c));
        }
    }
    return out;
}

std::string escapeDotString(const std::string& text) {
    std::string out;
    out.reserve(text.size());
    for (unsigned char c : text) {
        if (c == '\\' || c == '"') {
            out.push_back('\\');
            out.push_back(static_cast<char>(c));
        } else if (c == '\r' || c == '\n' || c == '\0') {
            out.push_back(' ');
        } else {
            out.push_back(static_cast<char>(c));
        }
    }
    return out;
}

} // namespace bng::io
