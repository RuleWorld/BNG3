#include "RuleInfluenceGraphWriter.hpp"
#include "engine/NetworkGenerator.hpp"
#include "io/JsonUtils.hpp"

#include <sstream>

namespace bng::io {

namespace {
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
} // namespace

RuleInfluenceGraphWriter::RuleInfluenceGraph RuleInfluenceGraphWriter::build(
    const engine::GeneratedNetwork& network) {

    RuleInfluenceGraph graph;

    // Collect unique rule names, mapping rule name -> index
    std::map<std::string, std::size_t> ruleNameToIndex;
    for (const auto& rxn : network.reactions.all()) {
        const std::string& ruleName = rxn.getOriginRuleName();
        std::string name = ruleName.empty() ? rxn.getLabel() : ruleName;
        if (ruleNameToIndex.find(name) == ruleNameToIndex.end()) {
            ruleNameToIndex[name] = graph.ruleNames.size();
            graph.ruleNames.push_back(name);
        }
    }

    // For each rule, compute which species it produces and which it consumes.
    // A rule "consumes" a species if that species appears as a reactant.
    // A rule "produces" a species if that species appears as a product.
    std::map<std::size_t, std::set<std::size_t>> ruleProduces;  // ruleIdx -> set of species indices
    std::map<std::size_t, std::set<std::size_t>> ruleConsumes;  // ruleIdx -> set of species indices

    for (const auto& rxn : network.reactions.all()) {
        const std::string& ruleName = rxn.getOriginRuleName();
        std::string name = ruleName.empty() ? rxn.getLabel() : ruleName;
        std::size_t ruleIdx = ruleNameToIndex[name];

        for (const auto idx : rxn.getReactants()) {
            ruleConsumes[ruleIdx].insert(idx);
        }
        for (const auto idx : rxn.getProducts()) {
            ruleProduces[ruleIdx].insert(idx);
        }
    }

    // Build influence edges: rule A -> rule B if A produces a species that B consumes.
    // Track which species mediates the influence (pick the first one for labeling).
    std::set<std::pair<std::size_t, std::size_t>> seenEdges;

    for (const auto& [ruleA, producedSpecies] : ruleProduces) {
        for (const auto& [ruleB, consumedSpecies] : ruleConsumes) {
            if (ruleA == ruleB) continue;

            for (const auto specIdx : producedSpecies) {
                if (consumedSpecies.count(specIdx)) {
                    auto key = std::make_pair(ruleA, ruleB);
                    if (seenEdges.insert(key).second) {
                        RuleInfluenceGraph::InfluenceEdge edge;
                        edge.sourceRule = ruleA;
                        edge.targetRule = ruleB;
                        edge.mediatingSpecies =
                            network.species.get(specIdx).getSpeciesGraph().toString();
                        graph.edges.push_back(std::move(edge));
                    }
                    break;  // one mediating species is enough for the edge
                }
            }
        }
    }

    return graph;
}

std::string RuleInfluenceGraphWriter::toGML(const RuleInfluenceGraph& graph) {
    std::ostringstream gml;

    gml << "graph [\n";
    gml << "  directed 1\n";

    // Rule nodes
    for (std::size_t i = 0; i < graph.ruleNames.size(); ++i) {
        gml << "  node [\n";
        gml << "    id " << i << "\n";
        gml << "    label \"" << escapeGmlString(graph.ruleNames[i]) << "\"\n";
        gml << "    type \"rule\"\n";
        gml << "    graphics [\n";
        gml << "      type \"roundrectangle\"\n";
        gml << "      fill \"#FFCC00\"\n";
        gml << "    ]\n";
        gml << "  ]\n";
    }

    // Influence edges
    for (const auto& edge : graph.edges) {
        gml << "  edge [\n";
        gml << "    source " << edge.sourceRule << "\n";
        gml << "    target " << edge.targetRule << "\n";
        gml << "    label \"" << escapeGmlString(edge.mediatingSpecies) << "\"\n";
        gml << "    graphics [\n";
        gml << "      fill \"#6666CC\"\n";
        gml << "      targetArrow \"standard\"\n";
        gml << "    ]\n";
        gml << "  ]\n";
    }

    gml << "]\n";
    return gml.str();
}

std::string RuleInfluenceGraphWriter::toJSON(const RuleInfluenceGraph& graph) {
    using detail::escapeJsonString;
    std::ostringstream json;
    json << "{\n";
    json << "  \"directed\": true,\n";

    json << "  \"ruleNames\": [";
    for (std::size_t i = 0; i < graph.ruleNames.size(); ++i) {
        if (i > 0) json << ", ";
        json << "\"" << escapeJsonString(graph.ruleNames[i]) << "\"";
    }
    json << "],\n";

    json << "  \"nodes\": [\n";
    for (std::size_t i = 0; i < graph.ruleNames.size(); ++i) {
        if (i > 0) json << ",\n";
        json << "    {\"id\": " << i << ", \"label\": \""
             << escapeJsonString(graph.ruleNames[i]) << "\", \"type\": \"rule\"}";
    }
    json << "\n  ],\n";

    json << "  \"edges\": [\n";
    for (std::size_t i = 0; i < graph.edges.size(); ++i) {
        const auto& edge = graph.edges[i];
        if (i > 0) json << ",\n";
        json << "    {\"source\": " << edge.sourceRule
             << ", \"target\": " << edge.targetRule
             << ", \"sourceRule\": " << edge.sourceRule
             << ", \"targetRule\": " << edge.targetRule
             << ", \"mediatingSpecies\": \"" << escapeJsonString(edge.mediatingSpecies) << "\"}";
    }
    json << "\n  ]\n";
    json << "}\n";
    return json.str();
}

} // namespace bng::io
