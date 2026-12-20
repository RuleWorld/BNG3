#include "ReactionNetworkGraphWriter.hpp"
#include "engine/NetworkGenerator.hpp"
#include "io/JsonUtils.hpp"

#include <map>
#include <set>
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

ReactionNetworkGraphWriter::ReactionNetworkGraph ReactionNetworkGraphWriter::build(
    const engine::GeneratedNetwork& network) {

    ReactionNetworkGraph graph;

    // Add species nodes
    for (std::size_t i = 0; i < network.species.size(); ++i) {
        ReactionNetworkGraph::SpeciesNode node;
        node.index = i;
        node.label = network.species.get(i).getSpeciesGraph().toString();
        graph.species.push_back(std::move(node));
    }

    // Add edges from reactions: for each reaction, connect every reactant
    // to every product
    for (const auto& rxn : network.reactions.all()) {
        const std::string& label = rxn.getLabel();

        for (const auto srcIdx : rxn.getReactants()) {
            for (const auto tgtIdx : rxn.getProducts()) {
                ReactionNetworkGraph::ReactionEdge edge;
                edge.sourceSpecies = srcIdx;
                edge.targetSpecies = tgtIdx;
                edge.reactionLabel = label;
                graph.edges.push_back(std::move(edge));
            }
        }
    }

    return graph;
}

std::string ReactionNetworkGraphWriter::toGML(const ReactionNetworkGraph& graph) {
    std::ostringstream gml;

    gml << "graph [\n";
    gml << "  directed 1\n";

    // Species nodes
    for (const auto& sp : graph.species) {
        gml << "  node [\n";
        gml << "    id " << sp.index << "\n";
        gml << "    label \"" << escapeGmlString(sp.label) << "\"\n";
        gml << "    graphics [\n";
        gml << "      type \"ellipse\"\n";
        gml << "      fill \"#CCFFCC\"\n";
        gml << "    ]\n";
        gml << "  ]\n";
    }

    // Reaction edges
    for (const auto& edge : graph.edges) {
        gml << "  edge [\n";
        gml << "    source " << edge.sourceSpecies << "\n";
        gml << "    target " << edge.targetSpecies << "\n";
        gml << "    label \"" << escapeGmlString(edge.reactionLabel) << "\"\n";
        gml << "    graphics [\n";
        gml << "      targetArrow \"standard\"\n";
        gml << "    ]\n";
        gml << "  ]\n";
    }

    gml << "]\n";
    return gml.str();
}

std::string ReactionNetworkGraphWriter::toJSON(const ReactionNetworkGraph& graph) {
    using detail::escapeJsonString;
    std::ostringstream json;
    json << "{\n";
    json << "  \"directed\": true,\n";

    json << "  \"nodes\": [\n";
    for (std::size_t i = 0; i < graph.species.size(); ++i) {
        const auto& sp = graph.species[i];
        if (i > 0) json << ",\n";
        json << "    {\"id\": " << sp.index << ", \"index\": " << sp.index
             << ", \"label\": \"" << escapeJsonString(sp.label) << "\", \"type\": \"species\"}";
    }
    json << "\n  ],\n";

    json << "  \"edges\": [\n";
    for (std::size_t i = 0; i < graph.edges.size(); ++i) {
        const auto& edge = graph.edges[i];
        if (i > 0) json << ",\n";
        json << "    {\"source\": " << edge.sourceSpecies
             << ", \"target\": " << edge.targetSpecies
             << ", \"sourceSpecies\": " << edge.sourceSpecies
             << ", \"targetSpecies\": " << edge.targetSpecies
             << ", \"label\": \"" << escapeJsonString(edge.reactionLabel) << "\"}";
    }
    json << "\n  ]\n";
    json << "}\n";
    return json.str();
}

} // namespace bng::io
