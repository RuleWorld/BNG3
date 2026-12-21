#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace bng::engine { struct GeneratedNetwork; }

namespace bng::analysis {

struct NetworkMetricsOptions {
    bool directed = false;
    bool computeCentrality = true;
    std::size_t maxCentralityNodes = 300;
    double pagerankDamping = 0.85;
    int pagerankMaxIter = 100;
    double pagerankTol = 1e-8;
    std::size_t topHubs = 10;
};

struct SpeciesMetricNode {
    std::size_t speciesIndex = 0;
    std::string label;
    std::size_t inDegree = 0;
    std::size_t outDegree = 0;
    std::size_t totalDegree = 0;
    double betweennessCentrality = 0.0;
    double closenessCentrality = 0.0;
    double clusteringCoefficient = 0.0;
    double pageRank = 0.0;
    std::size_t componentId = 0;
    std::size_t communityId = 0;
};

struct NetworkMetricsResult {
    std::size_t numNodes = 0;
    std::size_t numEdges = 0;
    bool directed = false;
    double density = 0.0;
    double meanDegree = 0.0;
    std::size_t maxDegree = 0;
    double globalClustering = 0.0;
    std::size_t numConnectedComponents = 0;
    std::size_t largestComponentSize = 0;
    std::size_t diameter = 0;
    double averageShortestPathLength = 0.0;
    std::size_t numCommunities = 0;
    double modularity = 0.0;
    bool centralityComputed = false;

    std::vector<SpeciesMetricNode> nodes;
    std::vector<std::size_t> hubSpeciesIndices;

    std::string toJSON() const;
};

class NetworkMetrics {
public:
    // Analyze the species coupling graph derived from reactant -> product
    // connectivity of a GeneratedNetwork.
    static NetworkMetricsResult analyze(
        const engine::GeneratedNetwork& network,
        const NetworkMetricsOptions& options = {});

    // Direct adjacency-list entrypoint (for deterministic unit checks or custom graphs).
    static NetworkMetricsResult analyzeAdjacency(
        const std::vector<std::string>& nodeLabels,
        const std::vector<std::pair<std::size_t, std::size_t>>& edges,
        const NetworkMetricsOptions& options = {});
};

} // namespace bng::analysis
