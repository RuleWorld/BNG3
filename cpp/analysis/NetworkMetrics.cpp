#include "analysis/NetworkMetrics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <set>
#include <sstream>
#include <stack>
#include <unordered_map>

#include "engine/NetworkGenerator.hpp"
#include "io/JsonUtils.hpp"

namespace bng::analysis {

NetworkMetricsResult NetworkMetrics::analyze(
    const engine::GeneratedNetwork& network,
    const NetworkMetricsOptions& options) {
    const std::size_t n = network.species.size();
    std::vector<std::string> labels(n);
    for (std::size_t i = 0; i < n; ++i) {
        labels[i] = network.species.get(i).canonicalName();
    }
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    for (const auto& rxn : network.reactions.all()) {
        for (const std::size_t r : rxn.getReactants()) {
            for (const std::size_t p : rxn.getProducts()) {
                if (r < n && p < n && r != p) {
                    edges.emplace_back(r, p);
                }
            }
        }
    }
    return analyzeAdjacency(labels, edges, options);
}

NetworkMetricsResult NetworkMetrics::analyzeAdjacency(
    const std::vector<std::string>& nodeLabels,
    const std::vector<std::pair<std::size_t, std::size_t>>& rawEdges,
    const NetworkMetricsOptions& options) {
    const std::size_t n = nodeLabels.size();
    NetworkMetricsResult res;
    res.numNodes = n;
    res.directed = options.directed;
    res.nodes.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        res.nodes[i].speciesIndex = i;
        res.nodes[i].label = nodeLabels[i];
    }
    if (n == 0) return res;

    // Deduplicate simple edges (self-loops skipped)
    std::set<std::pair<std::size_t, std::size_t>> uniqueEdges;
    for (const auto& [u, v] : rawEdges) {
        if (u >= n || v >= n || u == v) continue;
        if (options.directed) {
            uniqueEdges.emplace(u, v);
        } else {
            uniqueEdges.emplace(std::min(u, v), std::max(u, v));
        }
    }
    res.numEdges = uniqueEdges.size();

    std::vector<std::vector<std::size_t>> outAdj(n), inAdj(n), undirAdj(n);
    for (const auto& [u, v] : uniqueEdges) {
        outAdj[u].push_back(v);
        inAdj[v].push_back(u);
        undirAdj[u].push_back(v);
        undirAdj[v].push_back(u);
        if (!options.directed) {
            outAdj[v].push_back(u);
            inAdj[u].push_back(v);
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        std::sort(undirAdj[i].begin(), undirAdj[i].end());
        undirAdj[i].erase(std::unique(undirAdj[i].begin(), undirAdj[i].end()), undirAdj[i].end());
        res.nodes[i].inDegree = inAdj[i].size();
        res.nodes[i].outDegree = outAdj[i].size();
        res.nodes[i].totalDegree = options.directed
            ? (res.nodes[i].inDegree + res.nodes[i].outDegree)
            : undirAdj[i].size();
        res.maxDegree = std::max(res.maxDegree, res.nodes[i].totalDegree);
    }

    if (n > 1) {
        const double maxPossible = options.directed
            ? static_cast<double>(n) * static_cast<double>(n - 1)
            : static_cast<double>(n) * static_cast<double>(n - 1) * 0.5;
        res.density = static_cast<double>(res.numEdges) / maxPossible;
    }
    std::size_t sumDeg = 0;
    for (const auto& node : res.nodes) sumDeg += node.totalDegree;
    res.meanDegree = static_cast<double>(sumDeg) / static_cast<double>(n);

    // Connected components (undirected)
    std::vector<bool> visited(n, false);
    std::size_t compId = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (visited[i]) continue;
        std::size_t size = 0;
        std::queue<std::size_t> q;
        visited[i] = true;
        q.push(i);
        while (!q.empty()) {
            const std::size_t u = q.front();
            q.pop();
            res.nodes[u].componentId = compId;
            ++size;
            for (const std::size_t v : undirAdj[u]) {
                if (!visited[v]) {
                    visited[v] = true;
                    q.push(v);
                }
            }
        }
        res.largestComponentSize = std::max(res.largestComponentSize, size);
        ++compId;
    }
    res.numConnectedComponents = compId;

    // Local clustering & global transitivity (undirected)
    double sumTriangles = 0.0;
    double sumTriples = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const auto& nbrs = undirAdj[i];
        const std::size_t k = nbrs.size();
        if (k < 2) {
            res.nodes[i].clusteringCoefficient = 0.0;
            continue;
        }
        std::size_t links = 0;
        for (std::size_t a = 0; a < k; ++a) {
            for (std::size_t b = a + 1; b < k; ++b) {
                if (std::binary_search(undirAdj[nbrs[a]].begin(), undirAdj[nbrs[a]].end(), nbrs[b])) {
                    ++links;
                }
            }
        }
        const double possible = static_cast<double>(k * (k - 1)) * 0.5;
        res.nodes[i].clusteringCoefficient = static_cast<double>(links) / possible;
        sumTriangles += static_cast<double>(links);
        sumTriples += possible;
    }
    res.globalClustering = (sumTriples > 0.0) ? (sumTriangles / sumTriples) : 0.0;

    // PageRank power iteration
    std::vector<double> pr(n, 1.0 / static_cast<double>(n));
    const double d = options.pagerankDamping;
    for (int iter = 0; iter < options.pagerankMaxIter; ++iter) {
        std::vector<double> next(n, (1.0 - d) / static_cast<double>(n));
        double danglingMass = 0.0;
        for (std::size_t u = 0; u < n; ++u) {
            if (outAdj[u].empty()) {
                danglingMass += pr[u];
            } else {
                const double share = d * pr[u] / static_cast<double>(outAdj[u].size());
                for (const std::size_t v : outAdj[u]) {
                    next[v] += share;
                }
            }
        }
        const double danglingAdd = d * danglingMass / static_cast<double>(n);
        double diff = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            next[i] += danglingAdd;
            diff += std::abs(next[i] - pr[i]);
        }
        pr = std::move(next);
        if (diff < options.pagerankTol) break;
    }
    for (std::size_t i = 0; i < n; ++i) {
        res.nodes[i].pageRank = pr[i];
    }

    // Brandes betweenness, closeness, and diameter (when n <= maxCentralityNodes)
    if (options.computeCentrality && n <= options.maxCentralityNodes) {
        res.centralityComputed = true;
        std::vector<double> betweenness(n, 0.0);
        double totalPathDist = 0.0;
        std::size_t totalPathPairs = 0;
        std::size_t maxDist = 0;

        for (std::size_t s = 0; s < n; ++s) {
            std::stack<std::size_t> st;
            std::vector<std::vector<std::size_t>> pred(n);
            std::vector<double> sigma(n, 0.0);
            std::vector<long> dist(n, -1);
            sigma[s] = 1.0;
            dist[s] = 0;
            std::queue<std::size_t> q;
            q.push(s);

            const auto& adj = options.directed ? outAdj : undirAdj;
            while (!q.empty()) {
                const std::size_t v = q.front();
                q.pop();
                st.push(v);
                for (const std::size_t w : adj[v]) {
                    if (dist[w] < 0) {
                        q.push(w);
                        dist[w] = dist[v] + 1;
                    }
                    if (dist[w] == dist[v] + 1) {
                        sigma[w] += sigma[v];
                        pred[w].push_back(v);
                    }
                }
            }

            double sumDistFromS = 0.0;
            std::size_t reachable = 0;
            for (std::size_t v = 0; v < n; ++v) {
                if (v != s && dist[v] > 0) {
                    const std::size_t dv = static_cast<std::size_t>(dist[v]);
                    sumDistFromS += static_cast<double>(dv);
                    ++reachable;
                    maxDist = std::max(maxDist, dv);
                }
            }
            if (sumDistFromS > 0.0) {
                res.nodes[s].closenessCentrality =
                    static_cast<double>(reachable) / sumDistFromS *
                    ((n > 1) ? static_cast<double>(reachable) / static_cast<double>(n - 1) : 1.0);
                totalPathDist += sumDistFromS;
                totalPathPairs += reachable;
            }

            std::vector<double> delta(n, 0.0);
            while (!st.empty()) {
                const std::size_t w = st.top();
                st.pop();
                for (const std::size_t v : pred[w]) {
                    if (sigma[w] > 0.0) {
                        delta[v] += (sigma[v] / sigma[w]) * (1.0 + delta[w]);
                    }
                }
                if (w != s) {
                    betweenness[w] += delta[w];
                }
            }
        }

        const double normFactor = (n > 2)
            ? (options.directed ? static_cast<double>((n - 1) * (n - 2))
                                : static_cast<double>((n - 1) * (n - 2)) * 0.5)
            : 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double val = options.directed ? betweenness[i] : 0.5 * betweenness[i];
            res.nodes[i].betweennessCentrality = (n > 2) ? (val / normFactor) : 0.0;
        }
        res.diameter = maxDist;
        res.averageShortestPathLength = (totalPathPairs > 0)
            ? (totalPathDist / static_cast<double>(totalPathPairs))
            : 0.0;
    }

    // Deterministic label propagation community detection + modularity
    std::vector<std::size_t> labels(n);
    for (std::size_t i = 0; i < n; ++i) labels[i] = i;
    for (int iter = 0; iter < 30; ++iter) {
        bool changed = false;
        for (std::size_t i = 0; i < n; ++i) {
            if (undirAdj[i].empty()) continue;
            std::unordered_map<std::size_t, std::size_t> counts;
            for (const std::size_t nbr : undirAdj[i]) {
                counts[labels[nbr]] += 1;
            }
            std::size_t bestLabel = labels[i];
            std::size_t bestCount = 0;
            for (const auto& [lbl, cnt] : counts) {
                if (cnt > bestCount || (cnt == bestCount && lbl < bestLabel)) {
                    bestCount = cnt;
                    bestLabel = lbl;
                }
            }
            if (bestLabel != labels[i]) {
                labels[i] = bestLabel;
                changed = true;
            }
        }
        if (!changed) break;
    }
    std::unordered_map<std::size_t, std::size_t> compactLabel;
    for (std::size_t i = 0; i < n; ++i) {
        auto [it, inserted] = compactLabel.emplace(labels[i], compactLabel.size());
        res.nodes[i].communityId = it->second;
    }
    res.numCommunities = compactLabel.size();

    // Undirected modularity Q
    std::size_t mUndir = 0;
    for (std::size_t i = 0; i < n; ++i) mUndir += undirAdj[i].size();
    const double twoM = static_cast<double>(mUndir);
    if (twoM > 0.0) {
        double qSum = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double ki = static_cast<double>(undirAdj[i].size());
            for (const std::size_t j : undirAdj[i]) {
                if (res.nodes[i].communityId == res.nodes[j].communityId) {
                    qSum += 1.0;
                }
            }
            for (std::size_t j = 0; j < n; ++j) {
                if (res.nodes[i].communityId == res.nodes[j].communityId) {
                    const double kj = static_cast<double>(undirAdj[j].size());
                    qSum -= (ki * kj) / twoM;
                }
            }
        }
        res.modularity = qSum / twoM;
    }

    // Hubs ordered by totalDegree then pageRank
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        if (res.nodes[a].totalDegree != res.nodes[b].totalDegree) {
            return res.nodes[a].totalDegree > res.nodes[b].totalDegree;
        }
        if (res.nodes[a].pageRank != res.nodes[b].pageRank) {
            return res.nodes[a].pageRank > res.nodes[b].pageRank;
        }
        return a < b;
    });
    const std::size_t kHubs = std::min(options.topHubs, n);
    res.hubSpeciesIndices.assign(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(kHubs));

    return res;
}

std::string NetworkMetricsResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n";
    oss << "  \"numNodes\": " << numNodes << ",\n";
    oss << "  \"numEdges\": " << numEdges << ",\n";
    oss << "  \"directed\": " << (directed ? "true" : "false") << ",\n";
    oss << "  \"density\": " << io::formatJsonDouble(density) << ",\n";
    oss << "  \"meanDegree\": " << io::formatJsonDouble(meanDegree) << ",\n";
    oss << "  \"maxDegree\": " << maxDegree << ",\n";
    oss << "  \"globalClustering\": " << io::formatJsonDouble(globalClustering) << ",\n";
    oss << "  \"numConnectedComponents\": " << numConnectedComponents << ",\n";
    oss << "  \"largestComponentSize\": " << largestComponentSize << ",\n";
    oss << "  \"diameter\": " << diameter << ",\n";
    oss << "  \"averageShortestPathLength\": " << io::formatJsonDouble(averageShortestPathLength) << ",\n";
    oss << "  \"numCommunities\": " << numCommunities << ",\n";
    oss << "  \"modularity\": " << io::formatJsonDouble(modularity) << ",\n";
    oss << "  \"centralityComputed\": " << (centralityComputed ? "true" : "false") << ",\n";
    oss << "  \"hubSpeciesIndices\": [";
    for (std::size_t i = 0; i < hubSpeciesIndices.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << hubSpeciesIndices[i];
    }
    oss << "],\n";
    if (centralityComputed) {
        oss << "  \"betweenness\": [";
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            if (i > 0) oss << ", ";
            oss << io::formatJsonDouble(nodes[i].betweennessCentrality);
        }
        oss << "],\n";
        oss << "  \"closeness\": [";
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            if (i > 0) oss << ", ";
            oss << io::formatJsonDouble(nodes[i].closenessCentrality);
        }
        oss << "],\n";
    }
    oss << "  \"pagerank\": [";
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(nodes[i].pageRank);
    }
    oss << "],\n";
    oss << "  \"localClustering\": [";
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << io::formatJsonDouble(nodes[i].clusteringCoefficient);
    }
    oss << "],\n";
    oss << "  \"communityIds\": [";
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (i > 0) oss << ", ";
        oss << nodes[i].communityId;
    }
    oss << "]\n";
    oss << "}\n";
    return oss.str();
}

} // namespace bng::analysis
