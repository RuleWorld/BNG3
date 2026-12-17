#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "analysis/NetworkMetrics.hpp"
#include "engine/NetworkGenerator.hpp"

namespace py = pybind11;

void bind_analysis(py::module_& m) {
    auto analysis = m.def_submodule("analysis", "Native C++ network and dynamical analysis");

    analysis.def(
        "network_metrics",
        [](const bng::engine::GeneratedNetwork& network,
           bool directed,
           bool computeCentrality,
           std::size_t maxCentralityNodes,
           double pagerankDamping,
           int pagerankMaxIter,
           double pagerankTol,
           std::size_t topHubs) {
            bng::analysis::NetworkMetricsOptions opts;
            opts.directed = directed;
            opts.computeCentrality = computeCentrality;
            opts.maxCentralityNodes = maxCentralityNodes;
            opts.pagerankDamping = pagerankDamping;
            opts.pagerankMaxIter = pagerankMaxIter;
            opts.pagerankTol = pagerankTol;
            opts.topHubs = topHubs;
            return bng::analysis::NetworkMetrics::analyze(network, opts).toJSON();
        },
        py::arg("network"),
        py::arg("directed") = false,
        py::arg("compute_centrality") = true,
        py::arg("max_centrality_nodes") = 300,
        py::arg("pagerank_damping") = 0.85,
        py::arg("pagerank_max_iter") = 100,
        py::arg("pagerank_tol") = 1e-8,
        py::arg("top_hubs") = 10,
        "Compute species coupling network metrics and return JSON with per-node centrality arrays");

    analysis.def(
        "network_metrics_adjacency",
        [](const std::vector<std::string>& nodeLabels,
           const std::vector<std::pair<std::size_t, std::size_t>>& edges,
           bool directed,
           bool computeCentrality,
           std::size_t maxCentralityNodes,
           double pagerankDamping,
           int pagerankMaxIter,
           double pagerankTol,
           std::size_t topHubs) {
            bng::analysis::NetworkMetricsOptions opts;
            opts.directed = directed;
            opts.computeCentrality = computeCentrality;
            opts.maxCentralityNodes = maxCentralityNodes;
            opts.pagerankDamping = pagerankDamping;
            opts.pagerankMaxIter = pagerankMaxIter;
            opts.pagerankTol = pagerankTol;
            opts.topHubs = topHubs;
            return bng::analysis::NetworkMetrics::analyzeAdjacency(nodeLabels, edges, opts).toJSON();
        },
        py::arg("node_labels"),
        py::arg("edges"),
        py::arg("directed") = false,
        py::arg("compute_centrality") = true,
        py::arg("max_centrality_nodes") = 300,
        py::arg("pagerank_damping") = 0.85,
        py::arg("pagerank_max_iter") = 100,
        py::arg("pagerank_tol") = 1e-8,
        py::arg("top_hubs") = 10,
        "Compute network metrics from explicit node labels and edges and return JSON");
}
