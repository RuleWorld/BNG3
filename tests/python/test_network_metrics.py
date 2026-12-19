"""Tests for NetworkMetrics per-node centrality and community serialization."""

from __future__ import annotations

import json
import pytest

from bionetgen import _bionetgen_cpp as cpp


def test_network_metrics_adjacency_per_node_arrays():
    raw = cpp.analysis.network_metrics_adjacency(
        ["C", "L1", "L2", "L3"],
        [(0, 1), (0, 2), (0, 3)],
        directed=False,
        compute_centrality=True,
    )
    data = json.loads(raw)
    assert data["numNodes"] == 4
    assert data["numEdges"] == 3
    assert data["centralityComputed"] is True
    assert data["betweenness"] == pytest.approx([1.0, 0.0, 0.0, 0.0], abs=1e-9)
    assert data["closeness"] == pytest.approx([1.0, 0.6, 0.6, 0.6], abs=1e-9)
    assert len(data["pagerank"]) == 4
    assert sum(data["pagerank"]) == pytest.approx(1.0, abs=1e-6)
    assert data["localClustering"] == pytest.approx([0.0, 0.0, 0.0, 0.0], abs=1e-9)
    assert len(data["communityIds"]) == 4
    assert all(isinstance(cid, int) for cid in data["communityIds"])


def test_network_metrics_model_serialization():
    bngl = """
begin model
begin parameters
  kf 0.1
  kr 0.05
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 100
  B(a) 50
end seed species
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
"""
    model = cpp.parse_string(bngl)
    net = cpp.generate_network(model)
    raw = cpp.analysis.network_metrics(net)
    data = json.loads(raw)
    assert data["numNodes"] == 3
    assert data["centralityComputed"] is True
    for key in (
        "betweenness",
        "closeness",
        "pagerank",
        "localClustering",
        "communityIds",
    ):
        assert key in data
        assert len(data[key]) == 3


def test_network_metrics_centrality_disabled():
    raw = cpp.analysis.network_metrics_adjacency(
        ["0", "1", "2"],
        [(0, 1), (1, 2)],
        compute_centrality=False,
    )
    data = json.loads(raw)
    assert data["centralityComputed"] is False
    assert "betweenness" not in data
    assert "closeness" not in data
    assert len(data["pagerank"]) == 3
    assert len(data["localClustering"]) == 3
    assert len(data["communityIds"]) == 3
