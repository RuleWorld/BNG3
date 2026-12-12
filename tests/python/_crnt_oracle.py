"""Independent pure-Python exact-arithmetic CRNT oracle for test verification.

Computes fundamental Chemical Reaction Network Theory (CRNT) structural
invariants directly from species counts and reaction (source, target) vectors
using exact rational arithmetic (``fractions.Fraction``) with zero reliance on
BNG3 internals, NumPy floating-point SVD, or ``crnt-lean``.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Set, Tuple


@dataclass(frozen=True)
class OracleCRNTAnalysis:
    """Exact structural CRNT invariants computed by the independent oracle."""

    num_species: int
    num_complexes: int
    num_reactions: int
    complexes: Tuple[Tuple[int, ...], ...]
    stoichiometric_matrix: Tuple[Tuple[int, ...], ...]
    complex_species_matrix: Tuple[Tuple[int, ...], ...]
    reaction_incidence_matrix: Tuple[Tuple[int, ...], ...]
    stoich_rank: int
    num_linkage_classes: int
    num_strong_linkage_classes: int
    num_terminal_slc: int
    deficiency: int
    conservation_law_dim: int
    weakly_reversible: bool
    minimal_siphons: Tuple[Tuple[int, ...], ...]
    has_siphon: bool


def exact_rational_rank(matrix: Sequence[Sequence[int]]) -> int:
    """Compute exact rank over Q via Fraction Gaussian elimination."""
    if not matrix or not matrix[0]:
        return 0
    rows = [[Fraction(val) for val in row] for row in matrix]
    num_rows = len(rows)
    num_cols = len(rows[0])
    pivot_row = 0
    for col in range(num_cols):
        if pivot_row >= num_rows:
            break
        found = None
        for r in range(pivot_row, num_rows):
            if rows[r][col] != 0:
                found = r
                break
        if found is None:
            continue
        rows[pivot_row], rows[found] = rows[found], rows[pivot_row]
        pivot_val = rows[pivot_row][col]
        for r in range(pivot_row + 1, num_rows):
            if rows[r][col] != 0:
                factor = rows[r][col] / pivot_val
                for c in range(col, num_cols):
                    rows[r][c] -= factor * rows[pivot_row][c]
        pivot_row += 1
    return pivot_row


def exact_mat_mul(
    left: Sequence[Sequence[int]], right: Sequence[Sequence[int]]
) -> List[List[int]]:
    """Exact integer matrix multiplication."""
    if not left:
        return []
    inner = len(left[0])
    if inner == 0:
        cols = len(right[0]) if right else 0
        return [[0] * cols for _ in range(len(left))]
    assert len(right) == inner, f"shape mismatch: {inner} != {len(right)}"
    cols = len(right[0]) if right else 0
    result = [[0] * cols for _ in range(len(left))]
    for i, row in enumerate(left):
        for k, a_ik in enumerate(row):
            if a_ik == 0:
                continue
            r_k = right[k]
            for j in range(cols):
                result[i][j] += a_ik * r_k[j]
    return result


def linkage_classes(
    num_complexes: int, edges: Sequence[Tuple[int, int]]
) -> List[Set[int]]:
    """Undirected connected components of the complex reaction graph."""
    adj: Dict[int, Set[int]] = {i: set() for i in range(num_complexes)}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    visited: Set[int] = set()
    components: List[Set[int]] = []
    for start in range(num_complexes):
        if start in visited:
            continue
        comp: Set[int] = set()
        stack = [start]
        visited.add(start)
        while stack:
            node = stack.pop()
            comp.add(node)
            for nbr in adj[node]:
                if nbr not in visited:
                    visited.add(nbr)
                    stack.append(nbr)
        components.append(comp)
    return components


def strong_linkage_classes(
    num_complexes: int, edges: Sequence[Tuple[int, int]]
) -> List[Set[int]]:
    """Tarjan's strongly connected components of the directed complex graph."""
    adj: Dict[int, List[int]] = {i: [] for i in range(num_complexes)}
    for u, v in edges:
        adj[u].append(v)

    index_counter = 0
    indices: Dict[int, int] = {}
    lowlink: Dict[int, int] = {}
    on_stack: Set[int] = set()
    stack: List[int] = []
    sccs: List[Set[int]] = []

    def strongconnect(v: int) -> None:
        nonlocal index_counter
        indices[v] = index_counter
        lowlink[v] = index_counter
        index_counter += 1
        stack.append(v)
        on_stack.add(v)
        for w in adj[v]:
            if w not in indices:
                strongconnect(w)
                lowlink[v] = min(lowlink[v], lowlink[w])
            elif w in on_stack:
                lowlink[v] = min(lowlink[v], indices[w])
        if lowlink[v] == indices[v]:
            scc: Set[int] = set()
            while True:
                w = stack.pop()
                on_stack.remove(w)
                scc.add(w)
                if w == v:
                    break
            sccs.append(scc)

    for v in range(num_complexes):
        if v not in indices:
            strongconnect(v)
    return sccs


def terminal_strong_linkage_classes(
    edges: Sequence[Tuple[int, int]], sccs: Sequence[Set[int]]
) -> List[Set[int]]:
    """Return SCCs with no directed edge leaving the component."""
    node_to_scc: Dict[int, int] = {}
    for scc_idx, comp in enumerate(sccs):
        for node in comp:
            node_to_scc[node] = scc_idx
    has_outgoing = [False] * len(sccs)
    for u, v in edges:
        su = node_to_scc[u]
        sv = node_to_scc[v]
        if su != sv:
            has_outgoing[su] = True
    return [set(comp) for idx, comp in enumerate(sccs) if not has_outgoing[idx]]


def shortest_return_walk(
    num_complexes: int,
    edges: Sequence[Tuple[int, int]],
    start: int,
    target: int,
) -> Optional[Tuple[int, ...]]:
    """Find a shortest directed walk of reaction indices from start to target."""
    if start == target:
        return ()
    adj: Dict[int, List[Tuple[int, int]]] = {i: [] for i in range(num_complexes)}
    for rxn_idx, (u, v) in enumerate(edges):
        adj[u].append((v, rxn_idx))
    visited: Set[int] = {start}
    queue: deque[Tuple[int, Tuple[int, ...]]] = deque([(start, ())])
    while queue:
        curr, path = queue.popleft()
        for nxt, rxn_idx in adj[curr]:
            nxt_path = path + (rxn_idx,)
            if nxt == target:
                return nxt_path
            if nxt not in visited:
                visited.add(nxt)
                queue.append((nxt, nxt_path))
    return None


def minimal_siphons(
    num_species: int,
    reactions: Sequence[Tuple[Sequence[int], Sequence[int]]],
) -> Tuple[Tuple[int, ...], ...]:
    """Exact enumeration of minimal nonempty siphons (for small networks).

    A nonempty subset Z of species is a siphon iff for every reaction (src, tgt),
    if Z intersects supp(tgt) then Z intersects supp(src).
    """
    if num_species == 0:
        return ()
    if num_species > 18:
        raise ValueError(
            f"exact siphon enumeration supports at most 18 species, got {num_species}"
        )

    rxn_masks: List[Tuple[int, int]] = []
    for src, tgt in reactions:
        src_mask = 0
        tgt_mask = 0
        for sp_idx, coeff in enumerate(src):
            if coeff > 0:
                src_mask |= 1 << sp_idx
        for sp_idx, coeff in enumerate(tgt):
            if coeff > 0:
                tgt_mask |= 1 << sp_idx
        rxn_masks.append((src_mask, tgt_mask))

    siphon_masks: List[int] = []
    for mask in range(1, 1 << num_species):
        is_siphon = True
        for src_mask, tgt_mask in rxn_masks:
            if (mask & tgt_mask) and not (mask & src_mask):
                is_siphon = False
                break
        if is_siphon:
            siphon_masks.append(mask)

    minimal_masks: List[int] = []
    for mask in siphon_masks:
        if not any(other != mask and (other & mask) == other for other in siphon_masks):
            minimal_masks.append(mask)

    result = [
        tuple(sp for sp in range(num_species) if mask & (1 << sp))
        for mask in minimal_masks
    ]
    result.sort()
    return tuple(result)


def analyze_network_data_oracle(network_data: dict) -> OracleCRNTAnalysis:
    """Compute exact CRNT invariants from a ``crnt-lean`` NetworkData dict."""
    num_species = int(network_data["numSpecies"])
    raw_reactions = network_data["reactions"]
    reactions: List[Tuple[Tuple[int, ...], Tuple[int, ...]]] = []
    for rxn in raw_reactions:
        src = tuple(int(v) for v in rxn["source"])
        tgt = tuple(int(v) for v in rxn["target"])
        assert len(src) == num_species, f"source length {len(src)} != {num_species}"
        assert len(tgt) == num_species, f"target length {len(tgt)} != {num_species}"
        assert all(v >= 0 for v in src), f"negative source entry in {src}"
        assert all(v >= 0 for v in tgt), f"negative target entry in {tgt}"
        reactions.append((src, tgt))

    complex_map: Dict[Tuple[int, ...], int] = {}
    complexes: List[Tuple[int, ...]] = []
    edges: List[Tuple[int, int]] = []
    for src, tgt in reactions:
        if src not in complex_map:
            complex_map[src] = len(complexes)
            complexes.append(src)
        if tgt not in complex_map:
            complex_map[tgt] = len(complexes)
            complexes.append(tgt)
        edges.append((complex_map[src], complex_map[tgt]))

    num_complexes = len(complexes)
    num_reactions = len(reactions)

    # Complex-species matrix Y (num_species x num_complexes)
    Y = [[complexes[c][s] for c in range(num_complexes)] for s in range(num_species)]
    # Reaction-incidence matrix B (num_complexes x num_reactions)
    B = [[0] * num_reactions for _ in range(num_complexes)]
    for r_idx, (u, v) in enumerate(edges):
        B[u][r_idx] -= 1
        B[v][r_idx] += 1
    # Stoichiometric matrix N = Y @ B
    N = [
        [reactions[r][1][s] - reactions[r][0][s] for r in range(num_reactions)]
        for s in range(num_species)
    ]
    assert exact_mat_mul(Y, B) == N, "Fundamental CRNT identity N = Y * B violated"

    rank = exact_rational_rank(N)
    lcs = linkage_classes(num_complexes, edges)
    sccs = strong_linkage_classes(num_complexes, edges)
    tslcs = terminal_strong_linkage_classes(edges, sccs)
    delta = num_complexes - len(lcs) - rank
    assert delta >= 0, f"CRNT deficiency must be non-negative, got {delta}"
    wr = len(sccs) == len(tslcs)
    siphons = minimal_siphons(num_species, reactions) if num_species <= 18 else ()

    return OracleCRNTAnalysis(
        num_species=num_species,
        num_complexes=num_complexes,
        num_reactions=num_reactions,
        complexes=tuple(complexes),
        stoichiometric_matrix=tuple(tuple(row) for row in N),
        complex_species_matrix=tuple(tuple(row) for row in Y),
        reaction_incidence_matrix=tuple(tuple(row) for row in B),
        stoich_rank=rank,
        num_linkage_classes=len(lcs),
        num_strong_linkage_classes=len(sccs),
        num_terminal_slc=len(tslcs),
        deficiency=delta,
        conservation_law_dim=num_species - rank,
        weakly_reversible=wr,
        minimal_siphons=siphons,
        has_siphon=bool(siphons),
    )
