"""Reduce an SBML fast reaction to the pseudo steady state it defines (C++ backed).

SBML references for fast reaction semantics:
- SBML Level 3 Version 1 Section 4.11 and SBML Level 2 Section 4.13 (note: removed in Level 3 Version 2).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional

from .types import SBMLModel, _native_cpp, _sync_model_from_dict


@dataclass
class FastReactionOutcome:
    """The result of trying to reduce one fast reaction to its steady state."""

    reaction_id: str
    reduced: bool
    detail: str = ""
    reason: str = ""


def lower_fast_reactions(model: SBMLModel) -> Dict[str, FastReactionOutcome]:
    """Reduce the model's fast reactions to their pseudo steady states."""

    res = _native_cpp().lower_fast_reactions(model, False)
    _sync_model_from_dict(model, res["model"])
    outcomes: Dict[str, FastReactionOutcome] = {}
    for k, v in (res.get("outcomes") or {}).items():
        outcomes[str(k)] = FastReactionOutcome(
            reaction_id=str(v.get("reaction_id", k)),
            reduced=bool(v.get("reduced", False)),
            detail=str(v.get("detail", "")),
            reason=str(v.get("reason", "")),
        )
    return outcomes


def _solve_linear_system(
    matrix: List[List[float]], rhs: List[float]
) -> Optional[List[float]]:
    """Solve an n x n linear system with partial pivoting; return None if singular."""

    n = len(rhs)
    if n == 0:
        return []
    aug = [list(row) + [rhs[i]] for i, row in enumerate(matrix)]
    for i in range(n):
        row = aug[i]
        if any(not math.isfinite(val) for val in row):
            return None
        row_scale = max((abs(row[j]) for j in range(n)), default=0.0)
        if row_scale == 0.0 or not math.isfinite(row_scale):
            return None
        for j in range(n + 1):
            row[j] /= row_scale
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(aug[r][col]))
        pivot_val = aug[pivot][col]
        if not math.isfinite(pivot_val) or abs(pivot_val) <= 1e-14:
            return None
        if pivot != col:
            aug[col], aug[pivot] = aug[pivot], aug[col]
        diag = aug[col][col]
        for j in range(col, n + 1):
            aug[col][j] /= diag
        for r in range(n):
            if r == col:
                continue
            factor = aug[r][col]
            if factor == 0.0:
                continue
            for j in range(col, n + 1):
                aug[r][j] -= factor * aug[col][j]
    solution = [aug[i][n] for i in range(n)]
    return solution if all(math.isfinite(val) for val in solution) else None


__all__ = ["FastReactionOutcome", "lower_fast_reactions"]
