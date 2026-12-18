"""SBML unit conversion helpers backed by C++."""

from __future__ import annotations

from decimal import Decimal
from typing import Any, Dict, Iterable, List, Optional

from .types import SBMLModel, _native_cpp, _sync_model_from_dict


def _normalize_terms(terms: Iterable[Any]) -> List[Dict[str, Any]]:
    normalized: List[Dict[str, Any]] = []
    for term in terms or ():
        if isinstance(term, dict):
            normalized.append(dict(term))
        elif hasattr(term, "kind"):
            normalized.append(
                {
                    "kind": str(getattr(term, "kind", "")),
                    "scale": float(getattr(term, "scale", 0.0)),
                    "exponent": float(getattr(term, "exponent", 1.0)),
                    "multiplier": float(getattr(term, "multiplier", 1.0)),
                }
            )
        elif isinstance(term, (tuple, list)) and len(term) >= 4:
            normalized.append(
                {
                    "kind": str(term[0]),
                    "scale": float(term[1]),
                    "exponent": float(term[2]),
                    "multiplier": float(term[3]),
                }
            )
    return normalized


def unit_conversion_factor(terms: Iterable[Any]) -> float:
    return float(_native_cpp().unit_conversion_factor(_normalize_terms(terms)))


def decimal_conversion_factor(terms: Iterable[Any]) -> Optional[Decimal]:
    raw = _native_cpp().decimal_conversion_factor_str(_normalize_terms(terms))
    if raw is None:
        return None
    dec = Decimal(raw)
    if dec != 0 and abs(dec.adjusted()) > 300:
        return None
    return dec


def resolve_unit_factor(unit_id: str, model: SBMLModel) -> float:
    return float(_native_cpp().resolve_unit_factor(str(unit_id or ""), model))


def resolve_decimal_unit_factor(unit_id: str, model: SBMLModel) -> Optional[Decimal]:
    raw = _native_cpp().resolve_decimal_unit_factor_str(str(unit_id or ""), model)
    return Decimal(raw) if raw is not None else None


def scaled_value(
    value: float, factor: Optional[Decimal], fallback: float = 1.0
) -> float:
    factor_str = str(factor) if factor is not None else None
    return float(
        _native_cpp().scaled_value_str(float(value), factor_str, float(fallback))
    )


def apply_unit_scaling(model: SBMLModel) -> list[Dict[str, Any]]:
    res = _native_cpp().apply_unit_scaling(model)
    _sync_model_from_dict(model, res["model"])
    return [dict(w) for w in (res.get("warnings") or [])]


__all__ = ["apply_unit_scaling", "resolve_unit_factor", "unit_conversion_factor"]
