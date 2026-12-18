"""SBML parser facade backed by C++.

SBML Level 3 Version 2 Core references implemented in the C++ parser backend:
- Sec. 3.1.5 "Type double" (NaN, INF, and floating-point literals)
- Sec. 3.1.7 "Type SId" (SBML identifier syntax)
- Sec. 3.4.6 ("Use of csymbol elements in MathML expressions in SBML")
- Sec. 3.4.8 ("Initial conditions and special considerations")
"""

from __future__ import annotations

from pathlib import Path
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Set, Tuple, Union
import xml.etree.ElementTree as ET

from .helpers import logger
from .types import SBMLModel, _model_from_dict, _native_cpp

_TIME_CSYMBOL_TOKEN = "__SBML_TIME_CSYMBOL__"


def _flatten_comp_package(
    sbml_string: str, source_path: Optional[Union[str, Path]] = None
) -> Tuple[str, Optional[str]]:
    res = _native_cpp().flatten_comp_package(
        str(sbml_string or ""),
        str(source_path) if source_path is not None else None,
    )
    return str(res.get("sbml_xml", sbml_string)), res.get("error")


def _mathml_to_formula(node: Any, parenthesize: bool = False) -> str:
    if ET.iselement(node):
        xml = ET.tostring(node, encoding="unicode")
    else:
        xml = str(node or "")
    return str(_native_cpp().mathml_to_formula_xml(xml, bool(parenthesize)))


def _evaluate_static_arithmetic(
    expression: str,
    symbols: Mapping[str, float],
    functions: Optional[Mapping[str, Any]] = None,
    function_stack: Iterable[str] = (),
) -> Optional[float]:
    return _native_cpp().evaluate_static_arithmetic(
        str(expression or ""),
        dict(symbols or {}),
        dict(functions) if functions is not None else None,
        [str(item) for item in (function_stack or ())],
    )


class SBMLParser:
    """Parse SBML text into the atomizer's stable intermediate model."""

    @staticmethod
    def _normalize_formula_identifiers(
        formula: Any, *alias_maps: Optional[Dict[str, str]]
    ) -> str:
        """Rewrite reference aliases without touching longer identifiers."""
        normalized = str(formula or "")
        if not normalized:
            return normalized
        mapping: Dict[str, str] = {}
        claimed: Set[str] = set()
        present_runs = {
            match.group(0)
            for match in re.finditer(r"[A-Za-z_][A-Za-z0-9_-]*", normalized)
        }
        present_tokens = {
            match.group(0)
            for match in re.finditer(r"[A-Za-z_][A-Za-z0-9_]*", normalized)
        }
        present_all = present_runs | present_tokens
        for aliases in alias_maps:
            if not aliases:
                continue
            if len(aliases) > len(present_all) * 2:
                for token in present_all:
                    if token in claimed:
                        continue
                    canonical = aliases.get(token)
                    if canonical is None:
                        continue
                    canonical = str(canonical).strip()
                    if canonical:
                        claimed.add(token)
                        if token != canonical:
                            mapping[token] = canonical
            else:
                for alias, canonical in aliases.items():
                    alias = str(alias or "").strip()
                    canonical = str(canonical or "").strip()
                    if alias and canonical and alias not in claimed:
                        claimed.add(alias)
                        if alias != canonical:
                            mapping[alias] = canonical
        if mapping:
            alternatives = "|".join(
                re.escape(alias) for alias in sorted(mapping, key=len, reverse=True)
            )
            pattern = re.compile(
                rf"(?<![A-Za-z0-9_])(?:{alternatives})(?![A-Za-z0-9_])(?!\s*\()"
            )
            normalized = pattern.sub(lambda match: mapping[match.group(0)], normalized)
        return normalized.replace(_TIME_CSYMBOL_TOKEN, "time")

    def __init__(self, native_dae_runtime: bool = False) -> None:
        self.native_dae_runtime = bool(native_dae_runtime)

    def parse(
        self,
        sbml_string: Union[str, bytes],
        source_path: Optional[Union[str, Path]] = None,
        native_dae_runtime: Optional[bool] = None,
    ) -> SBMLModel:
        if isinstance(sbml_string, bytes):
            xml = sbml_string.decode("utf-8", errors="replace")
        else:
            xml = str(sbml_string or "")
        dae = (
            self.native_dae_runtime
            if native_dae_runtime is None
            else bool(native_dae_runtime)
        )
        raw = _native_cpp().parse_sbml_ir(
            xml,
            str(source_path) if source_path is not None else None,
            dae,
        )
        model = _model_from_dict(raw)
        for warning in model.import_warnings:
            if warning.category == "duplicateParameter":
                logger.warning("SBM010", warning.message)
            elif warning.category == "constraint":
                suffix = (
                    f" (x{warning.count})"
                    if warning.count > 1
                    and f"(x{warning.count})" not in warning.message
                    else ""
                )
                logger.warning("SBM020", f"[constraint] {warning.message}{suffix}")
        logger.info(
            "SBM004",
            f"Parsed SBML model: {len(model.species)} species, {len(model.reactions)} reactions",
        )
        return model


def parse_sbml(
    sbml_string: Union[str, bytes],
    source_path: Optional[Union[str, Path]] = None,
    native_dae_runtime: bool = False,
) -> SBMLModel:
    return SBMLParser(native_dae_runtime=native_dae_runtime).parse(
        sbml_string, source_path=source_path, native_dae_runtime=native_dae_runtime
    )


def extract_uniprot_ids(resources: Iterable[str]) -> List[str]:
    return list(_native_cpp().extract_uniprot_ids([str(r) for r in resources]))


def extract_go_terms(resources: Iterable[str]) -> List[str]:
    return list(_native_cpp().extract_go_terms([str(r) for r in resources]))


extractGOTerms = extract_go_terms
extractUniProtIds = extract_uniprot_ids


__all__ = [
    "SBMLParser",
    "extractGOTerms",
    "extractUniProtIds",
    "extract_go_terms",
    "extract_uniprot_ids",
    "parse_sbml",
]
