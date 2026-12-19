"""SBML source and package metadata helpers backed by C++."""

from __future__ import annotations

from typing import Any, Dict
import xml.etree.ElementTree as ET

from .types import SBMLModel, _native_cpp

METADATA_PACKAGE_NAMES = ("layout", "render", "groups")


def _xml_str(root: Any) -> str:
    if isinstance(root, bytes):
        return root.decode("utf-8", errors="replace")
    if isinstance(root, str):
        return root
    if ET.iselement(root):
        return ET.tostring(root, encoding="unicode")
    return str(root or "")


def extract_package_metadata(root: Any) -> Dict[str, Any]:
    return dict(_native_cpp().extract_package_metadata_xml(_xml_str(root)))


def recover_package_metadata_from_payload(payload_text: str) -> Dict[str, Any]:
    return dict(
        _native_cpp().recover_package_metadata_from_payload(str(payload_text or ""))
    )


def attach_preserved_package_metadata(sbml_xml: str, source_metadata_json: str) -> str:
    return str(
        _native_cpp().attach_preserved_package_metadata(
            str(sbml_xml or ""), str(source_metadata_json or "")
        )
    )


def source_metadata_summary(model: SBMLModel) -> Dict[str, Any]:
    return dict(_native_cpp().source_metadata_summary(model))


def metadata_payload(model: SBMLModel) -> Dict[str, Any]:
    return dict(_native_cpp().metadata_payload(model))


def source_metadata_payload(model: SBMLModel) -> str:
    return str(_native_cpp().source_metadata_payload(model))


__all__ = [
    "METADATA_PACKAGE_NAMES",
    "attach_preserved_package_metadata",
    "extract_package_metadata",
    "metadata_payload",
    "recover_package_metadata_from_payload",
    "source_metadata_payload",
    "source_metadata_summary",
]
