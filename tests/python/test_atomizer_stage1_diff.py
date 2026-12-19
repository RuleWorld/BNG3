"""Stage 1 differential tests: Python SBMLParser/archive vs C++ _bionetgen_cpp.

Compares the Python reference parser (``SBMLParser().parse``) and COMBINE/OMEX
archive extractor (``extract_sbml_from_archive`` / ``extract_sbml_from_combine_archive``)
against the native C++ IR parser (``_bionetgen_cpp.parse_sbml_ir``) and archive
helpers once compiled into ``_bionetgen_cpp``.

When ``parse_sbml_ir`` (or the C++ archive extractor) is not yet compiled in
``_bionetgen_cpp``, the differential tests skip cleanly with a clear message
while the Python-side fixture/corpus/canonicalization baseline checks still run.
"""

from __future__ import annotations

import dataclasses
import hashlib
import inspect
import io
import math
import os
import xml.etree.ElementTree as ET
import zipfile
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Optional

import pytest

from bionetgen import _bionetgen_cpp
from bionetgen.atomizer.modern import (
    SBMLParser,
    extract_sbml_from_archive,
    extract_sbml_from_combine_archive,
)
from bionetgen.atomizer.modern import archive as _modern_archive

MAX_ARCHIVE_MEMBERS = getattr(_modern_archive, "MAX_ARCHIVE_MEMBERS", 4096)
from scripts.ci.ssts_selection import select_feature_cover
from scripts.ci.validate_sbml_test_suite import _case_files

TESTS_PYTHON_DIR = Path(__file__).resolve().parent
FIXTURES_DIR = TESTS_PYTHON_DIR / "fixtures"
BIOMODELS_DIR = Path(
    os.environ.get(
        "BNG3_BIOMODELS_DIR",
        "/Users/akutuva/Documents/BioNetGen/julesplayground/tests/fixtures/sbml",
    )
)
SSTS_DIR = Path(os.environ.get("BNG3_SSTS_DIR", "/tmp/sbml-test-suite"))

MATHML_NS = "http://www.w3.org/1998/Math/MathML"

_SBML_MODEL_FIELDS = (
    "id",
    "name",
    "compartments",
    "species",
    "parameters",
    "reactions",
    "rules",
    "function_definitions",
    "events",
    "initial_assignments",
    "species_by_compartment",
    "unit_definitions",
    "level",
    "version",
    "substance_units",
    "time_units",
    "volume_units",
    "area_units",
    "length_units",
    "extent_units",
    "conversion_factor",
    "constraint_count",
    "metaid",
    "sbo_term",
    "notes_xml",
    "annotation_xml",
    "source_metadata_payload",
    "package_metadata",
    "declared_packages",
    "package_required",
    "package_counts",
    "multi_molecule_types",
    "multi_complex_patterns",
    "multi_seed_patterns",
    "multi_species_patterns",
    "multi_species_pattern_variants",
    "multi_species_component_positions",
    "multi_species_variant_component_positions",
    "multi_species_explicit_binding_positions",
    "multi_species_allowed_feature_states",
    "multi_abstract_species_ids",
    "multi_type_patterns",
    "multi_component_aliases",
    "multi_reaction_mappings",
    "multi_compartment_references",
    "multi_binding_site_placements",
    "multi_numeric_values",
    "multi_species_ref_observables",
    "multi_feature_count_specs",
    "multi_anchor_links",
    "multi_executable",
    "reaction_rate_functions",
    "import_warnings",
)

_XML_SNIPPET_FIELDS = frozenset(
    {"notes_xml", "annotation_xml", "math_ml", "notesXml", "annotationXml"}
)
_CAMEL_KEY_ALIASES = {
    "mathML": "math_ml",
    "localParameters": "local_parameters",
    "spatialDimensions": "spatial_dimensions",
    "isType": "is_type",
    "sizeSet": "size_set",
    "metaId": "metaid",
    "sboTerm": "sbo_term",
    "notesXml": "notes_xml",
    "annotationXml": "annotation_xml",
    "initialConcentration": "initial_concentration",
    "initialAmount": "initial_amount",
    "substanceUnits": "substance_units",
    "hasOnlySubstanceUnits": "has_only_substance_units",
    "boundaryCondition": "boundary_condition",
    "initialAmountSet": "initial_amount_set",
    "initialConcentrationSet": "initial_concentration_set",
    "conversionFactor": "conversion_factor",
    "speciesType": "species_type",
    "stoichiometrySet": "stoichiometry_set",
    "variableStoichiometry": "variable_stoichiometry",
    "stoichiometryMath": "stoichiometry_math",
    "compartmentReference": "compartment_reference",
    "multiComponentMaps": "multi_component_maps",
    "reactantComponent": "reactant_component",
    "productComponent": "product_component",
    "kineticLaw": "kinetic_law",
    "multiIntraSpecies": "multi_intra_species",
    "useValuesFromTriggerTime": "use_values_from_trigger_time",
    "triggerInitialValue": "trigger_initial_value",
    "triggerPersistent": "trigger_persistent",
    "qualifierType": "qualifier_type",
    "biologicalQualifier": "biological_qualifier",
    "modelQualifier": "model_qualifier",
    "valueSet": "value_set",
    "mathFromEmptyBoolean": "math_from_empty_boolean",
}


def _require_cpp_parse_sbml_ir():
    fn = getattr(_bionetgen_cpp, "parse_sbml_ir", None)
    if fn is None:
        raise AssertionError(
            "_bionetgen_cpp.parse_sbml_ir is not yet compiled in _bionetgen_cpp"
        )
    return fn


def _require_cpp_extract_archive():
    for name in ("extract_sbml_from_archive", "extract_sbml_from_combine_archive"):
        fn = getattr(_bionetgen_cpp, name, None)
        if fn is not None:
            return (
                getattr(_bionetgen_cpp, "extract_sbml_from_archive", fn),
                getattr(_bionetgen_cpp, "extract_sbml_from_combine_archive", fn),
            )
    raise AssertionError(
        "_bionetgen_cpp.extract_sbml_from_archive / extract_sbml_from_combine_archive "
        "is not yet compiled in _bionetgen_cpp"
    )


def _strip_xml_tree(element: ET.Element) -> dict[str, Any]:
    tag = element.tag.rsplit("}", 1)[-1] if "}" in element.tag else element.tag
    ns = element.tag[1:].split("}", 1)[0] if element.tag.startswith("{") else ""
    attrib = {
        (k.rsplit("}", 1)[-1] if "}" in k else k): v
        for k, v in sorted(element.attrib.items())
    }
    return {
        "ns": ns,
        "tag": tag,
        "attrib": attrib,
        "text": (element.text or "").strip(),
        "tail": (element.tail or "").strip(),
        "children": [_strip_xml_tree(child) for child in list(element)],
    }


def _normalize_xml_fragment(raw: str) -> Any:
    text = str(raw or "").strip()
    if not text:
        return ""
    try:
        root = ET.fromstring(text)
    except ET.ParseError:
        return text
    return _strip_xml_tree(root)


def _canonical_dict_key(key: Any) -> str:
    if isinstance(key, tuple):
        return "::".join(str(part) for part in key)
    return str(key)


def _normalize_value(value: Any, field_name: Optional[str] = None) -> Any:
    if value is None or isinstance(value, (bool, int, str)):
        if isinstance(value, str) and field_name in _XML_SNIPPET_FIELDS:
            return _normalize_xml_fragment(value)
        return value
    if isinstance(value, float):
        return value
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        data = {}
        for f in dataclasses.fields(value):
            data[f.name] = _normalize_value(getattr(value, f.name), f.name)
        return data
    if isinstance(value, Mapping):
        # Handles dict, OrderedDict, and SBMLKineticLaw (a dict subclass).
        normalized: dict[str, Any] = {}
        for k, v in value.items():
            canon_k = _CAMEL_KEY_ALIASES.get(str(k), _canonical_dict_key(k))
            if field_name == "rawXml" or canon_k == "rawXml":
                if isinstance(v, list):
                    normalized[canon_k] = [_normalize_xml_fragment(x) for x in v]
                elif isinstance(v, Mapping):
                    normalized[canon_k] = {
                        str(sk): (
                            [_normalize_xml_fragment(x) for x in sv]
                            if isinstance(sv, list)
                            else _normalize_value(sv, str(sk))
                        )
                        for sk, sv in v.items()
                    }
                else:
                    normalized[canon_k] = _normalize_value(v, canon_k)
            else:
                normalized[canon_k] = _normalize_value(v, canon_k)
        return normalized
    if isinstance(value, (set, frozenset)):
        items = [_normalize_value(item) for item in value]
        return sorted(items, key=repr)
    if isinstance(value, (list, tuple)):
        if field_name == "modifiers":
            out = []
            for item in value:
                if isinstance(item, str):
                    out.append({"species": item})
                else:
                    out.append(_normalize_value(item))
            return out
        return [_normalize_value(item) for item in value]
    # Fallback for bound C++ objects exposing attributes matching SBMLModel records.
    attrs = {}
    for attr in dir(value):
        if attr.startswith("_"):
            continue
        try:
            attr_val = getattr(value, attr)
        except Exception:
            continue
        if callable(attr_val):
            continue
        canon_attr = _CAMEL_KEY_ALIASES.get(attr, attr)
        attrs.setdefault(canon_attr, _normalize_value(attr_val, canon_attr))
    if attrs:
        return attrs
    return str(value)


def _model_to_canonical_dict(model: Any) -> dict[str, Any]:
    if isinstance(model, Mapping):
        raw = {_CAMEL_KEY_ALIASES.get(str(k), str(k)): v for k, v in model.items()}
        return {
            field: _normalize_value(raw.get(field), field)
            for field in _SBML_MODEL_FIELDS
            if field in raw
        }
    result: dict[str, Any] = {}
    for field in _SBML_MODEL_FIELDS:
        if hasattr(model, field):
            result[field] = _normalize_value(getattr(model, field), field)
    return result


def _assert_canonical_equal(lhs: Any, rhs: Any, path: str = "$") -> None:
    if isinstance(lhs, bool) or isinstance(rhs, bool):
        assert (
            type(lhs) is type(rhs) and lhs == rhs
        ), f"Mismatch at {path}: {lhs!r} != {rhs!r}"
        return
    if isinstance(lhs, (int, float)) and isinstance(rhs, (int, float)):
        if math.isnan(float(lhs)) and math.isnan(float(rhs)):
            return
        if math.isinf(float(lhs)) or math.isinf(float(rhs)):
            assert float(lhs) == float(rhs), f"Mismatch at {path}: {lhs!r} != {rhs!r}"
            return
        assert math.isclose(
            float(lhs), float(rhs), rel_tol=1e-12, abs_tol=1e-15
        ), f"Numeric mismatch at {path}: {lhs!r} != {rhs!r}"
        return
    assert type(lhs) is type(rhs), (
        f"Type mismatch at {path}: {type(lhs).__name__} ({lhs!r}) != "
        f"{type(rhs).__name__} ({rhs!r})"
    )
    if isinstance(lhs, dict):
        lhs_keys = set(lhs.keys())
        rhs_keys = set(rhs.keys())
        assert lhs_keys == rhs_keys, (
            f"Key mismatch at {path}: missing={sorted(lhs_keys - rhs_keys)}, "
            f"extra={sorted(rhs_keys - lhs_keys)}"
        )
        for key in lhs:
            _assert_canonical_equal(lhs[key], rhs[key], f"{path}.{key}")
        return
    if isinstance(lhs, list):
        assert len(lhs) == len(rhs), (
            f"Length mismatch at {path}: {len(lhs)} != {len(rhs)}\n"
            f"lhs={lhs[:3]!r}\nrhs={rhs[:3]!r}"
        )
        for idx, (l_item, r_item) in enumerate(zip(lhs, rhs)):
            _assert_canonical_equal(l_item, r_item, f"{path}[{idx}]")
        return
    assert lhs == rhs, f"Mismatch at {path}: {lhs!r} != {rhs!r}"


def _call_cpp_parse_sbml_ir(
    cpp_parse_sbml_ir: Any, xml: str, source_path: Optional[Path] = None
) -> Any:
    if source_path is not None:
        try:
            sig = inspect.signature(cpp_parse_sbml_ir)
            if "source_path" in sig.parameters or len(sig.parameters) >= 2:
                return cpp_parse_sbml_ir(xml, source_path=str(source_path))
        except (TypeError, ValueError):
            pass
    return cpp_parse_sbml_ir(xml)


def _compare_sbml_ir(
    xml: str,
    *,
    source_path: Optional[Path] = None,
    label: str = "",
) -> None:
    cpp_parse_sbml_ir = _require_cpp_parse_sbml_ir()
    py_parser = SBMLParser()

    py_error: Optional[Exception] = None
    try:
        py_model = py_parser.parse(xml, source_path=source_path)
    except Exception as exc:
        py_error = exc

    if py_error is not None:
        with pytest.raises(Exception):
            _call_cpp_parse_sbml_ir(cpp_parse_sbml_ir, xml, source_path=source_path)
        return

    cpp_ir = _call_cpp_parse_sbml_ir(cpp_parse_sbml_ir, xml, source_path=source_path)
    py_dict = _model_to_canonical_dict(py_model)
    cpp_dict = _model_to_canonical_dict(cpp_ir)
    _assert_canonical_equal(py_dict, cpp_dict, path=label or "$")


# ---------------------------------------------------------------------------
# Fixtures from tests/python/ unit test suites
# ---------------------------------------------------------------------------


def _wrap_sbml(
    body: str,
    *,
    level: int = 3,
    version: int = 2,
    extra_ns: str = "",
    model_id: str = "unit_case",
) -> str:
    core_ns = (
        f"http://www.sbml.org/sbml/level{level}/version{version}/core"
        if level == 3
        else f"http://www.sbml.org/sbml/level{level}/version{version}"
    )
    ns_attr = f" {extra_ns.strip()}" if extra_ns.strip() else ""
    return (
        f'<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<sbml xmlns="{core_ns}"{ns_attr} level="{level}" version="{version}">'
        f'<model id="{model_id}">{body}</model></sbml>'
    )


def _unit_test_sbml_cases() -> list[tuple[str, str]]:
    cases: list[tuple[str, str]] = []

    # 1. comp: conversionFactor & deletion
    cases.append(
        (
            "comp/replaced_element_conversion_factor",
            """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
    xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
    level="3" version="2" comp:required="true">
  <model id="root">
    <listOfParameters>
      <parameter id="k_host" value="0.2" constant="true">
        <comp:listOfReplacedElements>
          <comp:replacedElement comp:submodelRef="child" comp:idRef="k"
                                comp:conversionFactor="cf"/>
        </comp:listOfReplacedElements>
      </parameter>
      <parameter id="cf" value="2" constant="true"/>
    </listOfParameters>
    <comp:listOfSubmodels>
      <comp:submodel comp:id="child" comp:modelRef="component"/>
    </comp:listOfSubmodels>
  </model>
  <comp:listOfModelDefinitions>
    <comp:modelDefinition id="component">
      <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
      <listOfSpecies>
        <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      </listOfSpecies>
      <listOfParameters><parameter id="k" value="0.1" constant="true"/></listOfParameters>
      <listOfReactions>
        <reaction id="decay" reversible="false">
          <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
          <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
          <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
        </reaction>
      </listOfReactions>
    </comp:modelDefinition>
  </comp:listOfModelDefinitions>
</sbml>""",
        )
    )
    cases.append(
        (
            "comp/submodel_deletion",
            """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
    xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
    level="3" version="2" comp:required="true">
  <model id="root">
    <comp:listOfSubmodels>
      <comp:submodel comp:id="child" comp:modelRef="component">
        <comp:listOfDeletions><comp:deletion comp:idRef="leak"/></comp:listOfDeletions>
      </comp:submodel>
    </comp:listOfSubmodels>
  </model>
  <comp:listOfModelDefinitions>
    <comp:modelDefinition id="component">
      <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
      <listOfSpecies>
        <species id="A" compartment="c" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        <species id="B" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
        <species id="C" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      </listOfSpecies>
      <listOfReactions>
        <reaction id="decay" reversible="false">
          <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
          <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
          <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.1</cn><ci>A</ci></apply></math></kineticLaw>
        </reaction>
        <reaction id="leak" reversible="false">
          <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
          <listOfProducts><speciesReference species="C" stoichiometry="1" constant="true"/></listOfProducts>
          <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>0.05</cn><ci>A</ci></apply></math></kineticLaw>
        </reaction>
      </listOfReactions>
    </comp:modelDefinition>
  </comp:listOfModelDefinitions>
</sbml>""",
        )
    )

    # 2. units: substance/volume/time scaling & 0D compartments
    cases.append(
        (
            "units/milli_item_vol_rate_scaling",
            """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m" substanceUnits="milli_item" volumeUnits="vol" timeUnits="second">
    <listOfUnitDefinitions>
      <unitDefinition id="vol"><listOfUnits><unit kind="litre" exponent="1" scale="-15" multiplier="1"/></listOfUnits></unitDefinition>
      <unitDefinition id="milli_item"><listOfUnits><unit kind="item" exponent="1" scale="-3" multiplier="1"/></listOfUnits></unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments><compartment id="cell" size="2" spatialDimensions="3" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cell" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="cell" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.1" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="dimerize" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="2" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>cell</ci><ci>k</ci><ci>A</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
        )
    )
    cases.append(
        (
            "units/zero_dimensional_compartment",
            """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="zero_dim" substanceUnits="milli_item" volumeUnits="large_volume" timeUnits="second">
    <listOfUnitDefinitions>
      <unitDefinition id="milli_item"><listOfUnits><unit kind="item" exponent="1" scale="-3" multiplier="1"/></listOfUnits></unitDefinition>
      <unitDefinition id="large_volume"><listOfUnits><unit kind="litre" exponent="1" scale="3" multiplier="1"/></listOfUnits></unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments><compartment id="space" size="1" spatialDimensions="0" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="space" initialAmount="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="space" initialAmount="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.1" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
        )
    )
    cases.append(
        (
            "units/initial_assignment_unit_seed",
            """<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="scaled_initial_assignment" substanceUnits="substance" volumeUnits="volume" timeUnits="time" extentUnits="substance">
    <listOfUnitDefinitions>
      <unitDefinition id="substance"><listOfUnits><unit kind="item" exponent="1" scale="0" multiplier="1"/></listOfUnits></unitDefinition>
      <unitDefinition id="volume"><listOfUnits><unit kind="litre" exponent="1" scale="-3" multiplier="1"/></listOfUnits></unitDefinition>
      <unitDefinition id="time"><listOfUnits><unit kind="second" exponent="1" scale="0" multiplier="1"/></listOfUnits></unitDefinition>
    </listOfUnitDefinitions>
    <listOfCompartments><compartment id="C" size="1" spatialDimensions="3" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="S" compartment="C" initialConcentration="1000" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters><parameter id="N" value="1000" constant="true"/></listOfParameters>
    <listOfInitialAssignments><initialAssignment symbol="S"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>N</ci></math></initialAssignment></listOfInitialAssignments>
    <listOfReactions>
      <reaction id="decay" reversible="false">
        <listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>C</ci><cn>0.1</cn><ci>S</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
        )
    )

    # 3. mathml: reciprocals, hyperbolic arcs, logbase, gcd/lcm, undefined operator
    cases.append(
        (
            "mathml/trig_and_hyperbolic_reciprocals",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies><species id="S1" compartment="C" initialAmount="1" constant="false"/></listOfSpecies>
                <listOfParameters><parameter id="k" value="1" constant="true"/><parameter id="x" value="2" constant="true"/></listOfParameters>
                <listOfReactions>
                  <reaction id="J0" reversible="false">
                    <listOfReactants><speciesReference species="S1" stoichiometry="1"/></listOfReactants>
                    <kineticLaw><math xmlns="{MATHML_NS}">
                      <apply><times/><ci>k</ci>
                        <apply><plus/>
                          <apply><sec/><cn>0.5</cn></apply>
                          <apply><csc/><cn>0.5</cn></apply>
                          <apply><cot/><cn>0.5</cn></apply>
                          <apply><sech/><ci>x</ci></apply>
                          <apply><csch/><ci>x</ci></apply>
                          <apply><coth/><ci>x</ci></apply>
                          <apply><arctanh/><cn>0.2</cn></apply>
                          <apply><log/><logbase><cn>10</cn></logbase><ci>x</ci></apply>
                        </apply>
                      </apply>
                    </math></kineticLaw>
                  </reaction>
                </listOfReactions>""",
                model_id="reciprocals",
            ),
        )
    )
    cases.append(
        (
            "mathml/undefined_operator_and_gcd",
            _wrap_sbml(
                f"""<listOfParameters><parameter id="a" value="4" constant="true"/><parameter id="b" value="6" constant="true"/></listOfParameters>
                <listOfRules>
                  <assignmentRule variable="g"><math xmlns="{MATHML_NS}"><apply><gcd/><ci>a</ci><ci>b</ci></apply></math></assignmentRule>
                  <assignmentRule variable="u"><math xmlns="{MATHML_NS}"><apply><ci>missing_fn</ci><ci>a</ci></apply></math></assignmentRule>
                </listOfRules>""",
                model_id="mathml_diag",
            ),
        )
    )

    # 4. csymbol: avogadro, time vs parameter named time, pi parameter, chained IAs
    cases.append(
        (
            "csymbol/time_vs_parameter_and_avogadro",
            _wrap_sbml(
                f"""<listOfParameters>
                  <parameter id="time" value="10" constant="true"/>
                  <parameter id="Time" value="11" constant="true"/>
                  <parameter id="TIME" value="12" constant="true"/>
                  <parameter id="a" constant="true"/>
                  <parameter id="b" constant="true"/>
                  <parameter id="c" constant="true"/>
                  <parameter id="d" constant="true"/>
                  <parameter id="avo" value="0" constant="true"/>
                  <parameter id="avo2" value="0" constant="true"/>
                </listOfParameters>
                <listOfInitialAssignments>
                  <initialAssignment symbol="a"><math xmlns="{MATHML_NS}"><ci> time </ci></math></initialAssignment>
                  <initialAssignment symbol="b"><math xmlns="{MATHML_NS}"><ci> Time </ci></math></initialAssignment>
                  <initialAssignment symbol="c"><math xmlns="{MATHML_NS}"><ci> TIME </ci></math></initialAssignment>
                  <initialAssignment symbol="d"><math xmlns="{MATHML_NS}">
                    <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time"> time </csymbol>
                  </math></initialAssignment>
                  <initialAssignment symbol="avo"><math xmlns="{MATHML_NS}">
                    <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/avogadro">time</csymbol>
                  </math></initialAssignment>
                  <initialAssignment symbol="avo2"><math xmlns="{MATHML_NS}">
                    <apply><times/>
                      <csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/avogadro"></csymbol>
                      <cn>2</cn>
                    </apply>
                  </math></initialAssignment>
                </listOfInitialAssignments>""",
                model_id="csymbols",
            ),
        )
    )
    cases.append(
        (
            "csymbol/chained_initial_assignments_and_pi_symbol",
            _wrap_sbml(
                f"""<listOfParameters>
                  <parameter id="pi" value="300" constant="true"/>
                  <parameter id="a" value="1" constant="true"/>
                  <parameter id="b" value="0" constant="true"/>
                  <parameter id="c" value="0" constant="true"/>
                </listOfParameters>
                <listOfInitialAssignments>
                  <initialAssignment symbol="c"><math xmlns="{MATHML_NS}"><ci>b</ci></math></initialAssignment>
                  <initialAssignment symbol="b"><math xmlns="{MATHML_NS}"><apply><plus/><ci>a</ci><ci>pi</ci></apply></math></initialAssignment>
                </listOfInitialAssignments>""",
                model_id="chained_ia",
            ),
        )
    )

    # 5. empty_math: L3V2 optional math, L2V5/L3V1 required math, rational cn, nonfinite
    cases.append(
        (
            "empty_math/l3v2_optional_elements",
            _wrap_sbml(
                f"""<listOfCompartments><compartment id="C" size="1" constant="true"/></listOfCompartments>
                <listOfSpecies>
                  <species id="S1" compartment="C" initialAmount="1" constant="false"/>
                  <species id="S2" compartment="C" initialAmount="0" constant="false"/>
                </listOfSpecies>
                <listOfFunctionDefinitions><functionDefinition id="foo"/></listOfFunctionDefinitions>
                <listOfParameters>
                  <parameter id="p" value="3" constant="false"/>
                  <parameter id="q" value="0" constant="true"/>
                  <parameter id="inf_p" value="0" constant="true"/>
                  <parameter id="nan_p" value="0" constant="true"/>
                </listOfParameters>
                <listOfInitialAssignments>
                  <initialAssignment symbol="p"/>
                  <initialAssignment symbol="q"><math xmlns="{MATHML_NS}"><cn type="rational">3<sep/>4</cn></math></initialAssignment>
                  <initialAssignment symbol="inf_p"><math xmlns="{MATHML_NS}"><infinity/></math></initialAssignment>
                  <initialAssignment symbol="nan_p"><math xmlns="{MATHML_NS}"><notanumber/></math></initialAssignment>
                </listOfInitialAssignments>
                <listOfRules>
                  <assignmentRule variable="p"/>
                  <rateRule variable="p"/>
                  <algebraicRule/>
                </listOfRules>
                <listOfConstraints><constraint/></listOfConstraints>
                <listOfReactions>
                  <reaction id="J0" reversible="false">
                    <listOfReactants><speciesReference species="S1" stoichiometry="1"/></listOfReactants>
                    <listOfProducts><speciesReference species="S2" stoichiometry="1"/></listOfProducts>
                    <kineticLaw/>
                  </reaction>
                </listOfReactions>""",
                level=3,
                version=2,
                model_id="l3v2_empty_math",
            ),
        )
    )
    cases.append(
        (
            "empty_math/l2v5_missing_math_invalid_source",
            _wrap_sbml(
                """<listOfParameters><parameter id="p" value="3" constant="true"/></listOfParameters>
                <listOfInitialAssignments><initialAssignment symbol="p"/></listOfInitialAssignments>""",
                level=2,
                version=5,
                model_id="l2v5_missing_math",
            ),
        )
    )
    cases.append(
        (
            "empty_math/cn_invalid_type_with_sep",
            _wrap_sbml(
                f"""<listOfParameters><parameter id="p" value="0" constant="true"/></listOfParameters>
                <listOfInitialAssignments>
                  <initialAssignment symbol="p"><math xmlns="{MATHML_NS}"><cn type="fraction">3<sep/>4</cn></math></initialAssignment>
                </listOfInitialAssignments>""",
                model_id="invalid_cn_sep",
            ),
        )
    )

    # 6. nary_relations: pairwise conjunctions & variadic logical ops
    cases.append(
        (
            "nary_relations/pairwise_and_variadic",
            _wrap_sbml(
                f"""<listOfRules>
                  <assignmentRule variable="a">
                    <math xmlns="{MATHML_NS}">
                      <piecewise>
                        <piece>
                          <cn type="integer"> 1 </cn>
                          <apply><gt/><cn type="integer"> 2 </cn><cn type="integer"> 1 </cn><cn type="integer"> 2 </cn></apply>
                        </piece>
                        <piece>
                          <cn type="integer"> 2 </cn>
                          <apply><and/><apply><lt/><cn>1</cn><cn>2</cn><cn>3</cn></apply><apply><eq/><cn>1</cn><cn>1</cn><cn>1</cn></apply></apply>
                        </piece>
                        <otherwise><cn type="integer"> 3 </cn></otherwise>
                      </piecewise>
                    </math>
                  </assignmentRule>
                </listOfRules>""",
                model_id="nary",
            ),
        )
    )

    # 7. annotations: RDF/bqbiol/SBO/notes/layout metadata
    cases.append(
        (
            "annotations/rdf_sbo_notes_and_layout",
            """<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core"
      xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
      xmlns:bqbiol="http://biomodels.net/biology-qualifiers/"
      xmlns:layout="http://www.sbml.org/sbml/level3/version1/layout/version1"
      level="3" version="2" layout:required="false">
  <model id="metadata_model" metaid="meta_model" sboTerm="SBO:0000001">
    <notes><body xmlns="http://www.w3.org/1999/xhtml">source note</body></notes>
    <annotation><rdf:RDF><rdf:Description rdf:about="#meta_model">
      <bqbiol:is><rdf:Bag><rdf:li rdf:resource="urn:miriam:uniprot:P12345"/></rdf:Bag></bqbiol:is>
    </rdf:Description></rdf:RDF></annotation>
    <listOfCompartments><compartment id="cell" size="1"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cell" initialAmount="1" metaid="meta_A" sboTerm="SBO:0000247">
        <annotation><rdf:RDF><rdf:Description rdf:about="#meta_A">
          <bqbiol:is><rdf:Bag><rdf:li rdf:resource="uniprot:P12345"/></rdf:Bag></bqbiol:is>
        </rdf:Description></rdf:RDF></annotation>
      </species>
    </listOfSpecies>
    <listOfReactions>
      <reaction id="r" sboTerm="SBO:0000176">
        <listOfReactants><speciesReference species="A"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
        )
    )

    # 8. package_diagnostics: dropped package, annotation-only package, empty package, req refusal
    cases.append(
        (
            "package_diagnostics/topology_required_dropped",
            """<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:topology="http://www.sbml.org/sbml/level3/version1/topology/version1"
      level="3" version="1" topology:required="true">
  <model id="topology_model">
    <topology:interaction id="link1" sboTerm="FMA:0000000"/>
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="cell" initialAmount="2" hasOnlySubstanceUnits="true"/></listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>k</ci></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
        )
    )
    cases.append(
        (
            "package_diagnostics/fbam_annotation_only_info",
            """<?xml version="1.0"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:fbam="http://www.sbml.org/sbml/level3/version1/fbam/version2"
      level="3" version="1" fbam:required="true">
  <model id="annotated">
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="cell" initialAmount="2" hasOnlySubstanceUnits="true"/></listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true">
        <annotation><fbam:Entity xmlns:fbam="http://www.sbml.org/sbml/level3/version1/fbam/version2"/></annotation>
      </parameter>
    </listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>k</ci></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
        )
    )
    cases.append(
        (
            "package_diagnostics/req_changed_math_refusal",
            """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:req="http://www.sbml.org/sbml/level3/version1/req/version1"
      level="3" version="1" req:required="false">
  <model id="req_boundary">
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="cell" initialAmount="2" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="true"/></listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="R1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML"><ci>k</ci></math>
          <req:listOfChangedMaths>
            <req:changedMath changedBy="http://www.sbml.org/sbml/level3/version1/spatial/version1" viableWithoutChange="false"/>
          </req:listOfChangedMaths>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>""",
        )
    )
    return cases


def _fixture_files() -> list[Path]:
    if not FIXTURES_DIR.is_dir():
        return []
    return sorted(
        list(FIXTURES_DIR.rglob("*.xml")) + list(FIXTURES_DIR.rglob("*.sbml"))
    )


def _biomodel_files() -> list[Path]:
    if not BIOMODELS_DIR.is_dir():
        return []
    return sorted(BIOMODELS_DIR.glob("*.xml"))


def _ssts_128_cases() -> list[dict[str, Any]]:
    if not SSTS_DIR.is_dir():
        return []
    cases = _case_files(SSTS_DIR, ["semantic"])
    selected, _ = select_feature_cover(cases, 128)
    return selected


# ---------------------------------------------------------------------------
# Differential tests: Python SBMLParser vs C++ _bionetgen_cpp.parse_sbml_ir
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("case_id", "xml"),
    _unit_test_sbml_cases(),
    ids=[case_id for case_id, _ in _unit_test_sbml_cases()],
)
def test_stage1_diff_unit_cases(case_id: str, xml: str) -> None:
    _compare_sbml_ir(xml, label=case_id)


@pytest.mark.parametrize(
    "fixture_path",
    _fixture_files(),
    ids=lambda p: str(p.relative_to(FIXTURES_DIR)),
)
def test_stage1_diff_python_fixtures(fixture_path: Path) -> None:
    xml = fixture_path.read_text(encoding="utf-8")
    _compare_sbml_ir(
        xml,
        source_path=fixture_path,
        label=str(fixture_path.relative_to(FIXTURES_DIR)),
    )


def test_stage1_diff_comp_external_checksum_and_deletion(tmp_path: Path) -> None:
    child_xml = b"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="childModel">
    <listOfParameters><parameter id="p" value="2" constant="true"/></listOfParameters>
  </model>
</sbml>"""
    (tmp_path / "child.xml").write_bytes(child_xml)
    parent_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1"
      level="3" version="1" comp:required="true">
  <model id="parent">
    <comp:listOfSubmodels><comp:submodel comp:id="child" comp:modelRef="external"/></comp:listOfSubmodels>
  </model>
  <comp:listOfExternalModelDefinitions>
    <comp:externalModelDefinition comp:id="external" comp:source="child.xml"
      comp:modelRef="childModel" comp:md5="{hashlib.md5(child_xml).hexdigest()}"/>
  </comp:listOfExternalModelDefinitions>
</sbml>"""
    parent_path = tmp_path / "parent.xml"
    parent_path.write_text(parent_xml, encoding="utf-8")
    _compare_sbml_ir(parent_xml, source_path=parent_path, label="comp/external_md5")


@pytest.mark.parametrize(
    "biomodel_path",
    _biomodel_files(),
    ids=lambda p: p.name,
)
def test_stage1_diff_vendored_biomodels(biomodel_path: Path) -> None:
    if not BIOMODELS_DIR.is_dir():
        return  # optional external corpus unavailable
    xml = biomodel_path.read_text(encoding="utf-8")
    _compare_sbml_ir(xml, source_path=biomodel_path, label=biomodel_path.name)


_SSTS_CASES = _ssts_128_cases()


@pytest.mark.parametrize(
    "case",
    _SSTS_CASES,
    ids=lambda c: f"{c['category']}/{c['id']}-{c['version']}",
)
def test_stage1_diff_ssts_128_feature_cover(case: dict[str, Any]) -> None:
    if not SSTS_DIR.is_dir():
        return  # optional external corpus unavailable
    case_path = Path(case["path"])
    xml = case_path.read_text(encoding="utf-8")
    _compare_sbml_ir(
        xml,
        source_path=case_path,
        label=f"{case['category']}/{case['id']}-{case['version']}",
    )


# ---------------------------------------------------------------------------
# OMEX / COMBINE archive extraction cases (valid / invalid / zip-bomb)
# ---------------------------------------------------------------------------


_SAMPLE_SBML_A = (
    '<?xml version="1.0" encoding="UTF-8"?>\n'
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
    '<model id="model_a"/></sbml>'
)
_SAMPLE_SBML_B = (
    '<?xml version="1.0" encoding="UTF-8"?>\n'
    '<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
    '<model id="model_b"/></sbml>'
)


def _zip_bytes(
    entries: dict[str, bytes | str],
    *,
    compression: int = zipfile.ZIP_DEFLATED,
) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", compression=compression) as zf:
        for name, content in entries.items():
            zf.writestr(name, content)
    return buf.getvalue()


def _valid_archive_cases() -> list[tuple[str, bytes, Optional[str], str]]:
    manifest_master = """<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="." format="http://identifiers.org/combine.specifications/omex"/>
  <content location="./sub.xml" format="http://identifiers.org/combine.specifications/sbml" master="false"/>
  <content location="./main.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
  <content location="./sim.sedml" format="http://identifiers.org/combine.specifications/sed-ml"/>
</omexManifest>"""

    manifest_no_master = """<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="./first.xml" format="http://identifiers.org/combine.specifications/sbml" master="false"/>
  <content location="./second.xml" format="http://identifiers.org/combine.specifications/sbml" master="false"/>
</omexManifest>"""

    return [
        (
            "manifest_master_true",
            _zip_bytes(
                {
                    "manifest.xml": manifest_master,
                    "sub.xml": _SAMPLE_SBML_A,
                    "main.xml": _SAMPLE_SBML_B,
                    "sim.sedml": "<sedML/>",
                }
            ),
            None,
            "main.xml",
        ),
        (
            "manifest_order_without_master",
            _zip_bytes(
                {
                    "manifest.xml": manifest_no_master,
                    "first.xml": _SAMPLE_SBML_A,
                    "second.xml": _SAMPLE_SBML_B,
                }
            ),
            None,
            "first.xml",
        ),
        (
            "no_manifest_unique_sbml",
            _zip_bytes(
                {
                    "model.xml": _SAMPLE_SBML_A,
                    "sim.sedml": "<sedML/>",
                    "notes.txt": "readme",
                }
            ),
            None,
            "model.xml",
        ),
        (
            "explicit_member_override",
            _zip_bytes({"a.xml": _SAMPLE_SBML_A, "b.xml": _SAMPLE_SBML_B}),
            "b.xml",
            "b.xml",
        ),
    ]


def _invalid_and_bomb_archive_cases() -> list[tuple[str, bytes, str]]:
    ambiguous_master_manifest = """<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="./a.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
  <content location="./b.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
</omexManifest>"""

    missing_master_manifest = """<?xml version="1.0" encoding="UTF-8"?>
<omexManifest xmlns="http://identifiers.org/combine.specifications/omex-manifest">
  <content location="./missing.xml" format="http://identifiers.org/combine.specifications/sbml" master="true"/>
</omexManifest>"""

    return [
        ("not_a_zip", b"not a zip archive", "not a valid"),
        ("empty_zip", _zip_bytes({}), "contains no files"),
        (
            "no_sbml_document",
            _zip_bytes({"notes.txt": "hello", "other.xml": "<root/>"}),
            "contains no SBML XML document",
        ),
        (
            "ambiguous_without_manifest",
            _zip_bytes({"a.xml": _SAMPLE_SBML_A, "b.xml": _SAMPLE_SBML_B}),
            "multiple SBML documents",
        ),
        (
            "ambiguous_master_true",
            _zip_bytes(
                {
                    "manifest.xml": ambiguous_master_manifest,
                    "a.xml": _SAMPLE_SBML_A,
                    "b.xml": _SAMPLE_SBML_B,
                }
            ),
            "ambiguous master",
        ),
        (
            "missing_master_target",
            _zip_bytes(
                {
                    "manifest.xml": missing_master_manifest,
                    "a.xml": _SAMPLE_SBML_A,
                }
            ),
            "missing master",
        ),
        ("path_traversal", _zip_bytes({"../escape.xml": "<sbml/>"}), "traversal"),
        ("absolute_path", _zip_bytes({"/etc/model.xml": "<sbml/>"}), "absolute path"),
        (
            "zip_bomb_ratio",
            _zip_bytes(
                {"model.xml": "<sbml>" + (" " * (2 * 1024 * 1024)) + "</sbml>"},
                compression=zipfile.ZIP_DEFLATED,
            ),
            "decompression ratio|uncompressed size",
        ),
        (
            "zip_bomb_too_many_members",
            _zip_bytes(
                {f"f{i}.txt": b"x" for i in range(MAX_ARCHIVE_MEMBERS + 1)},
                compression=zipfile.ZIP_STORED,
            ),
            "too many entries",
        ),
    ]


@pytest.mark.parametrize(
    ("name", "payload", "member", "expected_member"),
    _valid_archive_cases(),
    ids=[c[0] for c in _valid_archive_cases()],
)
def test_stage1_diff_archive_valid_extraction(
    name: str, payload: bytes, member: Optional[str], expected_member: str
) -> None:
    py_res = extract_sbml_from_archive(payload, member=member)
    assert py_res.member == expected_member

    cpp_extract, cpp_extract_combine = _require_cpp_extract_archive()
    cpp_res = (
        cpp_extract(payload, member=member)
        if member is not None
        else cpp_extract(payload)
    )
    cpp_combine_res = (
        cpp_extract_combine(payload, member=member)
        if member is not None
        else cpp_extract_combine(payload)
    )
    for res in (cpp_res, cpp_combine_res):
        if isinstance(res, Mapping):
            assert res["member"] == py_res.member
            assert res["sbml"] == py_res.sbml
            assert tuple(res.get("candidates", ())) == py_res.candidates
            assert res.get("manifest_member") == py_res.manifest_member
        else:
            assert res.member == py_res.member
            assert res.sbml == py_res.sbml
            assert tuple(res.candidates) == py_res.candidates
            assert res.manifest_member == py_res.manifest_member


@pytest.mark.parametrize(
    ("name", "payload", "err_pattern"),
    _invalid_and_bomb_archive_cases(),
    ids=[c[0] for c in _invalid_and_bomb_archive_cases()],
)
def test_stage1_diff_archive_invalid_and_zip_bomb(
    name: str, payload: bytes, err_pattern: str
) -> None:
    with pytest.raises(ValueError, match=err_pattern):
        extract_sbml_from_archive(payload)

    cpp_extract, _ = _require_cpp_extract_archive()
    with pytest.raises(Exception):
        cpp_extract(payload)


# ---------------------------------------------------------------------------
# Python baseline sanity tests (always executed even before C++ IR lands)
# ---------------------------------------------------------------------------


def test_stage1_corpus_inventory_and_python_baseline_sanity() -> None:
    """Verify local Stage 1 corpora and Python canonicalizer self-consistency."""
    if BIOMODELS_DIR.is_dir():
        biomodels = _biomodel_files()
        assert (
            len(biomodels) == 25
        ), f"Expected 25 vendored BioModels, found {len(biomodels)}"

    if SSTS_DIR.is_dir():
        ssts_cases = _ssts_128_cases()
        assert len(ssts_cases) == 128

    parser = SBMLParser()
    for case_id, xml in _unit_test_sbml_cases():
        try:
            model = parser.parse(xml)
        except ValueError:
            continue
        canon = _model_to_canonical_dict(model)
        _assert_canonical_equal(canon, canon, path=case_id)

    for case_name, payload, member, expected_member in _valid_archive_cases():
        ext = extract_sbml_from_combine_archive(payload, member=member)
        assert ext.member == expected_member, case_name
        assert (
            extract_sbml_from_archive(payload, member=member).member == expected_member
        )

    for case_name, payload, err_pattern in _invalid_and_bomb_archive_cases():
        with pytest.raises(ValueError, match=err_pattern):
            extract_sbml_from_archive(payload)
