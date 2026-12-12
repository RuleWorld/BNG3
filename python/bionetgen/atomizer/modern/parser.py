"""Pure-XML SBML parser for the Playground-derived atomizer.

The parser deliberately accepts SBML as a string, matching the
Playground implementation while keeping the modern path independent of the
optional and platform-sensitive libSBML SWIG bindings.
"""

from __future__ import annotations

import math
import hashlib
import re
import base64
import ast
import copy
import xml.etree.ElementTree as ET
from collections import OrderedDict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set
from urllib.parse import unquote, urlsplit

from .types import (
    AnnotationInfo,
    SBMLEvent,
    SBMLCompartment,
    SBMLFunctionDefinition,
    SBMLInitialAssignment,
    SBMLKineticLaw,
    SBMLModel,
    coerce_import_warning,
    SBMLModifierSpeciesReference,
    SBMLMultiComponentMap,
    SBMLParameter,
    SBMLReaction,
    SBMLRule,
    SBMLSpecies,
    SBMLSpeciesReference,
    is_ghost_empty_set,
    standardize_name as _raw_standardize_name,
)

standardize_name = lru_cache(maxsize=65536)(_raw_standardize_name)
from .arrays import flatten_arrays_package, has_arrays_constructs
from .multi import parse_multi_package
from .metadata import (
    METADATA_PACKAGE_NAMES,
    extract_package_metadata,
    recover_package_metadata_from_payload,
)
from .units import apply_unit_scaling
from .helpers import logger, clone_ast
from .events import complement_negated_comparison
from .fast_reactions import lower_fast_reactions
from .math_builtins import (
    MATH_BUILTIN_BY_MATHML,
    MATH_BUILTIN_BY_NAME,
    evaluate_math_builtin,
    format_number,
    math_builtin_formula,
)


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _children(element: Any, name: str) -> Iterable[Any]:
    return (child for child in list(element) if _local_name(child.tag) == name)


def _first_child(element: Any, name: str) -> Optional[Any]:
    return next(iter(_children(element, name)), None)


def _attribute(element: Any, name: str, default: Any = None) -> Any:
    for key, value in getattr(element, "attrib", {}).items():
        if key == name or key.rsplit("}", 1)[-1] == name:
            return value
    return default


def _float(value: Any, default: float = 0.0) -> float:
    try:
        result = float(value)
        return result if math.isfinite(result) else default
    except (TypeError, ValueError):
        return default


def _declared_value(value: Any, default: float = 0.0) -> float:
    """Return a declared attribute value, keeping a non-finite declaration.

    SBML's ``double`` type admits ``INF``, ``-INF`` and ``NaN`` (SBML Level 3
    Version 2 Core, Sec. 3.1.5 "Type double"). Replacing a non-finite
    declaration with a finite number here would make the model disagree with
    its source before BNGL generation.
    """

    if value is None:
        return default
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _bool(value: Any, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes"}


def _math_element_is_optional(level: Optional[int], version: Optional[int]) -> bool:
    """Report whether the ``math`` element may be omitted on an SBML construct.

    SBML Level 3 Version 2 Core relaxed the ``math`` element from required to
    optional on ``InitialAssignment`` (Sec. 4.8.3), ``Rule`` (Sec. 4.9.1),
    ``FunctionDefinition`` (Sec. 4.3.2), ``KineticLaw`` (Sec. 4.11.5), and
    ``Constraint`` (Sec. 4.10.1), and gave each construct a defined meaning
    when the element is absent. An absent constraint math imposes no
    restriction on model behavior. In SBML Level 2 and Level 3 Version 1 the
    element is required, so a document that omits it does not conform to the
    specification.
    """

    return level == 3 and version is not None and version >= 2


# SBML Level 3 Version 2 Core fixes the value of the built-in ``avogadro``
# csymbol at 6.02214179e+23 and requires every reader to use exactly that
# number ("all software reading models expressed in this version of SBML
# Level 3 should always use the value of Avogadro's constant given above").
# The symbol is dimensionless, so it lowers to a literal rather than to
# BNGL's ``__Avogadro__``, which is BNG's molecule-count factor and is 1.
_SBML_AVOGADRO_VALUE = 6.02214179e23

# The ``definitionURL`` of a MathML ``csymbol`` identifies the symbol; the
# element's text is only a display label and may be empty, wrong, or shadow
# another symbol.  SBML defines exactly these four URIs.
_SBML_CSYMBOL_URLS = {
    "symbols/time": "time",
    "symbols/avogadro": "avogadro",
    "symbols/delay": "delay",
    "symbols/rateof": "rateOf",
    "symbols/distrib/normal": "distrib_normal",
    "symbols/distrib/uniform": "distrib_uniform",
    "symbols/distrib/bernoulli": "distrib_bernoulli",
    "symbols/distrib/binomial": "distrib_binomial",
    "symbols/distrib/cauchy": "distrib_cauchy",
    "symbols/distrib/chisquare": "distrib_chisquare",
    "symbols/distrib/exponential": "distrib_exponential",
    "symbols/distrib/gamma": "distrib_gamma",
    "symbols/distrib/laplace": "distrib_laplace",
    "symbols/distrib/lognormal": "distrib_lognormal",
    "symbols/distrib/poisson": "distrib_poisson",
    "symbols/distrib/rayleigh": "distrib_rayleigh",
}

# The SBML ``time`` csymbol denotes the current simulation time, and its
# spelling is also a legal SBML SId: a model may declare a parameter whose
# id is ``time`` (SBML Level 3 Version 2 Core, Sec. 3.1.7 "Type SId" defines
# no reserved SIds, and Sec. 3.4.6 "Use of csymbol elements in MathML
# expressions in SBML" defines the ``time`` csymbol in the MathML namespace
# only).  The MathML reader therefore spells the csymbol with a token that no
# model symbol can use, so that a ``<ci>`` reference to a parameter named
# ``time`` and a ``<csymbol>`` reference to the simulation time stay
# distinguishable.  ``_normalize_formula_identifiers`` maps the token back to
# the plain ``time`` spelling once the ``<ci>`` references have been resolved.
_SBML_CSYMBOL_TIME = "__sbml_csymbol_time__"

# Function names that carry no free symbol, so an expression that mentions one
# is not dependent on an unknown model quantity.  The MathML built-ins come
# from the shared table so that the set of names the evaluator understands and
# the set the writer lowers cannot drift apart.
_INTRINSIC_FUNCTIONS = (
    frozenset(
        {
            "and",
            "gcd",
            "if",
            "lcm",
            "max",
            "min",
            "not",
            "or",
            "distrib_normal",
            "distrib_uniform",
            "distrib_bernoulli",
            "distrib_binomial",
            "distrib_cauchy",
            "distrib_chisquare",
            "distrib_exponential",
            "distrib_gamma",
            "distrib_laplace",
            "distrib_lognormal",
            "distrib_poisson",
            "distrib_rayleigh",
        }
    )
    | frozenset(MATH_BUILTIN_BY_NAME)
    | frozenset(MATH_BUILTIN_BY_MATHML)
)

# An identifier that is not part of a numeric literal.  Scientific notation
# (``6.02214179e+23``) must not be read as the symbol ``e``.
_IDENTIFIER_PATTERN = re.compile(
    r"(?<![A-Za-z0-9_.$])[A-Za-z_][A-Za-z0-9_]*(?![A-Za-z0-9_])"
)


# The SBML ``time`` csymbol is the simulation clock, not a model symbol: its
# ``definitionURL`` identifies it and its text is only a display label.  A model
# may nevertheless declare a parameter called ``time``, and the identifier
# rewrite that maps source spellings onto canonical ids would retarget the
# csymbol onto that parameter.  The MathML conversion therefore renders the
# csymbol with this token, which no identifier rewrite can match, and the
# clock spelling is restored once the rewrite is done.
_TIME_CSYMBOL_TOKEN = "__sbml_time_csymbol__"


def _csymbol_kind(element: Any) -> str:
    """Return the SBML symbol a ``csymbol`` element denotes.

    The ``definitionURL`` decides; the element text is ignored because SBML
    only requires the URL and permits an empty or unrelated text body.
    """

    definition_url = str(_attribute(element, "definitionURL", "") or "").lower()
    for needle, kind in _SBML_CSYMBOL_URLS.items():
        if needle in definition_url:
            return kind
    return ""


def _formula_from_math(math_node: Any, libsbml: Any) -> str:
    if math_node is None:
        return ""
    try:
        formula = libsbml.formulaToString(math_node)
    except Exception:
        formula = ""
    if formula:
        return str(formula).strip()
    return ""


def _mathml_text(element: Optional[Any]) -> str:
    if element is None:
        return ""
    return "".join(element.itertext()).strip()


def _raw_child_xml(element: Optional[Any], name: str) -> str:
    """Serialize source metadata children without treating them as kinetics."""

    if element is None:
        return ""
    values = [
        ET.tostring(child, encoding="unicode") for child in _children(element, name)
    ]
    return "\n".join(value.strip() for value in values if value.strip())


def _source_metadata(element: Optional[Any]) -> Dict[str, Any]:
    if element is None:
        return {
            "metaid": None,
            "sbo_term": None,
            "notes_xml": "",
            "annotation_xml": "",
        }
    return {
        "metaid": _attribute(element, "metaid"),
        "sbo_term": _attribute(element, "sboTerm"),
        "notes_xml": _raw_child_xml(element, "notes"),
        "annotation_xml": _raw_child_xml(element, "annotation"),
    }


def _source_metadata_payload(element: Optional[Any]) -> str:
    """Read the optional opaque metadata annotation emitted by BNG3."""

    annotation = _first_child(element, "annotation") if element is not None else None
    if annotation is None:
        return ""
    for candidate in annotation.iter():
        if _local_name(getattr(candidate, "tag", "")) != "sourceMetadata":
            continue
        tag = str(getattr(candidate, "tag", ""))
        namespace = tag[1:].split("}", 1)[0] if tag.startswith("{") else ""
        if namespace and namespace != "https://bionetgen.org/sbml":
            continue
        value = "".join(candidate.itertext()).strip()
        if str(_attribute(candidate, "encoding", "")).lower() == "base64":
            try:
                return base64.b64decode(value, validate=True).decode("utf-8")
            except (ValueError, UnicodeDecodeError):
                return ""
        return value
    return ""


def _declared_package_uris(sbml_string: str) -> Dict[str, str]:
    """Extract package namespace declarations, including empty packages."""

    result: Dict[str, str] = OrderedDict()
    pattern = re.compile(
        r"xmlns(?::[A-Za-z0-9_]+)?\s*=\s*['\"]"
        r"(https?://www\.sbml\.org/sbml/level3/version\d+/"
        r"([a-z][a-z0-9_]*)/version\d+)['\"]",
        re.IGNORECASE,
    )
    for match in pattern.finditer(sbml_string):
        result[match.group(2).lower()] = match.group(1)
    return result


def _has_comp_constructs(sbml_string: str) -> bool:
    """Return whether a document contains comp elements beyond declarations."""
    comp_namespace = _declared_package_uris(sbml_string).get("comp")
    if not comp_namespace:
        return False
    try:
        root = ET.fromstring(sbml_string)
    except ET.ParseError:
        return False
    prefix = f"{{{comp_namespace}}}"
    return any(element.tag.startswith(prefix) for element in root.iter())


def _flatten_simple_inline_comp(sbml_string: str) -> Optional[str]:
    """Flatten a single inline comp submodel using only the XML standard library."""
    try:
        root = ET.fromstring(sbml_string)
    except ET.ParseError:
        return None
    core_namespace = root.tag[1:].split("}", 1)[0] if root.tag.startswith("{") else ""
    comp_namespace = _declared_package_uris(sbml_string).get("comp")
    if not core_namespace or not comp_namespace:
        return None
    comp_tag = lambda name: f"{{{comp_namespace}}}{name}"
    core_tag = lambda name: f"{{{core_namespace}}}{name}"
    model = next((e for e in list(root) if e.tag == core_tag("model")), None)
    definitions = [e for e in root.iter() if e.tag == comp_tag("modelDefinition")]
    if model is None or len(definitions) != 1:
        return None
    submodels_list = next(
        (e for e in list(model) if e.tag == comp_tag("listOfSubmodels")), None
    )
    if submodels_list is None or len(list(submodels_list)) != 1:
        return None
    submodel = list(submodels_list)[0]
    submodel_id = submodel.get(comp_tag("id"))
    if (
        submodel.tag != comp_tag("submodel")
        or not submodel_id
        or submodel.get(comp_tag("modelRef")) != definitions[0].get("id")
        or set(submodel.attrib) != {comp_tag("id"), comp_tag("modelRef")}
        or list(submodel)
    ):
        return None
    if any(
        child is not submodels_list
        and child.tag not in {core_tag("notes"), core_tag("annotation")}
        for child in list(model)
    ):
        return None
    definition = definitions[0]
    allowed_lists = {
        "listOfCompartments",
        "listOfSpecies",
        "listOfParameters",
        "listOfReactions",
    }
    if any(_local_name(child.tag) not in allowed_lists for child in list(definition)):
        return None
    if any(
        _local_name(element.tag) in {"listOfSubmodels", "listOfPorts"}
        for element in definition.iter()
    ):
        return None
    # Local kinetic-law parameters and function definitions need separate
    # scoping rules; leave those models to libSBML's general comp flattener.
    if any(
        _local_name(element.tag) in {"listOfLocalParameters"}
        for element in definition.iter()
    ) or any(
        _local_name(element.tag) in {"parameter", "localParameter"}
        for kinetic_law in definition.iter()
        if _local_name(kinetic_law.tag) == "kineticLaw"
        for element in kinetic_law.iter()
    ):
        return None

    # The child model conversionFactor is the default for each species in the
    # child. Once flattened, that Model no longer exists; carry the default
    # onto species that do not override it before renaming identifiers.
    child_conversion = definition.get("conversionFactor")
    if child_conversion:
        for element in definition.iter(core_tag("species")):
            if element.get("conversionFactor") is None:
                element.set("conversionFactor", child_conversion)

    identifiers: Dict[str, str] = {}
    for element in definition.iter():
        identifier = element.get("id")
        if identifier:
            if identifier in identifiers:
                return None
            identifiers[identifier] = f"{submodel_id}__{identifier}"
    for element in definition.iter():
        if element.get("id") in identifiers:
            element.set("id", identifiers[element.get("id")])
        for attribute in (
            "compartment",
            "species",
            "variable",
            "symbol",
            "units",
            "conversionFactor",
        ):
            value = element.get(attribute)
            if value in identifiers:
                element.set(attribute, identifiers[value])
        if _local_name(element.tag) == "ci" and element.text:
            symbol = element.text.strip()
            if symbol in identifiers:
                element.text = identifiers[symbol]

    for child in list(definition):
        target = next(
            (e for e in list(model) if e.tag == core_tag(_local_name(child.tag))),
            None,
        )
        if target is None:
            target = ET.Element(core_tag(_local_name(child.tag)))
            model.append(target)
        for item in list(child):
            target.append(copy.deepcopy(item))

    model.remove(submodels_list)
    for element in list(root):
        if element.tag in {
            comp_tag("listOfModelDefinitions"),
            comp_tag("modelDefinition"),
        }:
            root.remove(element)
    for attribute in list(root.attrib):
        if attribute.startswith(f"{{{comp_namespace}}}"):
            del root.attrib[attribute]
    ET.register_namespace("", core_namespace)
    return ET.tostring(root, encoding="unicode")


def _flatten_simple_external_comp(
    sbml_string: str, source_path: Optional[Path]
) -> Optional[str]:
    """Flatten one safe, source-relative external comp model using XML only."""
    if source_path is None:
        return None
    try:
        root = ET.fromstring(sbml_string)
    except ET.ParseError:
        return None
    core_namespace = root.tag[1:].split("}", 1)[0] if root.tag.startswith("{") else ""
    comp_namespace = _declared_package_uris(sbml_string).get("comp")
    if not core_namespace or not comp_namespace:
        return None
    comp_tag = lambda name: f"{{{comp_namespace}}}{name}"
    core_tag = lambda name: f"{{{core_namespace}}}{name}"
    model = next((e for e in list(root) if e.tag == core_tag("model")), None)
    if model is None:
        return None
    submodels_list = next(
        (e for e in list(model) if e.tag == comp_tag("listOfSubmodels")), None
    )
    external_lists = [
        e for e in list(root) if e.tag == comp_tag("listOfExternalModelDefinitions")
    ]
    if (
        submodels_list is None
        or len(list(submodels_list)) != 1
        or len(external_lists) != 1
    ):
        return None
    submodel = list(submodels_list)[0]
    external_definitions = list(external_lists[0])
    if len(external_definitions) != 1:
        return None
    external = external_definitions[0]
    submodel_id = submodel.get(comp_tag("id"))
    external_id = external.get(comp_tag("id"))
    if (
        submodel.tag != comp_tag("submodel")
        or external.tag != comp_tag("externalModelDefinition")
        or not submodel_id
        or not external_id
        or submodel.get(comp_tag("modelRef")) != external_id
        or external.get(comp_tag("modelRef")) is None
        or set(submodel.attrib) != {comp_tag("id"), comp_tag("modelRef")}
        or len(list(submodel)) > 1
        or any(child.tag != comp_tag("listOfDeletions") for child in list(submodel))
        or any(
            child is not submodels_list
            and child.tag not in {core_tag("notes"), core_tag("annotation")}
            for child in list(model)
        )
    ):
        return None
    deleted_reaction_ids: List[str] = []
    deleted_core_rule_metaids: List[str] = []
    deletions_lists = [
        child for child in list(submodel) if child.tag == comp_tag("listOfDeletions")
    ]
    if deletions_lists:
        deletion_elements = list(deletions_lists[0])
        if not deletion_elements:
            return None
        benign_deletion_attrs = {
            comp_tag("id"),
            comp_tag("name"),
            "metaid",
            "sboTerm",
        }
        for deletion in deletion_elements:
            if deletion.tag != comp_tag("deletion") or list(deletion):
                return None
            semantic_attrs = set(deletion.attrib) - benign_deletion_attrs
            reaction_id = deletion.get(comp_tag("idRef"))
            initial_assignment_metaid = deletion.get(comp_tag("metaIdRef"))
            if reaction_id and semantic_attrs == {comp_tag("idRef")}:
                deleted_reaction_ids.append(reaction_id)
            elif initial_assignment_metaid and semantic_attrs == {
                comp_tag("metaIdRef")
            }:
                deleted_core_rule_metaids.append(initial_assignment_metaid)
            else:
                return None
        if len(set(deleted_reaction_ids)) != len(deleted_reaction_ids):
            return None
        if len(set(deleted_core_rule_metaids)) != len(deleted_core_rule_metaids):
            return None
    source = str(external.get(comp_tag("source"), "")).strip()
    parsed = urlsplit(source)
    if parsed.scheme not in {"", "file"} or parsed.netloc not in {"", "localhost"}:
        return None
    reference = unquote(parsed.path)
    if not reference:
        return None
    source_path = source_path.expanduser().resolve()
    referenced_path = Path(reference)
    if not referenced_path.is_absolute():
        referenced_path = source_path.parent / referenced_path
    referenced_path = referenced_path.resolve()
    try:
        referenced_path.relative_to(source_path.parent)
    except ValueError:
        return None
    if not referenced_path.is_file():
        return None
    try:
        child_root = ET.parse(referenced_path).getroot()
    except (ET.ParseError, OSError):
        return None
    if not child_root.tag.startswith("{"):
        return None
    child_namespace = child_root.tag[1:].split("}", 1)[0]
    child_model = next(
        (e for e in list(child_root) if e.tag == f"{{{child_namespace}}}model"), None
    )
    if child_namespace != core_namespace or child_model is None:
        return None
    if child_model.get("id") != external.get(comp_tag("modelRef")):
        return None
    allowed_lists = {
        "listOfCompartments",
        "listOfSpecies",
        "listOfParameters",
        "listOfInitialAssignments",
        "listOfRules",
        "listOfReactions",
    }
    if any(
        _local_name(child.tag) not in allowed_lists
        and child.tag not in {core_tag("notes"), core_tag("annotation")}
        for child in list(child_model)
    ):
        return None
    if any(
        _local_name(element.tag)
        in {"listOfSubmodels", "listOfPorts", "listOfLocalParameters"}
        for element in child_model.iter()
    ):
        return None
    if any(
        _local_name(element.tag) in {"parameter", "localParameter"}
        for kinetic_law in child_model.iter()
        if _local_name(kinetic_law.tag) == "kineticLaw"
        for element in kinetic_law.iter()
    ):
        return None

    if deleted_reaction_ids:
        reactions_list = next(
            (
                child
                for child in list(child_model)
                if _local_name(child.tag) == "listOfReactions"
            ),
            None,
        )
        if reactions_list is None:
            return None
        reactions_to_remove = []
        for reaction_id in deleted_reaction_ids:
            matches = [
                reaction
                for reaction in list(reactions_list)
                if _local_name(reaction.tag) == "reaction"
                and reaction.get("id") == reaction_id
            ]
            if len(matches) != 1:
                return None
            reactions_to_remove.extend(matches)
        for element in child_model.iter():
            if any(element is reaction for reaction in reactions_to_remove):
                continue
            if (
                _local_name(element.tag) == "ci"
                and (element.text or "").strip() in deleted_reaction_ids
            ):
                return None
        for reaction in reactions_to_remove:
            reactions_list.remove(reaction)

    if deleted_core_rule_metaids:
        metaid_targets = {
            "listOfInitialAssignments": {"initialAssignment"},
            "listOfRules": {"assignmentRule", "rateRule"},
        }
        for metaid in deleted_core_rule_metaids:
            matches = []
            for elements in list(child_model):
                element_names = metaid_targets.get(_local_name(elements.tag))
                if element_names is None:
                    continue
                matches.extend(
                    (elements, element)
                    for element in list(elements)
                    if _local_name(element.tag) in element_names
                    and element.get("metaid") == metaid
                )
            if len(matches) != 1:
                return None
            elements, element = matches[0]
            elements.remove(element)

    child_conversion = child_model.get("conversionFactor")
    if child_conversion:
        for element in child_model.iter(core_tag("species")):
            if element.get("conversionFactor") is None:
                element.set("conversionFactor", child_conversion)

    identifiers: Dict[str, str] = {}
    for element in child_model.iter():
        identifier = element.get("id")
        if identifier:
            if identifier in identifiers:
                return None
            identifiers[identifier] = f"{submodel_id}__{identifier}"
    for element in child_model.iter():
        identifier = element.get("id")
        if identifier in identifiers:
            element.set("id", identifiers[identifier])
        for attribute in (
            "compartment",
            "species",
            "variable",
            "symbol",
            "units",
            "conversionFactor",
        ):
            value = element.get(attribute)
            if value in identifiers:
                element.set(attribute, identifiers[value])
        if _local_name(element.tag) == "ci" and element.text:
            symbol = element.text.strip()
            if symbol in identifiers:
                element.text = identifiers[symbol]

    for child in list(child_model):
        if _local_name(child.tag) not in allowed_lists:
            continue
        target = next(
            (e for e in list(model) if e.tag == core_tag(_local_name(child.tag))),
            None,
        )
        if target is None:
            target = ET.Element(core_tag(_local_name(child.tag)))
            model.append(target)
        for item in list(child):
            target.append(copy.deepcopy(item))

    model.remove(submodels_list)
    for element in list(root):
        if element.tag == external_lists[0].tag:
            root.remove(element)
    for attribute in list(root.attrib):
        if attribute.startswith(f"{{{comp_namespace}}}"):
            del root.attrib[attribute]
    ET.register_namespace("", core_namespace)
    return ET.tostring(root, encoding="unicode")


def _resolve_comp_external_sources(
    document: Any, source_path: Path, libsbml: Any
) -> Optional[str]:
    """Resolve local comp references below the source directory, fail closed."""

    source_path = source_path.expanduser().resolve()
    if not source_path.is_file():
        return f'comp source document "{source_path}" is not a file'
    root_dir = source_path.parent
    visited: set[Path] = {source_path}

    def resolve_document(current: Any, current_path: Path) -> Optional[str]:
        plugin = current.getPlugin("comp")
        if plugin is None:
            return None
        for index in range(plugin.getNumExternalModelDefinitions()):
            external = plugin.getExternalModelDefinition(index)
            source = str(external.getSource() or "").strip()
            parsed = urlsplit(source)
            if parsed.scheme not in {"", "file"} or parsed.netloc not in {
                "",
                "localhost",
            }:
                return f'comp external source "{source}" is not a local file URI'
            reference = unquote(parsed.path if parsed.scheme == "file" else parsed.path)
            if not reference:
                return f'comp external source "{source}" has no file path'
            referenced_path = Path(reference)
            if not referenced_path.is_absolute():
                referenced_path = current_path.parent / referenced_path
            referenced_path = referenced_path.resolve()
            try:
                referenced_path.relative_to(root_dir)
            except ValueError:
                return (
                    f'comp external source "{source}" resolves outside the '
                    "source directory"
                )
            if not referenced_path.is_file():
                return f'comp external source file "{referenced_path}" does not exist'
            if referenced_path in visited:
                continue
            visited.add(referenced_path)
            nested = libsbml.readSBMLFromFile(str(referenced_path))
            if nested is None or nested.getModel() is None:
                return f'comp external source "{referenced_path}" is not readable SBML'
            failure = resolve_document(nested, referenced_path)
            if failure:
                return failure
        return None

    return resolve_document(document, source_path)


def _preflight_comp_external_sources(
    sbml_string: str, source_path: Optional[Path]
) -> Optional[str]:
    """Report source-resolution failures that do not require libSBML."""
    try:
        root = ET.fromstring(sbml_string)
    except ET.ParseError:
        return None
    comp_namespace = _declared_package_uris(sbml_string).get("comp")
    if not comp_namespace:
        return None
    prefix = f"{{{comp_namespace}}}"
    definitions = [
        element
        for element in root.iter()
        if element.tag == prefix + "externalModelDefinition"
    ]
    if not definitions:
        return None
    if source_path is None:
        return (
            "comp externalModelDefinitions need a source-relative resolver; "
            "hierarchy was not flattened"
        )

    source_path = source_path.expanduser().resolve()
    root_dir = source_path.parent
    for external in definitions:
        source = str(external.get(prefix + "source", "")).strip()
        parsed = urlsplit(source)
        if parsed.scheme not in {"", "file"} or parsed.netloc not in {
            "",
            "localhost",
        }:
            return f'comp external source "{source}" is not a local file URI'
        reference = unquote(parsed.path)
        if not reference:
            return f'comp external source "{source}" has no file path'
        referenced_path = Path(reference)
        if not referenced_path.is_absolute():
            referenced_path = root_dir / referenced_path
        referenced_path = referenced_path.resolve()
        try:
            referenced_path.relative_to(root_dir)
        except ValueError:
            return (
                f'comp external source "{source}" resolves outside the '
                "source directory"
            )
        if not referenced_path.is_file():
            return f'comp external source file "{referenced_path}" does not exist'
    return None


def _has_unflattened_external_submodel_deletions(sbml_string: str) -> bool:
    """Identify external submodel deletions not handled by the safe XML path."""
    try:
        root = ET.fromstring(sbml_string)
    except ET.ParseError:
        return False
    comp_namespace = _declared_package_uris(sbml_string).get("comp")
    if not comp_namespace:
        return False
    comp_tag = lambda name: f"{{{comp_namespace}}}{name}"
    external_ids = {
        element.get(comp_tag("id"))
        for element in root.iter(comp_tag("externalModelDefinition"))
        if element.get(comp_tag("id"))
    }
    return any(
        element.get(comp_tag("modelRef")) in external_ids
        and any(child.tag == comp_tag("listOfDeletions") for child in list(element))
        for element in root.iter(comp_tag("submodel"))
    )


def _comp_checksum_warnings(
    sbml_string: str, source_path: Optional[Path]
) -> list[dict]:
    """Check local external documents before flattening removes comp metadata."""
    if source_path is None:
        return []
    root_dir = Path(source_path).expanduser().resolve().parent
    visited: set[Path] = set()
    warnings: list[dict] = []

    def inspect_document(content: str | bytes, directory: Path) -> None:
        try:
            root = ET.fromstring(content)
        except ET.ParseError:
            return
        # External definitions are document children, never annotation payloads.
        definitions = (
            element
            for container in root
            if _local_name(str(container.tag)) == "listOfExternalModelDefinitions"
            for element in container
            if str(element.tag).startswith("{")
            and _local_name(str(element.tag)) == "externalModelDefinition"
            and str(container.tag).partition("}")[0]
            == str(element.tag).partition("}")[0]
        )
        for element in definitions:
            tag = str(element.tag)
            namespace = tag[1:].split("}", 1)[0]
            if not re.fullmatch(
                r"https?://www\.sbml\.org/sbml/level3/version\d+/comp/version\d+",
                namespace,
                re.IGNORECASE,
            ):
                continue
            prefix = f"{{{namespace}}}"
            source = element.get(prefix + "source", "")
            parsed = urlsplit(source)
            if parsed.scheme not in {"", "file"} or parsed.netloc not in {
                "",
                "localhost",
            }:
                continue
            if not parsed.path:
                continue
            path = (directory / unquote(parsed.path)).resolve()
            if not path.is_relative_to(root_dir):
                continue
            try:
                data = path.read_bytes()
            except OSError:
                continue  # The flattening path reports unavailable sources.
            expected = element.get(prefix + "md5")
            if expected is not None:
                actual = hashlib.md5(data, usedforsecurity=False).hexdigest()
                if expected.strip().lower() != actual:
                    warnings.append(
                        {
                            "category": "compChecksum",
                            "message": f"comp external source {str(path.relative_to(root_dir))!r} MD5 mismatch: "
                            f"expected {expected!r}, calculated {actual}; "
                            "the referenced document may have changed.",
                            "count": 1,
                            "severity": "info",
                        }
                    )
            if path not in visited:
                visited.add(path)
                inspect_document(data, path.parent)

    inspect_document(sbml_string, root_dir)
    return warnings


def _flatten_comp_package(
    sbml_string: str, source_path: Optional[Path] = None
) -> tuple[str, Optional[str]]:
    """Flatten local and inline SBML comp models with libSBML, preserving failures."""

    if "comp" not in _declared_package_uris(sbml_string):
        return sbml_string, None
    if not _has_comp_constructs(sbml_string):
        return sbml_string, None
    simple_inline = _flatten_simple_inline_comp(sbml_string)
    if simple_inline is not None:
        return simple_inline, None
    simple_external = _flatten_simple_external_comp(sbml_string, source_path)
    if simple_external is not None:
        return simple_external, None
    if _has_unflattened_external_submodel_deletions(sbml_string):
        return (
            sbml_string,
            "external comp submodel deletions outside the supported direct reaction "
            "idRef and InitialAssignment/AssignmentRule/RateRule metaIdRef subsets "
            "cannot be flattened safely",
        )
    external_failure = _preflight_comp_external_sources(sbml_string, source_path)
    if external_failure is not None:
        return sbml_string, external_failure
    try:
        import libsbml
    except ImportError:
        return sbml_string, "libSBML is unavailable; composition was not flattened"

    document = libsbml.readSBMLFromString(sbml_string)
    if document is None or document.getModel() is None:
        return sbml_string, "libSBML could not parse source for comp flattening"
    comp_plugin = document.getPlugin("comp")
    if comp_plugin is not None and comp_plugin.getNumExternalModelDefinitions() > 0:
        if source_path is None:
            return (
                sbml_string,
                "comp externalModelDefinitions need a source-relative resolver; "
                "hierarchy was not flattened",
            )
        resolution_failure = _resolve_comp_external_sources(
            document, source_path, libsbml
        )
        if resolution_failure:
            return (
                sbml_string,
                f"comp external model resolution failed: {resolution_failure}",
            )
    if source_path is not None:
        source_location = Path(source_path).expanduser().resolve()
        if source_location.is_file():
            document.setLocationURI(source_location.as_uri())
    # A Core model default applies only to its own species, not to species
    # instantiated from a submodel. Move the top-level default to those
    # species so that it does not leak into the flattened submodels.
    top_model = document.getModel()
    if top_model.isSetConversionFactor():
        factor = top_model.getConversionFactor()
        for species in top_model.getListOfSpecies():
            if not species.isSetConversionFactor():
                species.setConversionFactor(factor)
        top_model.unsetConversionFactor()
    # libSBML flattens away each ModelDefinition, including its Core
    # conversionFactor. Materialize that default on its species before the
    # converter resolves identifiers and replacements.
    visited_documents = set()

    def preserve_child_defaults(child_document):
        identity = str(child_document.this)
        if identity in visited_documents:
            return
        visited_documents.add(identity)
        plugin = child_document.getPlugin("comp")
        if plugin is None:
            return
        definitions = [
            plugin.getModelDefinition(index)
            for index in range(plugin.getNumModelDefinitions())
        ]
        for index in range(plugin.getNumExternalModelDefinitions()):
            reference = plugin.getExternalModelDefinition(index).getReferencedModel()
            if reference is not None:
                definitions.append(reference)
                referenced_document = reference.getSBMLDocument()
                if referenced_document is not None:
                    preserve_child_defaults(referenced_document)
        for definition in definitions:
            if definition.isSetConversionFactor():
                factor = definition.getConversionFactor()
                for species in definition.getListOfSpecies():
                    if not species.isSetConversionFactor():
                        species.setConversionFactor(factor)

    preserve_child_defaults(document)
    properties = libsbml.ConversionProperties()
    properties.addOption("flatten comp", True)
    # Refuse a partial flatten if any required package has no supported
    # flattener. In particular, do not silently erase FBC or other semantics.
    properties.addOption("abortIfUnflattenable", "all")
    properties.addOption("stripUnflattenablePackages", False)
    try:
        status = document.convert(properties)
    except Exception as exc:  # libSBML SWIG may throw for unresolved submodels
        return sbml_string, f"libSBML comp flattening failed: {exc}"
    if status != libsbml.LIBSBML_OPERATION_SUCCESS:
        detail = next(
            (
                document.getError(index).getMessage().strip()
                for index in range(document.getNumErrors())
                if document.getError(index).getSeverity() >= libsbml.LIBSBML_SEV_ERROR
            ),
            f"libSBML returned conversion status {status}",
        )
        return sbml_string, f"libSBML comp flattening failed: {detail}"
    flattened = libsbml.writeSBMLToString(document)
    if not flattened or "comp" in _declared_package_uris(flattened):
        return sbml_string, "libSBML left comp constructs after flattening"
    return flattened, None


# ``log`` with a base of ten is lowered to ``log10``.  Any other base becomes
# ``log(base, x)``, which ``math_builtins`` lowers to ``(ln(x)/ln(base))``.
_DECIMAL_LOG_BASES = frozenset({"10", "10.0", "1e1", "10.00"})


def _mathml_to_formula(element: Optional[Any], parenthesize: bool = False) -> str:
    """Translate the MathML subset used by SBML into stable infix/function text."""

    if element is None:
        return ""
    tag = _local_name(element.tag)
    children = [child for child in list(element) if _local_name(child.tag) != "#text"]

    if tag in {"math", "semantics", "annotation-xml", "condition"}:
        return next(
            (
                expression
                for child in children
                if (expression := _mathml_to_formula(child, parenthesize).strip())
            ),
            "",
        )
    if tag in {"ci", "csymbol"}:
        definition_url = str(_attribute(element, "definitionURL", "") or "").lower()
        if tag == "csymbol":
            kind = _csymbol_kind(element)
            if kind == "time":
                return _TIME_CSYMBOL_TOKEN
            if kind == "avogadro":
                return format(_SBML_AVOGADRO_VALUE, ".15g")
            if kind == "delay":
                return "delay"
            if kind == "rateOf":
                return "rateOf"
            if kind.startswith("distrib_"):
                return kind
        if "symbols/time" in definition_url:
            return _TIME_CSYMBOL_TOKEN
        if "symbols/avogadro" in definition_url:
            return format(_SBML_AVOGADRO_VALUE, ".15g")
        if "symbols/delay" in definition_url:
            return "delay"
        if "symbols/rateof" in definition_url:
            return "rateOf"
        content = _mathml_text(element)
        representation = str(_attribute(element, "representationType", "") or "")
        species_ref = str(_attribute(element, "speciesReference", "") or "")
        if representation == "sum":
            if species_ref:
                return f"__SBML_MULTI_SUMREF__{species_ref}__{content}__"
            return f"__SBML_MULTI_SUM__{content}__"
        if representation == "numericValue":
            if species_ref:
                return f"__SBML_MULTI_NUMREF__{species_ref}__{content}__"
            return f"__SBML_MULTI_NUMERIC__{content}__"
        if species_ref:
            return f"__SBML_MULTI_SREF__{species_ref}__{content}__"
        return content
    if tag == "cn":
        chunks: List[str] = []
        if element.text and element.text.strip():
            chunks.append(element.text.strip())
        for child in children:
            if _local_name(child.tag) == "sep":
                if child.tail and child.tail.strip():
                    chunks.append(child.tail.strip())
            elif child.tail and child.tail.strip():
                chunks.append(child.tail.strip())
        if len(chunks) >= 2 and any(
            _local_name(child.tag) == "sep" for child in children
        ):
            number_type = str(_attribute(element, "type", "") or "").lower()
            if number_type in {"e-notation", "enotation"}:
                return f"({chunks[0]} * 10^({chunks[1]}))"
            return f"({chunks[0]} / {chunks[1]})"
        return _mathml_text(element)
    if tag == "true":
        return "1"
    if tag == "false":
        return "0"
    if tag == "pi":
        return "3.141592653589793"
    if tag == "exponentiale":
        return "2.718281828459045"
    if tag == "infinity":
        return "exp(1000)"
    if tag == "notanumber":
        return "sqrt(-1)"
    if tag == "lambda":
        # SBML function bodies are lambda(bvar..., body).  Bound-variable
        # declarations are metadata; the final non-bvar child is the body.
        expressions = [
            _mathml_to_formula(child, parenthesize).strip()
            for child in children
            if _local_name(child.tag) != "bvar"
        ]
        return expressions[-1] if expressions else ""
    if tag in {"bvar", "piece", "otherwise"}:
        return next(
            (
                expression
                for child in children
                if (expression := _mathml_to_formula(child, parenthesize).strip())
            ),
            _mathml_text(element) if tag == "bvar" else "",
        )
    if tag == "piecewise":
        branches: List[tuple[str, str]] = []
        fallback = "piecewise_undefined()"
        for part in children:
            part_tag = _local_name(part.tag)
            part_children = [
                child for child in list(part) if _local_name(child.tag) != "#text"
            ]
            if part_tag == "piece" and len(part_children) >= 2:
                wrapped_condition = next(
                    (
                        child
                        for child in part_children
                        if _local_name(child.tag) == "condition"
                    ),
                    None,
                )
                if wrapped_condition is not None:
                    value_node = next(
                        (
                            child
                            for child in part_children
                            if child is not wrapped_condition
                        ),
                        None,
                    )
                    condition_node = wrapped_condition
                else:
                    value_node, condition_node = part_children[:2]
                value = _mathml_to_formula(value_node)
                condition = _mathml_to_formula(condition_node)
                branches.append((value, condition))
            elif part_tag == "otherwise" and part_children:
                fallback = _mathml_to_formula(part_children[0])
        result = fallback
        for value, condition in reversed(branches):
            result = f"if({condition}, {value}, {result})"
        return result
    if tag == "apply":
        if not children:
            return ""
        operator_node = children[0]
        operator = _local_name(operator_node.tag)
        if operator in {"ci", "csymbol"}:
            definition_url = (
                str(_attribute(operator_node, "definitionURL", "") or "").lower()
                if operator == "csymbol"
                else ""
            )
            function_name = _mathml_to_formula(operator_node)
            args = [_mathml_to_formula(child, True) for child in children[1:]]
            if operator == "csymbol":
                kind = _csymbol_kind(operator_node)
                if kind == "avogadro":
                    # The avogadro csymbol is a constant, not an operator.
                    # Its value is fixed by the SBML specification and does
                    # not depend on the element text.
                    return format(_SBML_AVOGADRO_VALUE, ".15g")
                if kind:
                    function_name = kind
                if kind in {"delay", "rateOf"}:
                    operand_text = _mathml_text(operator_node).strip()
                    operand_is_name = operand_text.lower() not in {
                        function_name.lower(),
                        "delay",
                        "rateof",
                        "",
                    }
                    # Some exporters place delay/rateOf operands as child
                    # elements inside the csymbol rather than as following
                    # <apply> siblings. Recover them while preserving
                    # argument boundaries.
                    csymbol_child_args = [
                        expr
                        for child in list(operator_node)
                        if (expr := _mathml_to_formula(child, True).strip())
                    ]
                    if not args and csymbol_child_args:
                        # Child elements may carry all operands, or be
                        # combined with a leading text operand in malformed
                        # exports (e.g. text "A" plus <ci>A</ci> => delay(A,A)).
                        leading_text = (operator_node.text or "").strip()
                        if (
                            kind == "delay"
                            and leading_text
                            and leading_text.lower() not in {"delay", "rateof", ""}
                        ):
                            # Preserve argument boundaries when the first delay
                            # operand is stored as text before child operands.
                            combined = [leading_text, *csymbol_child_args]
                            if (
                                "".join(combined).replace(" ", "")
                                == operand_text.replace(" ", "")
                                or len(combined) >= 2
                            ):
                                args = combined
                            else:
                                args = csymbol_child_args
                        elif (
                            kind == "delay"
                            and operand_is_name
                            and len(csymbol_child_args) == 1
                            and operand_text == "".join(csymbol_child_args) * 2
                        ):
                            # Fallback: malformed duplicate concatenation.
                            args = [csymbol_child_args[0], csymbol_child_args[0]]
                        else:
                            args = csymbol_child_args
                    elif not args and operand_is_name:
                        # Plain text operand stored in csymbol content.
                        args = [operand_text]
                    elif kind == "delay" and len(args) == 1 and operand_is_name:
                        # libAntimony-style export: first operand in csymbol
                        # text, delay duration as following apply sibling.
                        if operand_text != args[0].strip():
                            args.insert(0, operand_text)
                    elif kind == "rateOf" and not args and operand_is_name:
                        args = [operand_text]
            return (
                f"{function_name}({', '.join(args)})"
                if function_name
                else ", ".join(args)
            )

        degree = next(
            (child for child in children[1:] if _local_name(child.tag) == "degree"),
            None,
        )
        logbase = next(
            (child for child in children[1:] if _local_name(child.tag) == "logbase"),
            None,
        )
        args = [
            _mathml_to_formula(child, True)
            for child in children[1:]
            if _local_name(child.tag) not in {"degree", "logbase"}
        ]
        if operator == "and" and not args:
            return "1"
        if operator in {"or", "xor"} and not args:
            return "0"
        if operator == "not" and not args:
            return "1"
        if operator in {"plus", "times", "minus", "divide", "power"}:
            if not args:
                return {
                    "plus": "0",
                    "times": "1",
                    "minus": "0",
                    "divide": "1",
                    "power": "1",
                }[operator]
            symbol = {
                "plus": "+",
                "times": "*",
                "minus": "-",
                "divide": "/",
                "power": "^",
            }[operator]
            if operator == "minus" and len(args) == 1:
                return f"-({args[0]})"
            if operator == "power" and len(args) >= 2:
                # The exponent is an expression, not a flat token.  Without
                # grouping, MathML e^(-t) becomes ``e ^ -1 * t`` and changes
                # the model to (e^-1)*t.
                return f"({args[0]}) ^ ({args[1]})"
            # Child arithmetic nodes carry their own grouping.  Keep the
            # historical flat spelling for a simple top-level node while
            # still preserving nested precedence (for example,
            # ``a / (b + c)``).
            expression = f" {symbol} ".join(args)
            return f"({expression})" if parenthesize else expression
        if operator == "root":
            if degree is not None:
                return f"root({_mathml_to_formula(degree, True)}, {args[0] if args else ''})"
            return f"sqrt({args[0] if args else ''})"
        if operator == "log":
            if logbase is not None:
                base = _mathml_to_formula(logbase, True)
                # A base of ten is the default MathML base, and BNGL spells it
                # ``log10``.  Every other base lowers to ``log(base, x)``,
                # which ``math_builtins`` rewrites to ``(ln(x)/ln(base))``.
                if base in _DECIMAL_LOG_BASES:
                    return f"log10({args[0] if args else ''})"
                return f"log({base}, {args[0] if args else ''})"
            return f"log10({args[0] if args else ''})"
        # Every built-in comes from the shared table, so the formula text the
        # parser produces and the BNGL text the writer emits agree with the
        # value the static evaluator computes.
        return math_builtin_formula(operator, args)
    return (
        _mathml_to_formula(children[0], parenthesize)
        if children
        else _mathml_text(element)
    )


def _evaluate_math_builtin_call(
    name: str,
    arguments: Sequence[str],
    symbols: Dict[str, float],
    functions: Optional[Mapping[str, SBMLFunctionDefinition]],
    function_stack: tuple[str, ...],
) -> Optional[float]:
    """Evaluate one MathML built-in call from its argument texts.

    The value comes from the shared built-in table, so it is the value of
    exactly the expression the writer emits for the same call.  A built-in
    the table does not know, an argument that is not itself constant, or a
    result that is not a finite number all leave the expression unfolded.
    """

    lowered = name.lower()
    if lowered == "if" and len(arguments) == 3:
        condition = _evaluate_static_arithmetic(
            arguments[0], symbols, functions, function_stack
        )
        if condition is None:
            return None
        branch = arguments[1] if condition != 0.0 else arguments[2]
        return _evaluate_static_arithmetic(branch, symbols, functions, function_stack)
    if lowered in {
        "gt",
        "lt",
        "geq",
        "leq",
        "eq",
        "neq",
        "and",
        "or",
        "xor",
        "not",
        "min",
        "max",
    }:
        values: List[float] = []
        for argument in arguments:
            value = _evaluate_static_arithmetic(
                argument,
                symbols,
                functions,
                function_stack,
            )
            if value is None:
                return None
            values.append(value)
        if lowered == "not":
            return (1.0 if values[0] == 0.0 else 0.0) if len(values) == 1 else None
        if lowered == "and":
            return 1.0 if all(v != 0.0 for v in values) else 0.0
        if lowered == "or":
            return 1.0 if any(v != 0.0 for v in values) else 0.0
        if lowered == "xor":
            return 1.0 if sum(1 for v in values if v != 0.0) % 2 == 1 else 0.0
        if lowered == "min":
            return float(min(values)) if values else None
        if lowered == "max":
            return float(max(values)) if values else None
        if len(values) < 2:
            return None
        pairs = list(zip(values, values[1:]))
        if lowered == "gt":
            return 1.0 if all(a > b for a, b in pairs) else 0.0
        if lowered == "lt":
            return 1.0 if all(a < b for a, b in pairs) else 0.0
        if lowered == "geq":
            return 1.0 if all(a >= b for a, b in pairs) else 0.0
        if lowered == "leq":
            return 1.0 if all(a <= b for a, b in pairs) else 0.0
        if lowered == "eq":
            return 1.0 if all(a == b for a, b in pairs) else 0.0
        if lowered == "neq":
            return (
                (1.0 if values[0] != values[1] else 0.0) if len(values) == 2 else None
            )

    builtin = MATH_BUILTIN_BY_NAME.get(name)
    if builtin is None or builtin.evaluate is None:
        return None
    values = []
    for argument in arguments:
        value = _evaluate_static_arithmetic(
            argument,
            symbols,
            functions,
            function_stack,
        )
        if value is None:
            return None
        values.append(value)
    return evaluate_math_builtin(name, values)


def _evaluate_static_arithmetic(
    expression: str,
    symbols: Dict[str, float],
    functions: Optional[Mapping[str, SBMLFunctionDefinition]] = None,
    function_stack: tuple[str, ...] = (),
) -> Optional[float]:
    """Evaluate a stoichiometry expression after static-symbol substitution.

    This accepts numeric arithmetic and pure user-defined SBML functions whose
    arguments and bodies reduce to that same arithmetic.  Dynamic SBML
    stoichiometry, unknown functions, and species-valued expressions remain
    marked variable because BNGL reaction patterns require a fixed integer
    count.
    """

    def format_substituted(val: float) -> str:
        rendered = format_number(val)
        return f"({rendered})" if rendered.startswith("-") else rendered

    result = str(expression or "").strip()
    if symbols:
        if all(
            bool(str(key)) and str(key).isascii() and str(key).isidentifier()
            for key in symbols
        ):
            result = re.sub(
                r"\b([A-Za-z_][A-Za-z0-9_]*)\b(?!\s*\()",
                lambda match: (
                    format_substituted(symbols[match.group(1)])
                    if match.group(1) in symbols
                    else match.group(0)
                ),
                result,
            )
        else:
            present = [key for key in symbols if key and key in result]
            if present:
                ordered = sorted(present, key=len, reverse=True)
                pattern = re.compile(
                    rf"\b({'|'.join(re.escape(key) for key in ordered)})\b(?!\s*\()"
                )
                result = pattern.sub(
                    lambda match: format_substituted(symbols[match.group(1)]),
                    result,
                )

    def function_for(name: str) -> Optional[SBMLFunctionDefinition]:
        if functions is None:
            return None
        direct = functions.get(name)
        if direct is not None:
            return direct
        normalized = standardize_name(name)
        return next(
            (
                function
                for function_id, function in functions.items()
                if standardize_name(str(function_id)) == normalized
            ),
            None,
        )

    def split_arguments(value: str) -> Optional[List[str]]:
        if not value.strip():
            return []
        arguments: List[str] = []
        start = 0
        depth = 0
        for index, character in enumerate(value):
            if character == "(":
                depth += 1
            elif character == ")":
                depth -= 1
                if depth < 0:
                    return None
            elif character == "," and depth == 0:
                arguments.append(value[start:index].strip())
                start = index + 1
        if depth != 0:
            return None
        arguments.append(value[start:].strip())
        return arguments if all(arguments) else None

    # Resolve function calls before tokenizing the arithmetic.  A small
    # balanced scanner avoids eval and handles nested calls without accepting
    # arbitrary Python syntax.
    while True:
        call = re.search(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", result)
        if call is None:
            break
        function_name = call.group(1)
        function = function_for(function_name)
        function_key = function_name
        if function is not None:
            function_key = next(
                (
                    str(function_id)
                    for function_id, candidate in (functions or {}).items()
                    if candidate is function
                ),
                function_name,
            )
        opening = call.end() - 1
        depth = 0
        closing: Optional[int] = None
        for index in range(opening, len(result)):
            if result[index] == "(":
                depth += 1
            elif result[index] == ")":
                depth -= 1
                if depth == 0:
                    closing = index
                    break
        if closing is None:
            return None
        arguments = split_arguments(result[opening + 1 : closing])
        if arguments is None:
            return None
        if function is None:
            # A MathML built-in.  Its value comes from the shared table, so
            # the folded number is the value of exactly the expression the
            # writer emits for the same call.
            value = _evaluate_math_builtin_call(
                function_name,
                arguments,
                symbols,
                functions,
                function_stack,
            )
            if value is None:
                return None
            result = (
                result[: call.start()]
                + format_substituted(value)
                + result[closing + 1 :]
            )
            continue
        if function_key in function_stack:
            return None
        if len(arguments) != len(function.arguments):
            return None
        argument_values = [
            _evaluate_static_arithmetic(
                argument,
                symbols,
                functions,
                function_stack,
            )
            for argument in arguments
        ]
        if any(value is None for value in argument_values):
            return None
        local_symbols = dict(symbols)
        for argument_name, value in zip(function.arguments, argument_values):
            assert value is not None
            local_symbols[str(argument_name)] = value
            local_symbols[standardize_name(str(argument_name))] = value
        value = _evaluate_static_arithmetic(
            function.math,
            local_symbols,
            functions,
            (*function_stack, function_key),
        )
        if value is None:
            return None
        result = (
            result[: call.start()] + format_substituted(value) + result[closing + 1 :]
        )

    tokens = re.findall(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[+\-*/^()]", result)
    if not tokens or "".join(tokens) != re.sub(r"\s+", "", result):
        return None

    position = 0

    def peek() -> Optional[str]:
        return tokens[position] if position < len(tokens) else None

    def precedence(operator: str) -> int:
        return {"+": 1, "-": 1, "*": 2, "/": 2, "^": 3}.get(operator, 0)

    def parse_expression(min_precedence: int) -> float:
        nonlocal position
        token = peek()
        if token is None:
            raise ValueError("missing operand")
        if token == "(":
            position += 1
            value = parse_expression(0)
            if peek() != ")":
                raise ValueError("unbalanced parentheses")
            position += 1
        elif token in {"+", "-"}:
            position += 1
            operand = parse_expression(3)
            value = operand if token == "+" else -operand
        else:
            value = float(token)
            position += 1

        while position < len(tokens):
            operator = peek()
            if operator in {None, ")"}:
                break
            current_precedence = precedence(operator)
            if current_precedence == 0 or current_precedence < min_precedence:
                break
            position += 1
            right = parse_expression(
                current_precedence if operator == "^" else current_precedence + 1
            )
            if operator == "+":
                value += right
            elif operator == "-":
                value -= right
            elif operator == "*":
                value *= right
            elif operator == "/":
                value /= right
            else:
                if value < 0.0 and not right.is_integer():
                    raise ValueError("negative base with non-integer exponent")
                value = value**right
        return value

    try:
        value = parse_expression(0)
        if position != len(tokens) or not math.isfinite(value):
            return None
        return value
    except (ArithmeticError, TypeError, ValueError, OverflowError):
        return None


_RATE_OF_CALL = re.compile(
    r"\brateOf\s*\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*\)",
    re.IGNORECASE,
)

# A ``rateOf`` that has been expanded into its derivative still has to be
# recognised when the expansion is read through a ``delay``: SBML Level 3
# Version 2 Core Sec. 3.4.6 ("Use of csymbol elements in MathML expressions
# in SBML") fixes the ``rateOf`` of any valid target at zero for ``t < 0``,
# and Sec. 3.4.8 ("Initial conditions and special considerations") orders the
# values established at ``t <= 0``, so a delayed read of a rate observes zero
# while the delayed time is still before the start of the simulation.  The
# marker keeps the expansion recognisable for that step and is removed once
# the delayed reads have been lowered.
_RATE_OF_MARKER = "__sbml_rate_of__"


def _mark_rate_of(body: str) -> str:
    """Mark an expanded ``rateOf`` so a delayed read can recognise it."""

    return f"{_RATE_OF_MARKER}{body}"


def _marked_rate_of_body(expression: str) -> Optional[str]:
    """Return the body of a marked ``rateOf`` expression, or ``None``."""

    text = str(expression or "").strip()
    if not text.startswith(_RATE_OF_MARKER):
        return None
    body = text[len(_RATE_OF_MARKER) :].strip()
    if not (body.startswith("(") and body.endswith(")")):
        return None
    return body[1:-1]


def _mask_reaction_local_rate_of(expression: str, kinetic_law: Any) -> str:
    """Replace ``rateOf`` of a reaction-local parameter by zero.

    SBML Level 3 Version 2 Core Sec. 3.4.6: "The ``rateOf`` for any symbol
    declared constant is zero.  Note that in SBML Level 3 Version 2,
    ``LocalParameter`` objects must always be constant; therefore, their
    ``rateOf`` value is always zero."  A reaction-local parameter shadows the
    global parameter of the same name inside the reaction's kinetic law, so a
    global rate rule for that name must not be used here.
    """

    local_parameters = (
        kinetic_law.get("localParameters", [])
        if isinstance(kinetic_law, Mapping)
        else getattr(kinetic_law, "local_parameters", [])
    )
    masked = str(expression or "")
    for parameter in local_parameters or []:
        parameter_id = (
            parameter.get("id")
            if isinstance(parameter, Mapping)
            else getattr(parameter, "id", None)
        )
        if not parameter_id:
            continue
        masked = _RATE_OF_CALL.sub(
            lambda match: (
                "0"
                if match.group(1) == str(parameter_id)
                or standardize_name(match.group(1))
                == standardize_name(str(parameter_id))
                else match.group(0)
            ),
            masked,
        )
    return masked


def _fast_reaction_rule(level: Optional[int], version: Optional[int]) -> str:
    """State the fast-reaction rule that a document's SBML level defines.

    SBML Level 3 Version 2 Core Sec. 4.11 removed the ``fast`` attribute:
    "every Reaction in a L3V2 model is equivalent to an SBML Level 3
    Version 1 Reaction with a fast value of false".  The pseudo
    steady-state approximation therefore belongs to Level 3 Version 1 and
    Level 2, whose Reactions section asks that "software tools should use a
    pseudo steady-state approximation for the set of fast reactions when
    constructing the system of equations for the model".

    The Reactions section is Sec. 4.11 in Level 3, Sec. 4.9 in Level 2
    Version 1, and Sec. 4.13 in Level 2 Version 2 and later: Level 2
    Version 2 added Compartment types and Species types, which moved the
    section.
    """

    if level == 3 and version is not None and version >= 2:
        return (
            "SBML Level 3 Version 2 Core Sec. 4.11 removed the fast attribute; "
            "a document that still sets it states the Level 3 Version 1 / "
            "Level 2 intent, whose rule asks for a pseudo steady-state "
            "approximation of such a reaction"
        )
    if level == 3:
        return (
            "SBML Level 3 Version 1 Core Sec. 4.11 asks for a pseudo "
            "steady-state approximation of such a reaction"
        )
    if level == 2:
        if version is not None and version >= 2:
            return (
                "SBML Level 2 Sec. 4.13 asks for a pseudo steady-state "
                "approximation of such a reaction"
            )
        # Level 2 Version 1 states the rule as a permission rather than an
        # instruction: a fast reaction "may be relevant when computing
        # equilibrium concentrations of rapidly equilibrating reactions".
        return (
            "SBML Level 2 Sec. 4.9 says that a fast reaction may be used to "
            "reduce the number of equations the model needs (a pseudo "
            "steady-state approximation of such a reaction)"
        )
    return "SBML asks for a pseudo steady-state approximation of such a reaction"


def _expand_rate_of_from_rate_rules(model: SBMLModel) -> bool:
    """Inline ``rateOf`` calls whose targets have explicit SBML rate rules.

    A rate rule directly defines the time derivative of its target, so this
    substitution is exact for that subset and makes the result executable in
    BNGL.  Reaction-derived ``rateOf`` values and cyclic/unknown references
    are deliberately left untouched; the writer will report those as
    unsupported instead of silently guessing a derivative.
    """

    rate_rules: Dict[str, str] = {}
    ambiguous: set[str] = set()
    for rule in model.rules:
        if rule.type != "rate" or not rule.variable or not rule.math.strip():
            continue
        variable = str(rule.variable)
        for key in {variable, standardize_name(variable)}:
            if key in rate_rules and rate_rules[key] != rule.math:
                ambiguous.add(key)
            else:
                rate_rules[key] = rule.math
    for key in ambiguous:
        rate_rules.pop(key, None)
    if not rate_rules:
        return False

    changed = False

    def expand(
        expression: str,
        stack: tuple[str, ...] = (),
        excluded: frozenset[str] = frozenset(),
    ) -> str:
        nonlocal changed
        source = str(expression or "")

        def replace(match: re.Match[str]) -> str:
            nonlocal changed
            identifier = match.group(1)
            if identifier in excluded:
                return match.group(0)
            key = (
                identifier if identifier in rate_rules else standardize_name(identifier)
            )
            replacement = rate_rules.get(key)
            if replacement is None or key in stack:
                return match.group(0)
            changed = True
            return _mark_rate_of(f"({expand(replacement, (*stack, key), excluded)})")

        return _RATE_OF_CALL.sub(replace, source)

    for reaction in model.reactions.values():
        kinetic_law = reaction.kinetic_law
        if kinetic_law is None:
            continue
        old_math = (
            kinetic_law.get("math", "")
            if isinstance(kinetic_law, Mapping)
            else getattr(kinetic_law, "math", "")
        )
        new_math = _mask_reaction_local_rate_of(old_math, kinetic_law)
        if new_math != str(old_math or ""):
            changed = True
        new_math = expand(new_math)
        if isinstance(kinetic_law, Mapping):
            kinetic_law["math"] = new_math
        if hasattr(kinetic_law, "math"):
            kinetic_law.math = new_math

    for rule in model.rules:
        rule.math = expand(rule.math)
    for function in model.function_definitions.values():
        excluded_args = frozenset(
            str(arg) for arg in (getattr(function, "arguments", ()) or ()) if arg
        )
        function.math = expand(function.math, excluded=excluded_args)
    for event in model.events:
        event.trigger = expand(event.trigger)
        event.delay = expand(event.delay) if event.delay else event.delay
        event.priority = expand(event.priority) if event.priority else event.priority
        for assignment in event.assignments:
            if hasattr(assignment, "math"):
                assignment.math = expand(assignment.math)
            elif isinstance(assignment, Mapping):
                assignment["math"] = expand(assignment.get("math", ""))
    for assignment in model.initial_assignments:
        assignment.math = expand(assignment.math)
    return changed


def _expand_rate_of_from_simple_reactions(model: SBMLModel) -> bool:
    """Inline reaction-derived ``rateOf`` for non-cyclic ODE targets.

    Per SBML Level 3 Version 2 Core Sec. 3.4.6, a symbol's ``rateOf`` is its
    continuous time derivative: the sum of reaction stoichiometry times
    reaction extent rates (plus compartment volume dilution for concentration
    species), or zero when no rule or reaction drives it.  Events produce
    instantaneous discontinuities rather than continuous derivatives, so
    event-assigned parameters/compartments without rules have ``rateOf = 0``
    and event-assigned species keep their continuous reaction derivative.
    Any target involved in a fast reaction, an algebraic rule, an assignment
    rule, or a cyclic/unresolved ``rateOf`` dependency stays unresolved for
    the writer's fail-closed guard.
    """

    explicit_rate_targets = {
        str(rule.variable)
        for rule in model.rules
        if rule.type == "rate" and rule.variable
    }
    explicit_rate_targets.update(
        standardize_name(variable) for variable in tuple(explicit_rate_targets)
    )
    assignment_targets = {
        str(rule.variable)
        for rule in model.rules
        if rule.type == "assignment" and rule.variable
    }
    assignment_targets.update(
        standardize_name(variable) for variable in tuple(assignment_targets)
    )
    algebraic_symbols = {
        token
        for rule in model.rules
        if rule.type == "algebraic" and rule.math
        for token in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", str(rule.math))
    }
    algebraic_symbols.update(
        standardize_name(token) for token in tuple(algebraic_symbols)
    )
    initial_assignment_targets = {
        standardize_name(str(item.symbol))
        for item in model.initial_assignments
        if item.symbol
    }
    event_targets = {
        str(assignment.variable)
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    }
    event_targets.update(
        standardize_name(variable) for variable in tuple(event_targets)
    )

    def key_for(identifier: str) -> str:
        return (
            identifier if identifier in model.species else standardize_name(identifier)
        )

    def stoichiometry(reference: SBMLSpeciesReference) -> Optional[str]:
        value = getattr(reference, "stoichiometry", None)
        try:
            number = float(value)
        except (TypeError, ValueError):
            number = None
        if not getattr(reference, "variable_stoichiometry", False):
            if number is None or not math.isfinite(number) or number < 0:
                return None
            return format(number, ".15g")
        expression = str(getattr(reference, "stoichiometry_math", "") or "").strip()
        reference_id = str(getattr(reference, "id", "") or "").strip()
        if expression:
            return expression
        controlled_references = {
            standardize_name(str(rule.variable))
            for rule in model.rules
            if rule.type in {"assignment", "rate"} and rule.variable
        }
        controlled_references.update(initial_assignment_targets)
        controlled_references.update(
            standardize_name(target) for target in event_targets
        )
        if (
            reference_id
            and standardize_name(reference_id) in controlled_references
            and standardize_name(reference_id) not in algebraic_symbols
        ):
            return reference_id
        return None

    def kinetic_math(reaction: SBMLReaction) -> str:
        law = reaction.kinetic_law
        if law is None:
            return ""
        expression = (
            law.get("math", "")
            if isinstance(law, Mapping)
            else getattr(law, "math", "")
        )
        local_parameters = (
            law.get("localParameters", [])
            if isinstance(law, Mapping)
            else getattr(law, "local_parameters", [])
        )
        expression = str(expression or "").replace(_RATE_OF_MARKER, "")
        for parameter in local_parameters or []:
            parameter_id = (
                parameter.get("id")
                if isinstance(parameter, Mapping)
                else getattr(parameter, "id", None)
            )
            parameter_value = (
                parameter.get("value")
                if isinstance(parameter, Mapping)
                else getattr(parameter, "value", None)
            )
            try:
                value = float(parameter_value)
            except (TypeError, ValueError):
                return ""
            if not parameter_id or not math.isfinite(value):
                return ""
            expression = _RATE_OF_CALL.sub(
                lambda match: (
                    "0"
                    if match.group(1) == str(parameter_id)
                    or standardize_name(match.group(1))
                    == standardize_name(str(parameter_id))
                    else match.group(0)
                ),
                expression,
            )
            expression = re.sub(
                rf"\b{re.escape(str(parameter_id))}\b",
                format(value, ".15g"),
                expression,
            )
        return expression

    def conversion_factor_expression(species_id: str) -> tuple[bool, str]:
        """Return the effective scalar for one species derivative.

        SBML applies a reaction's flux separately to each affected species.
        A model-level conversion factor is overridden by a species-level
        factor, so a single reaction can legitimately require different
        scalars on its reactant and product derivatives.
        """

        species = model.species.get(str(species_id))
        factor_id = (
            getattr(species, "conversion_factor", None) if species else None
        ) or (getattr(model, "conversion_factor", None) or None)
        if factor_id is None:
            return True, ""
        raw_factor_id = str(factor_id)
        parameter = model.parameters.get(raw_factor_id)
        if parameter is None:
            parameter = model.parameters.get(standardize_name(raw_factor_id))
        if parameter is None:
            return False, ""
        if (
            getattr(parameter, "constant", True)
            and standardize_name(raw_factor_id) not in initial_assignment_targets
        ):
            try:
                value = float(parameter.value)
            except (TypeError, ValueError):
                return False, ""
            if not math.isfinite(value):
                return False, ""
            return True, format(value, ".15g")
        return True, str(parameter.id)

    terms: Dict[str, List[str]] = {}
    unsafe: set[str] = set()
    touched: set[str] = set()
    rate_of_expressions: Dict[str, str] = {}

    def add_rate_of_zero(identifier: str) -> None:
        rate_of_expressions[identifier] = "0"
        rate_of_expressions[standardize_name(identifier)] = "0"

    # Parameters, compartments, and species references without a rate rule,
    # assignment rule, or algebraic rule have zero continuous derivative
    # (including when modified only by discrete events; SBML L3V2 Core §3.4.6).
    for parameter_id, parameter in model.parameters.items():
        key = standardize_name(str(parameter_id))
        if getattr(parameter, "constant", True):
            add_rate_of_zero(str(parameter_id))
        elif (
            key not in explicit_rate_targets
            and key not in assignment_targets
            and key not in algebraic_symbols
        ):
            add_rate_of_zero(str(parameter_id))
    for compartment_id, compartment in model.compartments.items():
        key = standardize_name(str(compartment_id))
        if getattr(compartment, "constant", True):
            add_rate_of_zero(str(compartment_id))
        elif (
            key not in explicit_rate_targets
            and key not in assignment_targets
            and key not in algebraic_symbols
        ):
            add_rate_of_zero(str(compartment_id))
    for reaction in model.reactions.values():
        for reference in [*reaction.reactants, *reaction.products]:
            ref_id = str(getattr(reference, "id", "") or "")
            if not ref_id:
                continue
            ref_key = standardize_name(ref_id)
            if (
                ref_key not in explicit_rate_targets
                and ref_key not in assignment_targets
                and ref_key not in algebraic_symbols
                and not getattr(reference, "stoichiometry_math", "")
            ):
                add_rate_of_zero(ref_id)

    rate_rule_math = {
        standardize_name(str(rule.variable)): str(rule.math or "")
        for rule in model.rules
        if rule.type == "rate" and rule.variable and str(rule.math or "").strip()
    }

    for reaction in model.reactions.values():
        net_terms: Dict[str, List[tuple[int, str, Optional[float]]]] = {}
        valid = True
        for reference in reaction.reactants:
            value = stoichiometry(reference)
            species_id = str(reference.species)
            if value is None:
                valid = False
            elif not is_ghost_empty_set(species_id, model):
                try:
                    numeric_value = float(value)
                except ValueError:
                    numeric_value = None
                net_terms.setdefault(species_id, []).append((-1, value, numeric_value))
        for reference in reaction.products:
            value = stoichiometry(reference)
            species_id = str(reference.species)
            if value is None:
                valid = False
            elif not is_ghost_empty_set(species_id, model):
                try:
                    numeric_value = float(value)
                except ValueError:
                    numeric_value = None
                net_terms.setdefault(species_id, []).append((1, value, numeric_value))
        affected = {}
        for species_id, coefficients in net_terms.items():
            if all(value is not None for _sign, _text, value in coefficients):
                net_coefficient = sum(
                    sign * float(value) for sign, _text, value in coefficients
                )
                if abs(net_coefficient) <= 1e-12:
                    continue
                affected[species_id] = format(net_coefficient, ".15g")
                continue
            signed = [
                f"({text})" if sign > 0 else f"-({text})"
                for sign, text, _value in coefficients
            ]
            affected[species_id] = " + ".join(signed)
        if not affected:
            continue
        touched.update(key_for(species_id) for species_id in affected)
        expression = kinetic_math(reaction)
        unsafe_reaction = (
            not valid
            or not expression.strip()
            or bool(_RATE_OF_CALL.search(expression))
            or bool(getattr(reaction, "fast", False))
        )
        if unsafe_reaction:
            unsafe.update(key_for(species_id) for species_id in affected)
            continue
        for species_id, coefficient in affected.items():
            target = model.species.get(species_id)
            if target is None:
                unsafe.add(key_for(species_id))
                continue
            target_key = key_for(species_id)
            if target_key in explicit_rate_targets or target_key in assignment_targets:
                continue
            if target_key in algebraic_symbols:
                unsafe.add(target_key)
                continue
            factor_is_safe, factor = conversion_factor_expression(species_id)
            if not factor_is_safe:
                unsafe.add(target_key)
                continue
            if target.constant or target.boundary_condition:
                continue
            if not target.has_only_substance_units:
                compartment_id = str(target.compartment or "")
                compartment = model.compartments.get(compartment_id)
                if not compartment_id or compartment is None:
                    unsafe.add(target_key)
                    continue
                comp_key = standardize_name(compartment_id)
                if compartment.constant:
                    try:
                        size = float(compartment.size)
                    except (TypeError, ValueError):
                        unsafe.add(target_key)
                        continue
                    if not math.isfinite(size) or size == 0:
                        unsafe.add(target_key)
                        continue
                elif comp_key in assignment_targets or comp_key in algebraic_symbols:
                    # Assignment-rule or algebraic-rule volume derivatives need
                    # a separate symbolic derivative and stay fail-closed.
                    unsafe.add(target_key)
                    continue
                volume = f" / ({compartment_id})"
            else:
                volume = ""
            flux = f"({factor}) * ({expression})" if factor else expression
            terms.setdefault(target_key, []).append(
                f"({coefficient}) * ({flux}){volume}"
            )

    for species_id, target in model.species.items():
        target_key = key_for(str(species_id))
        if (
            target_key in explicit_rate_targets
            or target_key in assignment_targets
            or target_key in unsafe
        ):
            continue
        if target.constant:
            add_rate_of_zero(str(species_id))
            continue
        if target_key in algebraic_symbols:
            continue
        if target.boundary_condition or target_key not in touched:
            if target.has_only_substance_units:
                add_rate_of_zero(str(species_id))
                continue
            compartment_id = str(target.compartment or "")
            compartment = model.compartments.get(compartment_id)
            if (
                not compartment_id
                or compartment is None
                or compartment.spatial_dimensions == 0
            ):
                add_rate_of_zero(str(species_id))
                continue
            comp_key = standardize_name(compartment_id)
            if comp_key in assignment_targets or comp_key in algebraic_symbols:
                continue
            volume_rate = rate_rule_math.get(comp_key)
            if volume_rate:
                expr = f"(-({species_id}) * ({volume_rate}) / ({compartment_id}))"
                rate_of_expressions[target_key] = expr
                rate_of_expressions[str(species_id)] = expr
            else:
                add_rate_of_zero(str(species_id))
            continue
        if target_key not in terms:
            continue
        expression_terms = list(terms[target_key])
        if not target.has_only_substance_units:
            compartment_id = str(target.compartment or "")
            volume_rate = rate_rule_math.get(standardize_name(compartment_id))
            if volume_rate:
                expression_terms.append(
                    f"(-({species_id}) * ({volume_rate}) / ({compartment_id}))"
                )
        rate_of_expressions[target_key] = " + ".join(expression_terms)
        rate_of_expressions[str(species_id)] = rate_of_expressions[target_key]
    if not rate_of_expressions:
        return False

    changed = False

    def replace(expression: str, excluded: frozenset[str] = frozenset()) -> str:
        nonlocal changed

        def substitute(match: re.Match[str]) -> str:
            nonlocal changed
            identifier = match.group(1)
            if identifier in excluded:
                return match.group(0)
            replacement = rate_of_expressions.get(
                identifier, rate_of_expressions.get(standardize_name(identifier))
            )
            if replacement is None:
                return match.group(0)
            changed = True
            return _mark_rate_of(f"({replacement})")

        return _RATE_OF_CALL.sub(substitute, str(expression or ""))

    for reaction in model.reactions.values():
        law = reaction.kinetic_law
        if law is None:
            continue
        old_math = (
            law.get("math", "")
            if isinstance(law, Mapping)
            else getattr(law, "math", "")
        )
        new_math = str(old_math or "")
        local_parameters = (
            law.get("localParameters", [])
            if isinstance(law, Mapping)
            else getattr(law, "local_parameters", [])
        )
        for parameter in local_parameters or []:
            parameter_id = (
                parameter.get("id")
                if isinstance(parameter, Mapping)
                else getattr(parameter, "id", None)
            )
            if not parameter_id:
                continue
            masked = _RATE_OF_CALL.sub(
                lambda match: (
                    "0"
                    if match.group(1) == str(parameter_id)
                    or standardize_name(match.group(1))
                    == standardize_name(str(parameter_id))
                    else match.group(0)
                ),
                new_math,
            )
            if masked != new_math:
                changed = True
                new_math = masked
        new_math = replace(new_math)
        if isinstance(law, Mapping):
            law["math"] = new_math
        if hasattr(law, "math"):
            law.math = new_math
    for rule in model.rules:
        rule.math = replace(rule.math)
    for function in model.function_definitions.values():
        excluded_args = frozenset(
            str(arg) for arg in (getattr(function, "arguments", ()) or ()) if arg
        )
        function.math = replace(function.math, excluded=excluded_args)
    for event in model.events:
        event.trigger = replace(event.trigger)
        event.delay = replace(event.delay) if event.delay else event.delay
        event.priority = replace(event.priority) if event.priority else event.priority
        for assignment in event.assignments:
            if hasattr(assignment, "math"):
                assignment.math = replace(assignment.math)
            elif isinstance(assignment, Mapping):
                assignment["math"] = replace(assignment.get("math", ""))
    for assignment in model.initial_assignments:
        assignment.math = replace(assignment.math)
    return changed


def _expand_rate_of(model: SBMLModel) -> None:
    """Iteratively inline acyclic ``rateOf`` calls across rules and reactions."""

    max_passes = max(2, len(model.reactions) + len(model.rules) + 2)
    for _ in range(max_passes):
        changed_rules = _expand_rate_of_from_rate_rules(model)
        changed_reactions = _expand_rate_of_from_simple_reactions(model)
        if not (changed_rules or changed_reactions):
            break


def _delayed_read_symbols(model: SBMLModel) -> Set[str]:
    """Return the symbols a ``delay`` call reads in the model.

    A delayed read observes the value a symbol had at the delayed time.  For
    a symbol whose only controller is an initial assignment, that value comes
    from the assignment itself while the delayed time is still before the
    start of the simulation (SBML Level 3 Version 2 Core Sec. 3.4.8, "Initial
    conditions and special considerations").  The assignment therefore has to
    stay in the model for such a symbol; for every other symbol the
    assignment can be folded into the symbol's value at ``t = 0``.
    """

    expressions: List[str] = []
    expressions.extend(str(rule.math or "") for rule in model.rules)
    expressions.extend(
        str(getattr(assignment, "math", "") or "")
        for assignment in model.initial_assignments
    )
    expressions.extend(
        str(getattr(function, "math", "") or "")
        for function in model.function_definitions.values()
    )
    for reaction in model.reactions.values():
        law = reaction.kinetic_law
        if law is None:
            continue
        expressions.append(
            str(
                law.get("math", "")
                if isinstance(law, Mapping)
                else getattr(law, "math", "") or ""
            )
        )
    for event in model.events:
        expressions.extend(
            str(expression or "")
            for expression in (event.trigger, event.delay, event.priority)
        )
        expressions.extend(
            str(getattr(assignment, "math", "") or "")
            for assignment in event.assignments
        )

    symbols: Set[str] = set()
    for expression in expressions:
        for match in re.finditer(r"\bdelay\s*\(", expression, re.IGNORECASE):
            opening = match.end() - 1
            depth = 1
            separator = -1
            closing = -1
            for index in range(opening + 1, len(expression)):
                character = expression[index]
                if character == "(":
                    depth += 1
                elif character == ")":
                    depth -= 1
                    if depth == 0:
                        closing = index
                        break
                elif character == "," and depth == 1 and separator < 0:
                    separator = index
            if closing < 0:
                continue
            if separator < 0:
                separator = closing
            first = expression[opening + 1 : separator]
            for identifier in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", first):
                symbols.add(standardize_name(identifier))
    return symbols


def _lower_simple_algebraic_parameters(model: SBMLModel) -> None:
    """Lower unambiguous linear algebraic rules for a mutable parameter.

    SBML algebraic rules normally require a DAE solver. A narrow subset is an
    explicit assignment in disguise: one otherwise-uncontrolled mutable
    parameter occurs linearly with a finite numeric coefficient. Only that
    parameter is solved for; species constraints, multiple unknowns, nonlinear
    expressions, and multiply-constrained parameters remain algebraic.
    """

    controlled = {
        standardize_name(str(rule.variable))
        for rule in model.rules
        if rule.type in {"assignment", "rate"} and rule.variable
    }
    controlled.update(
        standardize_name(str(item.symbol))
        for item in model.initial_assignments
        if item.symbol
    )
    controlled.update(
        standardize_name(str(assignment.variable))
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    )
    controlled.update(
        standardize_name(str(assignment.symbol))
        for assignment in model.initial_assignments
        if assignment.symbol
    )
    algebraic = [rule for rule in model.rules if rule.type == "algebraic"]
    mutable_parameters = {
        standardize_name(str(identifier)): str(identifier)
        for identifier, parameter in model.parameters.items()
        if not getattr(parameter, "constant", True)
        and standardize_name(str(identifier)) not in controlled
    }
    mutable_compartments = {
        standardize_name(str(identifier)): str(identifier)
        for identifier, compartment in model.compartments.items()
        if not getattr(compartment, "constant", True)
        and standardize_name(str(identifier)) not in controlled
    }
    reaction_species = {
        standardize_name(str(reference.species))
        for reaction in model.reactions.values()
        for reference in [*reaction.reactants, *reaction.products]
        if not is_ghost_empty_set(reference.species, model)
    }
    event_targets = {
        standardize_name(str(assignment.variable))
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    }
    mutable_algebraic_species = {
        standardize_name(str(identifier)): str(identifier)
        for identifier, species in model.species.items()
        if not getattr(species, "constant", True)
        and standardize_name(str(identifier)) not in controlled
        and (
            getattr(species, "boundary_condition", False)
            or standardize_name(str(identifier)) not in reaction_species
        )
        and standardize_name(str(identifier)) not in event_targets
    }
    possible_algebraic_variables = set(mutable_parameters)
    possible_algebraic_variables.update(mutable_compartments)
    possible_algebraic_variables.update(mutable_algebraic_species)

    def parse_expression(source: str) -> ast.Expression:
        # SBML/BNGL function names that collide with Python keywords remain
        # regular calls in the source expression language.
        safe_source = re.sub(
            r"\b(if|and|or|not)\s*(?=\()",
            lambda match: "bng_" + match.group(1),
            source,
        )
        safe_source = safe_source.replace("^", "**")
        return ast.parse(safe_source, mode="eval")

    function_definitions = {
        standardize_name(str(identifier)): function
        for identifier, function in model.function_definitions.items()
    }
    parsed_function_bodies: Dict[str, Optional[ast.AST]] = {}

    def inline_user_functions(node: ast.AST, stack: tuple[str, ...] = ()) -> ast.AST:
        """Inline pure SBML functions so exact linearity can be established."""

        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            function_key = standardize_name(node.func.id)
            function = function_definitions.get(function_key)
            if (
                function is not None
                and function_key not in stack
                and len(node.args) == len(function.arguments)
                and not node.keywords
            ):
                if function_key not in parsed_function_bodies:
                    try:
                        parsed_function_bodies[function_key] = parse_expression(
                            function.math
                        ).body
                    except (SyntaxError, ValueError):
                        parsed_function_bodies[function_key] = None
                body_template = parsed_function_bodies[function_key]
                body = clone_ast(body_template) if body_template is not None else None
                if body is not None:
                    arguments = {
                        standardize_name(str(name)): inline_user_functions(value, stack)
                        for name, value in zip(function.arguments, node.args)
                    }

                    class SubstituteArguments(ast.NodeTransformer):
                        def visit_Name(self, name_node: ast.Name) -> ast.AST:
                            replacement = arguments.get(standardize_name(name_node.id))
                            return clone_ast(replacement) if replacement else name_node

                    substituted = SubstituteArguments().visit(body)
                    return inline_user_functions(substituted, (*stack, function_key))
        copied = clone_ast(node)
        for field, value in ast.iter_fields(copied):
            if isinstance(value, ast.AST):
                setattr(copied, field, inline_user_functions(value, stack))
            elif isinstance(value, list):
                setattr(
                    copied,
                    field,
                    [
                        (
                            inline_user_functions(item, stack)
                            if isinstance(item, ast.AST)
                            else item
                        )
                        for item in value
                    ],
                )
        return copied

    def render(node: ast.AST) -> str:
        source = re.sub(r"\bbng_(if|and|or|not)\b", r"\1", ast.unparse(node))
        return source.replace("**", "^")

    uses: Dict[str, int] = {}
    parsed: Dict[int, ast.Expression] = {}
    candidates: Dict[int, str] = {}
    for rule in algebraic:
        try:
            expression = parse_expression(str(rule.math))
        except (SyntaxError, ValueError):
            continue
        expression = ast.Expression(body=inline_user_functions(expression.body))
        parsed[id(rule)] = expression
        names = {node.id for node in ast.walk(expression) if isinstance(node, ast.Name)}
        matching_symbols = {
            standardize_name(name)
            for name in names
            if standardize_name(name) in possible_algebraic_variables
        }
        if len(matching_symbols) != 1:
            continue
        variable_key = next(iter(matching_symbols))
        variable = (
            mutable_parameters.get(variable_key)
            or mutable_compartments.get(variable_key)
            or mutable_algebraic_species.get(variable_key)
        )
        if variable is None:
            continue
        key = standardize_name(variable)
        uses[key] = uses.get(key, 0) + 1
        candidates[id(rule)] = variable

    def number(value: float) -> str:
        return format(float(value), ".15g")

    def immutable_symbol_value(identifier: str) -> Optional[float]:
        key = standardize_name(identifier)
        if key in controlled:
            return None
        parameter = next(
            (
                value
                for symbol, value in model.parameters.items()
                if standardize_name(str(symbol)) == key
            ),
            None,
        )
        if parameter is not None:
            return float(parameter.value) if parameter.constant else None
        compartment = next(
            (
                value
                for symbol, value in model.compartments.items()
                if standardize_name(str(symbol)) == key
            ),
            None,
        )
        if compartment is not None:
            return float(compartment.size) if compartment.constant else None
        species = next(
            (
                value
                for symbol, value in model.species.items()
                if standardize_name(str(symbol)) == key
            ),
            None,
        )
        if species is None or not species.constant:
            return None
        species_compartment = model.compartments.get(species.compartment or "")
        if species.compartment and (
            species_compartment is None or not species_compartment.constant
        ):
            return None
        volume = float(species_compartment.size) if species_compartment else 1.0
        amount = float(species.initial_amount)
        concentration = float(species.initial_concentration)
        if species.has_only_substance_units:
            value = amount if species.initial_amount_set else concentration * volume
        elif species.initial_concentration_set:
            value = concentration
        else:
            value = amount / volume if volume else math.nan
        return value if math.isfinite(value) else None

    def numeric(node: ast.AST) -> Optional[float]:
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            value = float(node.value)
            return value if math.isfinite(value) else None
        if isinstance(node, ast.Name):
            value = immutable_symbol_value(node.id)
            return value if value is not None and math.isfinite(value) else None
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = numeric(node.operand)
            if value is None:
                return None
            return value if isinstance(node.op, ast.UAdd) else -value
        if isinstance(node, ast.BinOp) and isinstance(
            node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)
        ):
            left = numeric(node.left)
            right = numeric(node.right)
            if left is None or right is None:
                return None
            try:
                value = {
                    ast.Add: lambda: left + right,
                    ast.Sub: lambda: left - right,
                    ast.Mult: lambda: left * right,
                    ast.Div: lambda: left / right,
                    ast.Pow: lambda: left**right,
                }[type(node.op)]()
            except (ArithmeticError, OverflowError, ValueError):
                return None
            return (
                value
                if isinstance(value, (int, float)) and math.isfinite(value)
                else None
            )
        return None

    def linear(node: ast.AST, variable: str) -> Optional[tuple[float, str]]:
        key = standardize_name(variable)
        if isinstance(node, ast.Name):
            if standardize_name(node.id) == key:
                return 1.0, "0"
            return 0.0, render(node)
        if numeric(node) is not None:
            return 0.0, number(numeric(node) or 0.0)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            inner = linear(node.operand, variable)
            if inner is None:
                return None
            sign = 1.0 if isinstance(node.op, ast.UAdd) else -1.0
            coefficient, remainder = inner
            if remainder == "0":
                remainder = "0"
            elif sign < 0:
                remainder = f"-({remainder})"
            return sign * coefficient, remainder
        if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
            left = linear(node.left, variable)
            right = linear(node.right, variable)
            if left is None or right is None:
                return None
            sign = 1.0 if isinstance(node.op, ast.Add) else -1.0
            left_coef, left_rest = left
            right_coef, right_rest = right
            if left_rest == "0":
                remainder = right_rest if sign > 0 else f"-({right_rest})"
            elif right_rest == "0":
                remainder = left_rest
            else:
                operator = "+" if sign > 0 else "-"
                remainder = f"({left_rest}) {operator} ({right_rest})"
            return left_coef + sign * right_coef, remainder
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
            left = linear(node.left, variable)
            right = linear(node.right, variable)
            if left is None or right is None:
                return None
            left_coef, left_rest = left
            right_coef, right_rest = right
            if left_coef and right_coef:
                return None
            if left_coef:
                scalar = numeric(node.right)
                if scalar is None:
                    return None
                remainder = (
                    "0" if left_rest == "0" else f"({left_rest}) * ({number(scalar)})"
                )
                return left_coef * scalar, remainder
            if right_coef:
                scalar = numeric(node.left)
                if scalar is None:
                    return None
                remainder = (
                    "0" if right_rest == "0" else f"({right_rest}) * ({number(scalar)})"
                )
                return right_coef * scalar, remainder
            return 0.0, render(node)
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            denominator = numeric(node.right)
            numerator = linear(node.left, variable)
            if numerator is None:
                return None
            if denominator is None:
                if numerator[0] == 0:
                    return 0.0, render(node)
                return None
            if denominator == 0:
                return None
            coefficient, remainder = numerator
            return coefficient / denominator, (
                "0" if remainder == "0" else f"({remainder}) / ({number(denominator)})"
            )
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            operator_type = {
                "add": ast.Add,
                "plus": ast.Add,
                "subtract": ast.Sub,
                "minus": ast.Sub,
                "multiply": ast.Mult,
                "times": ast.Mult,
                "divide": ast.Div,
            }.get(node.func.id.lower())
            if operator_type is not None and len(node.args) == 2:
                return linear(
                    ast.BinOp(
                        left=node.args[0],
                        op=operator_type(),
                        right=node.args[1],
                    ),
                    variable,
                )
            if any(
                isinstance(child, ast.Name) and standardize_name(child.id) == key
                for child in ast.walk(node)
            ):
                return None
            return 0.0, render(node)
        if any(
            isinstance(child, ast.Name) and standardize_name(child.id) == key
            for child in ast.walk(node)
        ):
            return None
        return 0.0, render(node)

    replacements: Dict[int, SBMLRule] = {}
    for rule in algebraic:
        variable = candidates.get(id(rule))
        expression = parsed.get(id(rule))
        if variable is None or expression is None:
            continue
        if uses.get(standardize_name(variable)) != 1:
            continue
        form = linear(expression.body, variable)
        if form is None:
            continue
        coefficient, remainder = form
        if not math.isfinite(coefficient) or coefficient == 0:
            continue
        if remainder == "0":
            value = "0"
        elif coefficient == 1:
            value = f"-({remainder})"
        elif coefficient == -1:
            value = remainder
        else:
            value = f"-({remainder}) / ({number(coefficient)})"
        # Keep the output compact for the common x - constant = 0 form.
        try:
            folded = numeric(parse_expression(value).body)
        except (SyntaxError, ValueError):
            folded = None
        if folded is not None:
            value = number(folded)
        replacements[id(rule)] = SBMLRule(
            type="assignment",
            variable=variable,
            math=value,
            math_from_empty_boolean=rule.math_from_empty_boolean,
            metaid=rule.metaid,
            sbo_term=rule.sbo_term,
            notes_xml=rule.notes_xml,
            annotation_xml=rule.annotation_xml,
        )
    if replacements:
        model.rules = [replacements.get(id(rule), rule) for rule in model.rules]


def _lower_delays_of_static_expressions(model: SBMLModel) -> None:
    """Lower delay calls for static values or closed-form time assignments."""

    def _has_delay_or_rate_of_marker() -> bool:
        def has_marker(text: Any) -> bool:
            raw = str(text or "")
            return _RATE_OF_MARKER in raw or "delay" in raw.lower()

        for rule in model.rules:
            if has_marker(rule.math):
                return True
        for reaction in model.reactions.values():
            kl = reaction.kinetic_law
            math_text = (
                kl.get("math", "")
                if isinstance(kl, Mapping)
                else getattr(kl, "math", "")
            )
            if has_marker(math_text):
                return True
        for event in model.events:
            if (
                has_marker(event.trigger)
                or has_marker(event.delay)
                or has_marker(event.priority)
            ):
                return True
            for assignment in event.assignments:
                if has_marker(getattr(assignment, "math", "")):
                    return True
        for assignment in model.initial_assignments:
            if has_marker(assignment.math):
                return True
        for function in model.function_definitions.values():
            if has_marker(function.math):
                return True
        return False

    if not _has_delay_or_rate_of_marker():
        return

    controlled = {
        standardize_name(str(rule.variable)) for rule in model.rules if rule.variable
    }
    controlled.update(
        standardize_name(str(assignment.variable))
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    )
    # An initial assignment keeps its target in effect for every time before
    # the simulation starts, and its value may differ at each of those times
    # (SBML Level 3 Version 2 Core, Sec. 3.4.8, "Initial conditions and
    # special considerations").  A symbol with such an assignment is
    # therefore not a compile-time constant, and a delayed read of it must not
    # be replaced by its value at ``t = 0``.
    controlled.update(
        standardize_name(str(assignment.symbol))
        for assignment in model.initial_assignments
        if getattr(assignment, "symbol", None)
    )
    algebraic_symbols = {
        standardize_name(name)
        for rule in model.rules
        if rule.type == "algebraic"
        for name in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", rule.math)
    }
    intrinsic_functions = {
        "abs",
        "acos",
        "acosh",
        "and",
        "asin",
        "asinh",
        "atan",
        "atanh",
        "ceil",
        "cos",
        "cosh",
        "cot",
        "csc",
        "exp",
        "floor",
        "gcd",
        "if",
        "lcm",
        "ln",
        "log",
        "log10",
        "max",
        "min",
        "not",
        "or",
        "piecewise_undefined",
        "pow",
        "power",
        "quotient",
        "rem",
        "root",
        "sec",
        "sin",
        "sinh",
        "sqrt",
        "tan",
        "tanh",
        "xor",
    }
    intrinsic_functions.update(str(name).lower() for name in model.function_definitions)
    static_symbols: Dict[str, float] = {}
    for name, parameter in model.parameters.items():
        key = standardize_name(name)
        if parameter.constant or key not in controlled:
            static_symbols[name] = float(parameter.value)
    for name, compartment in model.compartments.items():
        key = standardize_name(name)
        if compartment.constant or key not in controlled:
            static_symbols[name] = float(compartment.size)
    assignment_expressions: Dict[str, str] = {}
    ambiguous_assignments: set[str] = set()
    for rule in model.rules:
        if rule.type != "assignment" or not rule.variable:
            continue
        key = standardize_name(str(rule.variable))
        if key in assignment_expressions:
            ambiguous_assignments.add(key)
        else:
            assignment_expressions[key] = str(rule.math or "")
    for key in ambiguous_assignments:
        assignment_expressions.pop(key, None)

    def time_expression(
        expression: str,
        stack: tuple[str, ...] = (),
        extra_static: frozenset[str] = frozenset(),
    ) -> Optional[str]:
        """Inline assignment rules that depend only on time and static symbols."""
        result = str(expression or "")
        identifiers = list(
            dict.fromkeys(re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", result))
        )
        for identifier in identifiers:
            key = standardize_name(identifier)
            if (
                identifier.lower() == "time"
                or identifier.lower() in intrinsic_functions
            ):
                continue
            assignment = assignment_expressions.get(key)
            if assignment is not None:
                if key in stack:
                    return None
                expanded = time_expression(assignment, (*stack, key), extra_static)
                if expanded is None:
                    return None
                result = re.sub(
                    rf"\b{re.escape(identifier)}\b",
                    lambda _match, value=expanded: f"({value})",
                    result,
                )
                continue
            if not is_static(identifier, extra_static):
                return None
        return result

    def is_static(expression: str, extra_static: frozenset[str] = frozenset()) -> bool:
        identifiers = re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", expression)
        for index, identifier in enumerate(identifiers):
            key = standardize_name(identifier)
            if key in extra_static:
                continue
            if key in {"time", "avogadro"}:
                return False
            if identifier.lower() in intrinsic_functions:
                continue
            if key in algebraic_symbols:
                return False
            parameter = next(
                (
                    item
                    for name, item in model.parameters.items()
                    if standardize_name(name) == key
                ),
                None,
            )
            if parameter is not None:
                if parameter.constant or key not in controlled:
                    continue
                return False
            compartment = next(
                (
                    item
                    for name, item in model.compartments.items()
                    if standardize_name(name) == key
                ),
                None,
            )
            if compartment is not None:
                if compartment.constant or key not in controlled:
                    continue
                return False
            species = next(
                (
                    item
                    for name, item in model.species.items()
                    if standardize_name(name) == key
                ),
                None,
            )
            if species is not None:
                compartment = model.compartments.get(str(species.compartment or ""))
                if (
                    (species.constant or species.boundary_condition)
                    and not key in controlled
                    and compartment is not None
                    and compartment.constant
                ):
                    continue
                return False
            return False
        return True

    def is_nonnegative_time_delay(
        expression: str,
        extra_static: frozenset[str],
        extra_symbols: Mapping[str, float],
    ) -> bool:
        """Prove an affine time-dependent delay stays nonnegative for t >= 0."""
        expanded = time_expression(expression, extra_static=extra_static)
        if expanded is None:
            return False
        try:
            node = ast.parse(expanded.replace("^", "**"), mode="eval").body
        except (SyntaxError, ValueError, TypeError):
            return False
        symbols = dict(static_symbols)
        symbols.update(extra_symbols)

        def static_number(value: ast.AST) -> Optional[float]:
            try:
                rendered = ast.unparse(value)
            except (AttributeError, ValueError):
                return None
            if any(
                standardize_name(name) == "time"
                for name in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", rendered)
            ):
                return None
            return _evaluate_static_arithmetic(
                rendered, symbols, model.function_definitions
            )

        def affine_time(value: ast.AST) -> Optional[tuple[float, float]]:
            if isinstance(value, ast.Name) and value.id.lower() == "time":
                return 1.0, 0.0
            constant = static_number(value)
            if constant is not None:
                return 0.0, constant
            if isinstance(value, ast.UnaryOp) and isinstance(
                value.op, (ast.UAdd, ast.USub)
            ):
                inner = affine_time(value.operand)
                if inner is None:
                    return None
                factor = -1.0 if isinstance(value.op, ast.USub) else 1.0
                return factor * inner[0], factor * inner[1]
            if isinstance(value, ast.BinOp) and isinstance(
                value.op, (ast.Add, ast.Sub)
            ):
                left, right = affine_time(value.left), affine_time(value.right)
                if left is None or right is None:
                    return None
                sign = -1.0 if isinstance(value.op, ast.Sub) else 1.0
                return left[0] + sign * right[0], left[1] + sign * right[1]
            if isinstance(value, ast.BinOp) and isinstance(value.op, ast.Mult):
                left, right = affine_time(value.left), affine_time(value.right)
                if left is None or right is None:
                    return None
                if left[0] == 0:
                    return right[0] * left[1], right[1] * left[1]
                if right[0] == 0:
                    return left[0] * right[1], left[1] * right[1]
            if isinstance(value, ast.BinOp) and isinstance(value.op, ast.Div):
                numerator, denominator = (
                    affine_time(value.left),
                    affine_time(value.right),
                )
                if (
                    numerator is not None
                    and denominator is not None
                    and denominator[0] == 0
                    and denominator[1] > 0
                ):
                    return numerator[0] / denominator[1], numerator[1] / denominator[1]
            return None

        coefficients = affine_time(node)
        return (
            coefficients is not None and coefficients[0] >= 0 and coefficients[1] >= 0
        )

    rate_rules: Dict[str, SBMLRule] = {}
    ambiguous_rate_rules: set[str] = set()
    for rule in model.rules:
        if rule.type != "rate" or not rule.variable:
            continue
        key = standardize_name(str(rule.variable))
        if key in rate_rules:
            ambiguous_rate_rules.add(key)
        else:
            rate_rules[key] = rule
    for key in ambiguous_rate_rules:
        rate_rules.pop(key, None)
    event_targets = {
        standardize_name(str(assignment.variable))
        for event in model.events
        for assignment in event.assignments
        if getattr(assignment, "variable", None)
    }
    initial_assignment_targets = {
        standardize_name(str(assignment.symbol))
        for assignment in model.initial_assignments
        if assignment.symbol
    }

    def reaction_affine_derivative(
        species: SBMLSpecies,
    ) -> Optional[tuple[float, float]]:
        """Derive an affine ODE from reactions with affine target fluxes."""
        if species.boundary_condition:
            return None
        factor_id = species.conversion_factor or model.conversion_factor
        conversion = 1.0
        if factor_id:
            conversion_parameter = next(
                (
                    item
                    for name, item in model.parameters.items()
                    if standardize_name(name) == standardize_name(str(factor_id))
                ),
                None,
            )
            if conversion_parameter is None or not conversion_parameter.constant:
                return None
            conversion = float(conversion_parameter.value)
        compartment = model.compartments.get(str(species.compartment or ""))
        if compartment is None or not compartment.constant or compartment.size <= 0:
            return None
        coefficient_sum = 0.0
        offset_sum = 0.0
        affected = False
        target = standardize_name(species.id)

        def affine(
            node: ast.AST, symbols: Mapping[str, float]
        ) -> Optional[tuple[float, float]]:
            if isinstance(node, ast.Name) and standardize_name(node.id) == target:
                return 1.0, 0.0
            try:
                static = _evaluate_static_arithmetic(
                    ast.unparse(node), dict(symbols), model.function_definitions
                )
            except (AttributeError, ValueError):
                static = None
            if static is not None:
                return 0.0, static
            if isinstance(node, ast.UnaryOp) and isinstance(
                node.op, (ast.UAdd, ast.USub)
            ):
                inner = affine(node.operand, symbols)
                if inner is None:
                    return None
                factor = -1.0 if isinstance(node.op, ast.USub) else 1.0
                return factor * inner[0], factor * inner[1]
            if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
                left, right = affine(node.left, symbols), affine(node.right, symbols)
                if left is None or right is None:
                    return None
                sign = -1.0 if isinstance(node.op, ast.Sub) else 1.0
                return left[0] + sign * right[0], left[1] + sign * right[1]
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
                left, right = affine(node.left, symbols), affine(node.right, symbols)
                if left is None or right is None:
                    return None
                if left[0] == 0:
                    return right[0] * left[1], right[1] * left[1]
                if right[0] == 0:
                    return left[0] * right[1], left[1] * right[1]
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
                numerator, denominator = (
                    affine(node.left, symbols),
                    affine(node.right, symbols),
                )
                if (
                    numerator is not None
                    and denominator is not None
                    and denominator[0] == 0
                    and denominator[1] != 0
                ):
                    return numerator[0] / denominator[1], numerator[1] / denominator[1]
            return None

        for reaction in model.reactions.values():
            net = 0.0
            for reference, sign in (
                *((item, -1.0) for item in reaction.reactants),
                *((item, 1.0) for item in reaction.products),
            ):
                if standardize_name(str(reference.species)) != target:
                    continue
                if getattr(reference, "variable_stoichiometry", False):
                    return None
                try:
                    coefficient = float(reference.stoichiometry)
                except (TypeError, ValueError):
                    return None
                if not math.isfinite(coefficient) or coefficient < 0:
                    return None
                net += sign * coefficient
            if net == 0:
                continue
            affected = True
            law = reaction.kinetic_law
            if law is None:
                return None
            expression = (
                law.get("math", "")
                if isinstance(law, Mapping)
                else getattr(law, "math", "")
            )
            local_parameters = (
                law.get("localParameters", [])
                if isinstance(law, Mapping)
                else getattr(law, "local_parameters", [])
            )
            symbols = dict(static_symbols)
            for parameter in local_parameters or []:
                name = (
                    parameter.get("id")
                    if isinstance(parameter, Mapping)
                    else getattr(parameter, "id", None)
                )
                value = (
                    parameter.get("value")
                    if isinstance(parameter, Mapping)
                    else getattr(parameter, "value", None)
                )
                try:
                    if name:
                        symbols[str(name)] = float(value)
                except (TypeError, ValueError):
                    return None
            try:
                expression_ast = ast.parse(
                    str(expression or "").replace("^", "**"), mode="eval"
                ).body
                flux = affine(expression_ast, symbols)
            except (SyntaxError, ValueError, TypeError):
                flux = None
            if flux is None:
                return None
            coefficient_sum += net * flux[0] * conversion
            offset_sum += net * flux[1] * conversion
        if not species.has_only_substance_units:
            coefficient_sum /= float(compartment.size)
            offset_sum /= float(compartment.size)
        if not math.isfinite(coefficient_sum) or not math.isfinite(offset_sum):
            return None
        return (coefficient_sum, offset_sum) if affected else None

    reaction_rate_rules = {
        standardize_name(species.id): derivative
        for species in model.species.values()
        if (derivative := reaction_affine_derivative(species)) is not None
    }

    def delayed_constant_rate(value: str, duration: str) -> Optional[str]:
        """Return exact delayed history for a scalar affine rate rule."""
        key = standardize_name(value)
        rule = rate_rules.get(key)
        if key in ambiguous_rate_rules:
            return None
        if key in event_targets or key in initial_assignment_targets:
            return None
        initial: Optional[float] = None
        parameter = next(
            (
                item
                for name, item in model.parameters.items()
                if standardize_name(name) == key
            ),
            None,
        )
        compartment = next(
            (
                item
                for name, item in model.compartments.items()
                if standardize_name(name) == key
            ),
            None,
        )
        species: Optional[SBMLSpecies] = None
        slope: Optional[tuple[float, float]] = None
        if parameter is not None:
            initial = float(parameter.value)
        elif compartment is not None:
            initial = float(compartment.size)
        else:
            species = next(
                (
                    item
                    for name, item in model.species.items()
                    if standardize_name(name) == key
                ),
                None,
            )
            if species is not None:
                compartment = model.compartments.get(str(species.compartment or ""))
                if compartment is None or compartment.size <= 0:
                    return None
                if species.has_only_substance_units:
                    initial = float(species.initial_amount)
                elif species.initial_concentration_set:
                    initial = float(species.initial_concentration)
                else:
                    initial = float(species.initial_amount) / float(compartment.size)
                if rule is None:
                    slope = reaction_rate_rules.get(key)
        if initial is None:
            return None
        symbols = dict(static_symbols)

        def static_value(node: ast.AST) -> Optional[float]:
            try:
                expression = ast.unparse(node)
            except (AttributeError, ValueError):
                return None
            return _evaluate_static_arithmetic(
                expression, symbols, model.function_definitions
            )

        def affine(node: ast.AST) -> Optional[tuple[float, float]]:
            if isinstance(node, ast.Name) and standardize_name(node.id) == key:
                return 1.0, 0.0
            constant = static_value(node)
            if constant is not None:
                return 0.0, constant
            if isinstance(node, ast.UnaryOp) and isinstance(
                node.op, (ast.UAdd, ast.USub)
            ):
                inner = affine(node.operand)
                if inner is None:
                    return None
                sign = -1.0 if isinstance(node.op, ast.USub) else 1.0
                return sign * inner[0], sign * inner[1]
            if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
                left, right = affine(node.left), affine(node.right)
                if left is None or right is None:
                    return None
                sign = -1.0 if isinstance(node.op, ast.Sub) else 1.0
                return left[0] + sign * right[0], left[1] + sign * right[1]
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
                left, right = affine(node.left), affine(node.right)
                if left is None or right is None:
                    return None
                if left[0] == 0:
                    return right[0] * left[1], right[1] * left[1]
                if right[0] == 0:
                    return left[0] * right[1], left[1] * right[1]
                return None
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
                numerator, denominator = affine(node.left), affine(node.right)
                if (
                    numerator is None
                    or denominator is None
                    or denominator[0] != 0
                    or denominator[1] == 0
                ):
                    return None
                return numerator[0] / denominator[1], numerator[1] / denominator[1]
            return None

        if rule is not None:
            try:
                formula = str(rule.math or "").replace("^", "**")
                derivative = affine(ast.parse(formula, mode="eval").body)
            except (SyntaxError, ValueError, TypeError):
                derivative = None
            if derivative is None:
                return None
            linear, offset = derivative
        elif species is not None and slope is not None:
            linear, offset = slope
        else:
            return None
        shifted_time = f"(time - ({duration}))"
        if linear == 0:
            evolved = f"{initial:.15g} + ({offset:.15g}) * {shifted_time}"
        else:
            equilibrium = offset / linear
            evolved = (
                f"({initial:.15g} + ({equilibrium:.15g})) * "
                f"exp(({linear:.15g}) * {shifted_time}) - ({equilibrium:.15g})"
            )
        return f"if({shifted_time} <= 0, {initial:.15g}, {evolved})"

    def replace(
        expression: str,
        extra_static: frozenset[str] = frozenset(),
        extra_symbols: Optional[Mapping[str, float]] = None,
        *,
        lower_affine_history: bool = True,
    ) -> str:
        extra_symbols = extra_symbols or {}
        result: List[str] = []
        cursor = 0
        while True:
            match = re.search(r"\bdelay\s*\(", expression[cursor:], re.IGNORECASE)
            if match is None:
                result.append(expression[cursor:])
                break
            start = cursor + match.start()
            opening = cursor + match.end() - 1
            depth = 1
            separator: Optional[int] = None
            closing: Optional[int] = None
            for index in range(opening + 1, len(expression)):
                char = expression[index]
                if char == "(":
                    depth += 1
                elif char == ")":
                    depth -= 1
                    if depth == 0:
                        closing = index
                        break
                elif char == "," and depth == 1 and separator is None:
                    separator = index
            if closing is None or separator is None:
                result.append(expression[cursor:])
                break
            first = replace(
                expression[opening + 1 : separator].strip(),
                extra_static,
                extra_symbols,
                lower_affine_history=lower_affine_history,
            )
            second = replace(
                expression[separator + 1 : closing].strip(),
                extra_static,
                extra_symbols,
                lower_affine_history=lower_affine_history,
            )
            try:
                zero_delay = float(second) == 0.0
            except ValueError:
                zero_delay = False
            shifted: Optional[str] = None
            delay_symbols = dict(static_symbols)
            delay_symbols.update(extra_symbols)
            delay_value = _evaluate_static_arithmetic(
                second, delay_symbols, model.function_definitions
            )
            nonnegative_time_delay = is_nonnegative_time_delay(
                second, extra_static, extra_symbols
            )
            if (
                not zero_delay
                and (
                    (delay_value is not None and delay_value >= 0)
                    or nonnegative_time_delay
                )
                and (is_static(second, extra_static) or nonnegative_time_delay)
            ):
                # A delayed read of a rate observes zero while the delayed
                # time is still before the start of the simulation.
                rate_of_body = _marked_rate_of_body(first)
                delayed_expression = rate_of_body if rate_of_body is not None else first
                delayed_symbols = {
                    standardize_name(identifier)
                    for identifier in re.findall(
                        r"\b[A-Za-z_][A-Za-z0-9_]*\b", delayed_expression
                    )
                }
                defer_affine_history = not lower_affine_history and bool(
                    delayed_symbols & (set(rate_rules) | set(reaction_rate_rules))
                )
                expanded_first = (
                    None
                    if defer_affine_history
                    else time_expression(delayed_expression, extra_static=extra_static)
                )
                if expanded_first is not None and re.search(
                    r"\btime\b", expanded_first, re.IGNORECASE
                ):
                    shifted_time = f"(time - ({second}))"
                    shifted = re.sub(
                        r"\btime\b",
                        lambda _match, replacement=shifted_time: replacement,
                        expanded_first,
                        flags=re.IGNORECASE,
                    )
                if shifted is None:
                    identifiers = list(
                        dict.fromkeys(
                            re.findall(
                                r"\b[A-Za-z_][A-Za-z0-9_]*\b", delayed_expression
                            )
                        )
                    )
                    dynamic = [
                        identifier
                        for identifier in identifiers
                        if standardize_name(identifier) in rate_rules
                        or standardize_name(identifier) in reaction_rate_rules
                    ]
                    # A delayed read is evaluated at ``t - duration``: the
                    # simulation time inside the delayed expression moves with
                    # it, and the states it reads are replaced by their own
                    # history.
                    delayed_first = delayed_expression
                    safe = bool(dynamic) and lower_affine_history
                    for identifier in identifiers:
                        if identifier in dynamic or is_static(identifier, extra_static):
                            continue
                        safe = False
                        break
                    if safe:
                        shifted_expression = delayed_first
                        for identifier in dynamic:
                            history = delayed_constant_rate(identifier, second)
                            if history is None:
                                safe = False
                                break
                            shifted_expression = re.sub(
                                rf"\b{re.escape(identifier)}\b",
                                lambda _match, replacement=history: f"({replacement})",
                                shifted_expression,
                            )
                        if safe:
                            shifted = shifted_expression
                    elif lower_affine_history and re.fullmatch(
                        r"[A-Za-z_][A-Za-z0-9_]*", first
                    ):
                        shifted = delayed_constant_rate(first, second)
                if shifted is not None and rate_of_body is not None:
                    # A rate is zero before the simulation starts, so a delayed
                    # read of one is zero while the delayed time is negative.
                    shifted = f"if(time < ({second}), 0, {shifted})"
            result.append(expression[cursor:start])
            result.append(
                first
                if zero_delay or is_static(first, extra_static)
                else shifted if shifted is not None else f"delay({first}, {second})"
            )
            cursor = closing + 1
        return "".join(result)

    def update_law(law: Any) -> None:
        if isinstance(law, Mapping):
            local_parameters = law.get("localParameters", [])
        else:
            local_parameters = getattr(law, "local_parameters", [])
        local_names = frozenset(
            standardize_name(
                str(
                    parameter.get("id")
                    if isinstance(parameter, Mapping)
                    else getattr(parameter, "id", "")
                )
            )
            for parameter in (local_parameters or [])
            if (
                parameter.get("id")
                if isinstance(parameter, Mapping)
                else getattr(parameter, "id", None)
            )
        )
        local_values: Dict[str, float] = {}
        for parameter in local_parameters or []:
            name = (
                parameter.get("id")
                if isinstance(parameter, Mapping)
                else getattr(parameter, "id", None)
            )
            value = (
                parameter.get("value")
                if isinstance(parameter, Mapping)
                else getattr(parameter, "value", None)
            )
            try:
                if name:
                    local_values[str(name)] = float(value)
            except (TypeError, ValueError):
                continue
        updated = replace(
            (
                str(law.get("math", "") or "")
                if isinstance(law, Mapping)
                else str(getattr(law, "math", "") or "")
            ),
            local_names,
            local_values,
        ).replace(_RATE_OF_MARKER, "")
        if isinstance(law, Mapping):
            law["math"] = updated
        if hasattr(law, "math"):
            # A mapping-compatible kinetic law keeps the expression both as a
            # mapping item and as an attribute; both have to agree.
            law.math = updated

    for reaction in model.reactions.values():
        update_law(reaction.kinetic_law)
    for rule in model.rules:
        rule.math = replace(rule.math).replace(_RATE_OF_MARKER, "")
    for function in model.function_definitions.values():
        function.math = replace(function.math).replace(_RATE_OF_MARKER, "")
    for event in model.events:
        event.trigger = replace(event.trigger, lower_affine_history=False).replace(
            _RATE_OF_MARKER, ""
        )
        event.delay = (
            replace(event.delay).replace(_RATE_OF_MARKER, "")
            if event.delay
            else event.delay
        )
        event.priority = (
            replace(event.priority).replace(_RATE_OF_MARKER, "")
            if event.priority
            else event.priority
        )
        for assignment in event.assignments:
            if hasattr(assignment, "math"):
                assignment.math = replace(
                    assignment.math, lower_affine_history=False
                ).replace(_RATE_OF_MARKER, "")
    for assignment in model.initial_assignments:
        assignment.math = replace(assignment.math).replace(_RATE_OF_MARKER, "")

    expressions = [rule.math for rule in model.rules]
    expressions.extend(
        function.math for function in model.function_definitions.values()
    )
    expressions.extend(assignment.math for assignment in model.initial_assignments)
    for reaction in model.reactions.values():
        law = reaction.kinetic_law
        if law is not None:
            expressions.append(
                str(
                    law.get("math", "")
                    if isinstance(law, Mapping)
                    else getattr(law, "math", "")
                )
            )
    for event in model.events:
        expressions.extend([event.trigger, event.delay, event.priority])
        expressions.extend(
            str(getattr(assignment, "math", "")) for assignment in event.assignments
        )
    if not any(
        re.search(r"\bdelay\s*\(", str(expression or ""), re.IGNORECASE)
        for expression in expressions
    ):
        model.import_warnings = [
            warning
            for warning in model.import_warnings
            if not (
                warning.get("category") == "mathml"
                and "delay" in str(warning.get("message", "")).lower()
            )
        ]


class SBMLParser:
    """Parse SBML text into the atomizer's stable intermediate model."""

    def parse(
        self,
        sbml_string: str,
        source_path: Optional[Path] = None,
        native_dae_runtime: bool = False,
    ) -> SBMLModel:
        original_packages = _declared_package_uris(sbml_string)
        original_comp_constructs = _has_comp_constructs(sbml_string)
        checksum_warnings = (
            _comp_checksum_warnings(sbml_string, source_path)
            if original_comp_constructs
            else []
        )
        sbml_string, comp_failure = _flatten_comp_package(sbml_string, source_path)
        original_arrays_constructs = has_arrays_constructs(sbml_string)
        sbml_string, arrays_failure = flatten_arrays_package(sbml_string)
        try:
            root = ET.fromstring(sbml_string)
        except ET.ParseError as exc:
            raise ValueError(f"Invalid SBML XML: {exc}") from exc
        element_parents = {child: parent for parent in root.iter() for child in parent}
        core_namespace = re.compile(
            r"^https?://www\.sbml\.org/sbml/level3/version\d+/core$",
            re.IGNORECASE,
        )
        req_uri = "http://www.sbml.org/sbml/level3/version1/req/version1"
        req_changed_math = []
        for element in root.iter():
            tag = str(getattr(element, "tag", ""))
            if not (tag.startswith("{") and "}" in tag):
                continue
            namespace, _, local_name = tag[1:].partition("}")
            if namespace != req_uri or local_name != "listOfChangedMaths":
                continue
            parent = element_parents.get(element)
            parent_tag = str(getattr(parent, "tag", ""))
            if not (parent_tag.startswith("{") and "}" in parent_tag):
                continue
            parent_namespace, _, _ = parent_tag[1:].partition("}")
            if not core_namespace.match(parent_namespace):
                continue
            # req records are optional children of an SBase carrying a
            # mathematical expression.  Annotation payloads may contain
            # arbitrary XML with the same names, so namespace and parent
            # alone do not make that markup an active req record.
            has_core_math = any(
                str(getattr(child, "tag", ""))
                == "{http://www.w3.org/1998/Math/MathML}math"
                for child in parent
            )
            if not has_core_math:
                continue
            if any(
                str(getattr(child, "tag", "")) == f"{{{req_uri}}}changedMath"
                for child in element
            ):
                req_changed_math.append(element)
        if req_changed_math:
            raise ValueError(
                "Unsupported SBML req changedMath record: package changes to "
                "mathematical semantics are not resolved by the Atomizer."
            )
        model_element = next(
            (element for element in root.iter() if _local_name(element.tag) == "model"),
            None,
        )
        if model_element is None:
            raise ValueError("SBML document has no model")
        declared_packages = _declared_package_uris(sbml_string)
        result = self._parse_xml_model(
            root,
            model_element,
            declared_packages,
            native_dae_runtime=native_dae_runtime,
        )
        result.import_warnings.extend(checksum_warnings)
        for warning in checksum_warnings:
            logger.warning("SBM022", f"[compChecksum] {warning['message']}")
        if "comp" in original_packages and original_comp_constructs:
            if comp_failure is None:
                result.import_warnings.append(
                    {
                        "category": "compFlattened",
                        "message": (
                            "SBML comp hierarchy was flattened before Atomizer import."
                        ),
                        "count": 1,
                        "severity": "info",
                    }
                )
            else:
                result.import_warnings.append(
                    {
                        "category": "compFlattening",
                        "message": comp_failure,
                        "count": 1,
                        "severity": "dropped",
                    }
                )
            result.import_warnings = [
                coerce_import_warning(warning) for warning in result.import_warnings
            ]
        if original_arrays_constructs:
            if arrays_failure is None:
                result.import_warnings.append(
                    {
                        "category": "arraysFlattened",
                        "message": (
                            "SBML arrays package was statically flattened before "
                            "Atomizer import."
                        ),
                        "count": 1,
                        "severity": "info",
                    }
                )
            else:
                result.import_warnings.append(
                    {
                        "category": "arraysFlattening",
                        "message": arrays_failure,
                        "count": 1,
                        "severity": "dropped",
                    }
                )
            result.import_warnings = [
                coerce_import_warning(warning) for warning in result.import_warnings
            ]
        return result

    @staticmethod
    def _xml_math(parent: Optional[Any]) -> str:
        if parent is None:
            return ""
        math_element = (
            parent
            if _local_name(getattr(parent, "tag", "")) == "math"
            else _first_child(parent, "math")
        )
        if math_element is None:
            formula = _attribute(parent, "formula", "")
            return str(formula or "").strip()
        formula = _mathml_to_formula(math_element)
        if formula:
            return formula
        # Small fixtures and some libSBML XML exports use a formula attribute
        # on an otherwise empty <math/> element. Preserve it as a compatibility
        # fallback; a genuinely empty MathML node still returns "".
        return str(_attribute(math_element, "formula", "") or "").strip()

    @staticmethod
    def _constant_constraint_value(constraint: Any) -> Optional[bool]:
        """Evaluate only literal Boolean constraints without model symbols.

        SBML constraints apply for the whole simulation.  A literal result is
        therefore safe to fold; expressions that reference model state must
        remain unsupported until the simulation runtime checks them.
        """
        math_element = _first_child(constraint, "math")
        if math_element is None:
            return None

        def evaluate(node: Any) -> Optional[Any]:
            name = _local_name(getattr(node, "tag", "")).lower()
            if name == "true":
                return True
            if name == "false":
                return False
            if name == "cn":
                number_type = str(_attribute(node, "type", "real") or "real").lower()
                try:
                    if number_type == "rational":
                        separator = next(
                            (
                                child
                                for child in list(node)
                                if _local_name(child.tag) == "sep"
                            ),
                            None,
                        )
                        if separator is None or len(list(node)) != 1:
                            return None
                        return Fraction(
                            int((node.text or "").strip()),
                            int((separator.tail or "").strip()),
                        )
                    if number_type == "e-notation":
                        separator = next(
                            (
                                child
                                for child in list(node)
                                if _local_name(child.tag) == "sep"
                            ),
                            None,
                        )
                        if separator is None or len(list(node)) != 1:
                            return None
                        exponent = int((separator.tail or "").strip())
                        if abs(exponent) > 308:
                            return None
                        scale = (
                            Fraction(10**exponent)
                            if exponent >= 0
                            else Fraction(1, 10**-exponent)
                        )
                        return Fraction((node.text or "").strip()) * scale
                    if number_type not in {"integer", "real"} or list(node):
                        return None
                    return Fraction((node.text or "").strip())
                except (ValueError, ZeroDivisionError):
                    return None
            if name != "apply":
                return None
            children = list(node)
            if len(children) < 2:
                return None
            operator = _local_name(getattr(children[0], "tag", "")).lower()
            values = [evaluate(child) for child in children[1:]]
            if any(value is None for value in values):
                return None
            try:
                if (
                    operator == "not"
                    and len(values) == 1
                    and isinstance(values[0], bool)
                ):
                    return not bool(values[0])
                if operator in {"and", "or", "xor"} and all(
                    isinstance(value, bool) for value in values
                ):
                    if operator == "and":
                        return all(values)
                    if operator == "or":
                        return any(values)
                    return sum(values) % 2 == 1
                if len(values) == 2:
                    left, right = values
                    if operator in {"lt", "leq", "gt", "geq"} and (
                        isinstance(left, bool) or isinstance(right, bool)
                    ):
                        return None
                    if operator in {"eq", "neq"} and type(left) is not type(right):
                        return None
                    if operator == "lt":
                        return left < right
                    if operator == "leq":
                        return left <= right
                    if operator == "gt":
                        return left > right
                    if operator == "geq":
                        return left >= right
                    if operator == "eq":
                        return left == right
                    if operator == "neq":
                        return left != right
            except (TypeError, ValueError, OverflowError, ZeroDivisionError):
                return None
            return None

        children = list(math_element)
        if len(children) != 1:
            return None
        value = evaluate(children[0])
        return value if isinstance(value, bool) else None

    @staticmethod
    def _mathml_import_warnings(root: Any) -> List[Dict[str, Any]]:
        """Collect the source parser's diagnostics for lossy MathML constructs."""

        messages: "OrderedDict[str, List[Any]]" = OrderedDict()

        def add(message: str, category: str = "mathml") -> None:
            entry = messages.get(message)
            if entry is None:
                entry = [0, category]
                messages[message] = entry
            entry[0] += 1

        # A MathML ``<apply>`` names its operator with its first child.  When
        # that child is a ``<ci>``, the operator is a function call, and SBML
        # defines such a call only for a declared ``<functionDefinition>``
        # (or for the factor laws the writer supports).  An operator that
        # names nothing is not a rate expression at all: the emitted rule
        # would call a function the model never declares, and the generated
        # BNGL would not parse.
        declared_functions = {
            str(_attribute(element, "id", "") or "")
            for element in root.iter()
            if _local_name(element.tag).lower() == "functiondefinition"
        }
        declared_functions.discard("")
        factor_law_operators = {"sat", "mm", "hill"}

        for math_element in root.iter():
            if _local_name(math_element.tag).lower() != "math":
                continue
            for element in math_element.iter():
                tag = _local_name(element.tag).lower()
                if tag == "apply":
                    children = list(element)
                    if not children:
                        continue
                    operator = children[0]
                    if _local_name(operator.tag).lower() != "ci":
                        continue
                    name = str(operator.text or "").strip()
                    if (
                        name
                        and name not in declared_functions
                        and name.lower() not in factor_law_operators
                    ):
                        add(
                            f"<apply> uses the undefined operator '{name}'; the "
                            "model names no such function, so the rate expression "
                            "cannot be represented."
                        )
                elif tag in {"gcd", "lcm"}:
                    add(
                        f"<{tag}> used in math; the engine does not provide it. Emitted as {tag}(...)."
                    )
                elif tag == "cn" and any(
                    _local_name(child.tag).lower() == "sep" for child in list(element)
                ):
                    number_type = str(_attribute(element, "type", "") or "").lower()
                    # ``sep`` is also the required separator for SBML's
                    # e-notation form (mantissa <sep/> exponent).  That form
                    # is already lowered exactly above; only a missing or
                    # otherwise unknown type needs the conservative
                    # rational-interpretation diagnostic.  SBML Level 3
                    # Version 2 Core validation rule 10207 permits only
                    # "e-notation", "real", "integer" and "rational" here, so
                    # any other type is a malformed source document.
                    if number_type not in {"rational", "e-notation", "enotation"}:
                        add(
                            "<cn> with <sep/> and a type outside the "
                            "SBML-permitted set (e-notation, real, integer, "
                            "rational) is not valid SBML; it is read as a "
                            "rational number.",
                            category="invalidSource",
                        )

        return [
            {
                "category": category,
                "message": message,
                "count": count,
                "severity": "approximated",
            }
            for message, (count, category) in messages.items()
        ]

    @staticmethod
    def _xml_items(model: Any, container: str, item: str) -> List[Any]:
        parent = _first_child(model, container)
        return list(_children(parent, item)) if parent is not None else []

    @staticmethod
    def _register_alias(
        aliases: Dict[str, str], alias_raw: Any, canonical_id: str
    ) -> None:
        """Register the source parser's direct, collapsed, and BNGL aliases."""

        direct = str(alias_raw or "").strip()
        if not direct:
            return
        candidates = (direct, re.sub(r"\s+", " ", direct), standardize_name(direct))
        seen = set()
        for alias in candidates:
            key = str(alias or "").strip()
            if not key or key in seen:
                continue
            seen.add(key)
            existing = aliases.get(key)
            if existing is None or existing == canonical_id:
                aliases[key] = canonical_id

    @staticmethod
    def _reassert_raw_id_aliases(
        aliases: Dict[str, str], raw_ids: Mapping[str, str]
    ) -> None:
        """Reassert exact SBML ids as the authoritative alias keys.

        Two separate collisions have to be settled here.  A display name can
        standardize to the same spelling as a different raw id
        (``kscig'`` -> ``kscig``), and one raw id can be another raw id's
        standardized form (``k-1`` -> ``k_1``).  In both cases the exact id
        wins, so every raw id is written back last and a standardized
        spelling is only given a key when no raw id already claims it.
        After this pass each raw id resolves to the canonical id of the very
        parameter it was declared for.
        """

        claimed = set(raw_ids)
        for raw_id, canonical in raw_ids.items():
            aliases[raw_id] = canonical
            normalized = standardize_name(raw_id)
            if normalized not in claimed:
                aliases[normalized] = canonical

    @staticmethod
    def _normalize_formula_identifiers(
        formula: Any, *alias_maps: Optional[Dict[str, str]]
    ) -> str:
        """Rewrite reference aliases without touching longer identifiers.

        An alias map translates *source* spellings into canonical ids; it is
        not a chain of renames, and a canonical id is an output of the map
        rather than an input to it.  A raw id can nevertheless also be a
        source spelling: parameters ``k-1`` and ``k_1`` both standardize to
        ``k_1``, so the canonical id of the first is an alias *key* of the
        second.  Every token is therefore resolved in one pass and a
        replacement is never re-examined against the map -- applying the
        aliases one after another lets an earlier replacement feed a later
        rule and silently retarget the reference.

        Where several maps are supplied, the earlier one wins: a
        reaction-local parameter shadows a global parameter of the same name.
        """

        normalized = str(formula or "")
        if not normalized:
            return normalized
        mapping: Dict[str, str] = {}
        claimed: Set[str] = set()
        # Fast path: extract identifiers occurring in ``normalized`` once and
        # check only those keys against the supplied alias maps.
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
            # Longest alternative first. The trailing lookahead already makes
            # the match unambiguous, but ordering by length keeps the engine from
            # backtracking through every shorter prefix of a longer alias.
            alternatives = "|".join(
                re.escape(alias) for alias in sorted(mapping, key=len, reverse=True)
            )
            pattern = re.compile(
                rf"(?<![A-Za-z0-9_])(?:{alternatives})(?![A-Za-z0-9_])(?!\s*\()"
            )
            normalized = pattern.sub(lambda match: mapping[match.group(0)], normalized)
        # The SBML ``time`` csymbol is the simulation clock, not a model
        # symbol, so it is restored to the clock spelling only now that the
        # model identifiers have been rewritten.
        return normalized.replace(_TIME_CSYMBOL_TOKEN, "time")

    @staticmethod
    def _parse_xml_model(
        root: Any,
        model: Any,
        declared_packages: Optional[Any] = None,
        native_dae_runtime: bool = False,
    ) -> SBMLModel:
        compartments = SBMLParser._parse_xml_compartments(model)
        species = SBMLParser._parse_xml_species(model)
        parameter_warnings: List[Dict[str, Any]] = []
        parameter_aliases: Dict[str, str] = {}
        parameters = SBMLParser._parse_xml_parameters(
            model, parameter_warnings, parameter_aliases
        )
        # SBML formulas resolve exact SId references in the model-wide symbol
        # namespace. A parameter's human-readable name must not shadow an
        # exact species, compartment, function, reaction, or speciesReference
        # ID (for example, parameter ``Infected_0`` named ``Infected``
        # alongside species ``Infected``). Remove only the conflicting
        # non-parameter alias; exact parameter IDs remain available when
        # referenced explicitly.
        raw_parameter_ids = {
            str(_attribute(item, "id", "") or "")
            for item in SBMLParser._xml_items(model, "listOfParameters", "parameter")
            if _attribute(item, "id")
        }
        function_ids = [
            str(_attribute(item, "id", "") or "")
            for item in SBMLParser._xml_items(
                model, "listOfFunctionDefinitions", "functionDefinition"
            )
            if _attribute(item, "id")
        ]
        reaction_ids: List[str] = []
        species_reference_ids: List[str] = []
        reaction_parent = _first_child(model, "listOfReactions")
        if reaction_parent is not None:
            for rxn in list(reaction_parent):
                if _local_name(rxn.tag) not in {"reaction", "intraSpeciesReaction"}:
                    continue
                rxn_id = str(_attribute(rxn, "id", "") or "")
                if rxn_id:
                    reaction_ids.append(rxn_id)
                for ref_list_name in ("listOfReactants", "listOfProducts"):
                    ref_parent = _first_child(rxn, ref_list_name)
                    if ref_parent is None:
                        continue
                    for ref in _children(ref_parent, "speciesReference"):
                        ref_id = str(_attribute(ref, "id", "") or "")
                        if ref_id:
                            species_reference_ids.append(ref_id)
        exact_parameter_ids = set(parameters) | raw_parameter_ids
        non_parameter_entity_ids = [
            *species,
            *compartments,
            *function_ids,
            *reaction_ids,
            *species_reference_ids,
        ]
        for symbol_id in non_parameter_entity_ids:
            for alias in {str(symbol_id), standardize_name(str(symbol_id))}:
                if alias not in exact_parameter_ids:
                    parameter_aliases.pop(alias, None)
        protected_entity_ids = set(non_parameter_entity_ids) | exact_parameter_ids
        non_param_protected_ids = set(non_parameter_entity_ids)
        renamed_time_species: Optional[str] = None
        if "time" in species:
            candidate = standardize_name("time")
            suffix = 1
            while candidate in protected_entity_ids:
                candidate = f"time_id_{suffix}"
                suffix += 1
            renamed_time_species = candidate
            remapped_species: Dict[str, SBMLSpecies] = OrderedDict()
            for sp_key, sp_item in species.items():
                if sp_key == "time":
                    sp_item.id = candidate
                    remapped_species[candidate] = sp_item
                else:
                    remapped_species[sp_key] = sp_item
            species = remapped_species
            parameter_aliases["time"] = candidate
            protected_entity_ids.add(candidate)
            non_param_protected_ids.add(candidate)
        math_warnings: List[Dict[str, Any]] = []
        level = _attribute(root, "level")
        try:
            level_value = int(level) if level is not None else None
        except (TypeError, ValueError):
            level_value = None
        version = _attribute(root, "version")
        try:
            version_value = int(version) if version is not None else None
        except (TypeError, ValueError):
            version_value = None
        reactions = SBMLParser._parse_xml_reactions(
            model,
            parameter_aliases,
            math_warnings,
            protected_entity_ids=protected_entity_ids,
            non_param_protected_ids=non_param_protected_ids,
        )
        rules = SBMLParser._parse_xml_rules(
            model,
            parameter_aliases,
            math_warnings,
            level=level_value,
            version=version_value,
        )
        functions = SBMLParser._parse_xml_functions(
            model,
            parameter_aliases,
            math_warnings,
            level=level_value,
            version=version_value,
        )
        events = SBMLParser._parse_xml_events(
            model,
            parameter_aliases,
            level=level_value,
            version=version_value,
        )
        initial_assignments = SBMLParser._parse_xml_initial_assignments(
            model,
            parameter_aliases,
            math_warnings,
            level=level_value,
            version=version_value,
        )
        if renamed_time_species is not None:
            for reaction in reactions.values():
                for ref in reaction.reactants:
                    if ref.species == "time":
                        ref.species = renamed_time_species
                for ref in reaction.products:
                    if ref.species == "time":
                        ref.species = renamed_time_species
                reaction.modifiers = [
                    renamed_time_species if mod == "time" else mod
                    for mod in reaction.modifiers
                ]
            for rule in rules:
                if rule.variable == "time":
                    rule.variable = renamed_time_species
            for event in events:
                for assignment in event.assignments:
                    if assignment.variable == "time":
                        assignment.variable = renamed_time_species
            for assignment in initial_assignments:
                if assignment.symbol == "time":
                    assignment.symbol = renamed_time_species
        species_by_compartment: Dict[str, List[str]] = OrderedDict()
        for species_id, item in species.items():
            species_by_compartment.setdefault(item.compartment, []).append(species_id)
        model_id = str(_attribute(model, "id", "model") or "model")
        declared_package_uris = (
            dict(declared_packages)
            if isinstance(declared_packages, dict)
            else {str(package).lower(): "" for package in (declared_packages or [])}
        )
        package_required = {
            package: _bool(root.attrib.get("{" + uri + "}required"), False)
            for package, uri in declared_package_uris.items()
            if uri
        }
        package_counts: Dict[str, int] = {
            str(package).lower(): 0 for package in declared_package_uris
        }
        # Elements of an unrecognised package are only dropped *structure*
        # when they sit outside a core opaque metadata container.  The
        # annotation packages (fbam, sbo, bpmn) are used that way: they
        # annotate core objects and contribute no kinetics, so an
        # annotation-only namespace leaves the mathematical model intact.
        package_structure_counts: Dict[str, int] = {}
        supported_distrib_csymbol_count = 0
        element_parents = {child: parent for parent in root.iter() for child in parent}
        core_namespace_uri = re.compile(
            r"^https?://www\.sbml\.org/sbml/level3/version\d+/core$",
            re.IGNORECASE,
        )

        def _inside_opaque_core_container(element: Any) -> bool:
            parent = element_parents.get(element)
            while parent is not None:
                parent_tag = str(getattr(parent, "tag", ""))
                if parent_tag.startswith("{") and "}" in parent_tag:
                    parent_uri, _, parent_local = parent_tag[1:].partition("}")
                    if parent_local in ("annotation", "notes") and (
                        core_namespace_uri.match(parent_uri)
                    ):
                        return True
                parent = element_parents.get(parent)
            return False

        def _inside_event_assignment(element: Any) -> bool:
            parent = element_parents.get(element)
            while parent is not None:
                parent_tag = str(getattr(parent, "tag", ""))
                parent_local = (
                    parent_tag.rsplit("}", 1)[-1] if "}" in parent_tag else parent_tag
                )
                if parent_local in {"eventAssignment", "initialAssignment"}:
                    return True
                parent = element_parents.get(parent)
            return False

        package_uri = re.compile(
            r"^https?://www\.sbml\.org/sbml/level3/version\d+/"
            r"([a-z][a-z0-9_]*)/version\d+$",
            re.IGNORECASE,
        )
        package_symbol_uri = re.compile(
            r"^https?://www\.sbml\.org/sbml/symbols/" r"([a-z][a-z0-9_]*)/[^/]+$",
            re.IGNORECASE,
        )
        for element in root.iter():
            tag = str(getattr(element, "tag", ""))
            if tag.startswith("{") and "}" in tag:
                uri = tag[1:].split("}", 1)[0]
                match = package_uri.match(uri)
                if match:
                    package = match.group(1).lower()
                    package_counts[package] = package_counts.get(package, 0) + 1
                    if not _inside_opaque_core_container(element):
                        package_structure_counts[package] = (
                            package_structure_counts.get(package, 0) + 1
                        )
            definition_url = getattr(element, "attrib", {}).get("definitionURL", "")
            match = package_symbol_uri.match(definition_url)
            if match:
                package = match.group(1).lower()
                if package in package_counts:
                    package_counts[package] += 1
                    if (
                        package == "distrib"
                        and _csymbol_kind(element).startswith("distrib_")
                        and _inside_event_assignment(element)
                    ):
                        supported_distrib_csymbol_count += 1

        model_metadata = _source_metadata(model)
        raw_source_metadata_payload = _source_metadata_payload(model)
        package_metadata = extract_package_metadata(
            root,
            declared_packages=declared_package_uris,
            package_required=package_required,
            package_counts=package_counts,
        )
        if not package_metadata and raw_source_metadata_payload:
            package_metadata = recover_package_metadata_from_payload(
                raw_source_metadata_payload
            )
        result = SBMLModel(
            id=model_id,
            name=str(_attribute(model, "name", model_id) or model_id),
            compartments=compartments,
            species=species,
            parameters=parameters,
            reactions=reactions,
            rules=rules,
            function_definitions=functions,
            events=events,
            initial_assignments=initial_assignments,
            species_by_compartment=species_by_compartment,
            unit_definitions=SBMLParser._parse_xml_units(model),
            level=level_value,
            version=version_value,
            substance_units=str(_attribute(model, "substanceUnits", "") or ""),
            time_units=str(_attribute(model, "timeUnits", "") or ""),
            volume_units=str(_attribute(model, "volumeUnits", "") or ""),
            area_units=str(_attribute(model, "areaUnits", "") or ""),
            length_units=str(_attribute(model, "lengthUnits", "") or ""),
            extent_units=str(_attribute(model, "extentUnits", "") or ""),
            conversion_factor=(
                str(_attribute(model, "conversionFactor"))
                if _attribute(model, "conversionFactor") is not None
                else None
            ),
            constraint_count=len(
                SBMLParser._xml_items(model, "listOfConstraints", "constraint")
            ),
            **model_metadata,
            source_metadata_payload=raw_source_metadata_payload,
            package_metadata=package_metadata,
            declared_packages=declared_package_uris,
            package_required=package_required,
            package_counts=package_counts,
        )
        _lower_simple_algebraic_parameters(result)
        multi = parse_multi_package(root)
        result.multi_numeric_values = dict(multi.numeric_values)
        result.multi_species_ref_observables = dict(multi.species_ref_observables)
        result.multi_feature_count_specs = dict(multi.feature_count_specs)
        result.import_warnings.extend(SBMLParser._mathml_import_warnings(root))
        SBMLParser._fold_static_stoichiometry(result)
        _expand_rate_of(result)
        result.import_warnings.extend(apply_unit_scaling(result))
        result.import_warnings.extend(parameter_warnings)
        result.import_warnings.extend(math_warnings)
        fast_reactions = lower_fast_reactions(result)
        _lower_delays_of_static_expressions(result)
        SBMLParser._fold_static_species_assignments(result)
        SBMLParser._fold_static_parameter_initial_assignments(
            result, _delayed_read_symbols(result)
        )
        SBMLParser._fold_constant_parameter_assignment_rules(result)
        SBMLParser._fold_static_compartment_initial_assignments(result)
        for reaction_id, outcome in fast_reactions.items():
            if outcome.reduced:
                result.import_warnings.append(
                    {
                        "category": "fastReaction",
                        "message": (
                            f'Reaction "{reaction_id}" is marked fast '
                            '(fast="true"); '
                            + _fast_reaction_rule(result.level, result.version)
                            + ", and this reaction reduces to one: "
                            f"{outcome.detail}."
                        ),
                        "count": 1,
                        "severity": "info",
                    }
                )
            else:
                result.import_warnings.append(
                    {
                        "category": "fastReaction",
                        "message": (
                            f'Reaction "{reaction_id}" is marked fast '
                            '(fast="true"); '
                            + _fast_reaction_rule(result.level, result.version)
                            + f", and {outcome.reason}. "
                            "BNG3 has no fast-equilibrium solve, so the reaction "
                            "is kept as an ordinary reaction, and treating it as "
                            "one changes the trajectory relative to the source "
                            "model's."
                        ),
                        "count": 1,
                        "severity": "approximated",
                    }
                )
        for compartment_id, compartment in compartments.items():
            dimension = compartment.spatial_dimensions
            if (
                result.level != 2
                and math.isfinite(dimension)
                and dimension > 3
                and float(dimension).is_integer()
            ):
                # SBML Level 3 permits any spatialDimensions value. BNG3 keeps
                # an integer value in the BNGL compartment declaration, and
                # the writer keeps each reaction's explicit SBML flux whenever
                # a compartment's dimension is not 2 or 3, so no rate depends
                # on the declared dimension. Geometry-specific cBNGL behavior
                # (surface/volume adjacency) applies only to dimensions 2 and
                # 3, which SBML core does not define for other values either.
                result.import_warnings.append(
                    {
                        "category": "compartment",
                        "message": (
                            f'Compartment "{compartment_id}" has spatialDimensions '
                            f"{dimension:g}; the value and the compartment size "
                            "are preserved, and reactions in it keep their "
                            "explicit SBML flux."
                        ),
                        "count": 1,
                        "severity": "info",
                    }
                )
                continue
            if not math.isfinite(dimension) or dimension < 0 or dimension > 3:
                if not math.isfinite(dimension) or dimension < 0:
                    reason = (
                        "BNG3 requires finite, non-negative compartment dimensions."
                    )
                elif result.level == 2:
                    reason = "SBML Level 2 permits only values 0 through 3."
                else:
                    reason = (
                        "BNG3 does not support spatialDimensions values greater than 3."
                    )
                result.import_warnings.append(
                    {
                        "category": "compartment",
                        "message": (
                            f'Compartment "{compartment_id}" has spatialDimensions '
                            f"{dimension:g}; {reason}"
                        ),
                        "count": 1,
                        "severity": "dropped",
                    }
                )
        for reaction_id, reaction in result.reactions.items():
            for reference in [*reaction.reactants, *reaction.products]:
                value = reference.stoichiometry
                if value == 0:
                    continue
                if reference.variable_stoichiometry:
                    result.import_warnings.append(
                        {
                            "category": "stoichiometry",
                            "message": (
                                f'Reaction "{reaction_id}" has a time-varying '
                                f'coefficient for species "{reference.species}"; '
                                "the expression was retained for deterministic "
                                "lowering or a clear import diagnostic."
                            ),
                            "count": 1,
                            "severity": "info",
                        }
                    )
                elif not math.isfinite(value):
                    result.import_warnings.append(
                        {
                            "category": "stoichiometry",
                            "message": (
                                f'Reaction "{reaction_id}" has unsupported '
                                f"stoichiometry {value:g} for species "
                                f'"{reference.species}"; the reaction will be omitted.'
                            ),
                            "count": 1,
                            "severity": "dropped",
                        }
                    )
                elif value < 0:
                    # SBML Level 3 Version 2 Core Sec. 4.11.3 allows a
                    # negative stoichiometry: the species is consumed where it
                    # is listed as a product.  A BNGL reaction pattern cannot
                    # spell a negative molecule count, but the deterministic
                    # flux lowering carries the sign in the rate coefficient.
                    result.import_warnings.append(
                        {
                            "category": "stoichiometry",
                            "message": (
                                f'Reaction "{reaction_id}" has a negative fixed '
                                f"stoichiometry {value:g} for species "
                                f'"{reference.species}"; the sign is carried by '
                                "the deterministic flux lowering the writer "
                                "selects."
                            ),
                            "count": 1,
                            "severity": "info",
                        }
                    )
                elif abs(value - round(value)) > 1e-9:
                    result.import_warnings.append(
                        {
                            "category": "stoichiometry",
                            "message": (
                                f'Reaction "{reaction_id}" has fixed fractional '
                                f"stoichiometry {value:g} for species "
                                f'"{reference.species}"; a deterministic flux '
                                "lowering will be selected by the writer."
                            ),
                            "count": 1,
                            "severity": "info",
                        }
                    )
        if result.events:
            result.import_warnings.append(
                {
                    "category": "event",
                    "message": (
                        f"{len(result.events)} SBML event(s) parsed; the event "
                        "lowering decides whether the simulation engine "
                        "executes them."
                    ),
                    "count": len(result.events),
                    "severity": "dropped",
                }
            )
        algebraic_count = sum(rule.type == "algebraic" for rule in result.rules)
        if algebraic_count:
            result.import_warnings.append(
                {
                    "category": "algebraicRule",
                    "message": (
                        f"{algebraic_count} algebraic rule(s) present; these are "
                        "implicit DAE constraints with no BNGL equivalent and are "
                        "not applied."
                    ),
                    "count": algebraic_count,
                    "severity": "dropped",
                }
            )
        dynamic_packages = {
            "comp": "hierarchical model composition (submodels/externalModelDefinitions are not flattened)",
            "fbc": "flux-balance constraints and objectives",
            "qual": "qualitative (logical) model transitions",
            "spatial": "spatial geometry and diffusion",
            "arrays": "array-expanded objects",
            "distrib": "distributions and uncertainty",
            "dyn": "dynamic (agent) behaviour",
        }
        benign_packages = {
            "layout": "diagram layout",
            "render": "diagram rendering",
            "groups": "element grouping",
            "req": "requirements metadata without changed-math records",
        }
        package_reasons = {
            "fbc": " This is a constraint-based flux-balance model, not a kinetic time-course model.",
            "qual": " This is a discrete logical model, not a continuous-time kinetic network.",
        }
        for package, description in dynamic_packages.items():
            if package not in package_counts:
                continue
            count = package_counts[package]
            if count == 0:
                if package == "dyn":
                    dyn_cbo_terms = [
                        {
                            "element": _local_name(elem.tag),
                            "id": _attribute(elem, "id")
                            or _attribute(elem, "metaid")
                            or "",
                            "cboTerm": str(val),
                        }
                        for elem in root.iter()
                        for attr_key, val in getattr(elem, "attrib", {}).items()
                        if attr_key.startswith("{")
                        and "/dyn/" in attr_key[1:].split("}", 1)[0].lower()
                        and _local_name(attr_key) == "cboTerm"
                    ]
                    if dyn_cbo_terms:
                        result.package_metadata.setdefault("dyn", {})[
                            "cboTerms"
                        ] = dyn_cbo_terms
                    result.import_warnings.append(
                        {
                            "category": "package:dyn",
                            "message": (
                                'SBML "dyn" package metadata annotations '
                                "(e.g. dyn:cboTerm) were preserved and core "
                                "kinetic/event semantics remain unaffected."
                            ),
                            "count": len(dyn_cbo_terms) or 1,
                            "severity": "info",
                        }
                    )
                    continue
                if package_required.get(package) and package not in {
                    "comp",
                    "arrays",
                    "distrib",
                    "dyn",
                }:
                    result.import_warnings.append(
                        {
                            "category": f"package:{package}",
                            "message": (
                                f'SBML "{package}" package is declared with '
                                f'{package}:required="true" ({description}) and is '
                                "not supported by the kinetic importer."
                            ),
                            "count": 1,
                            "severity": "dropped",
                        }
                    )
                    continue
                result.import_warnings.append(
                    {
                        "category": f"package:{package}",
                        "message": (
                            f'SBML "{package}" package is declared but contains '
                            "no package elements; the core kinetic model is "
                            "unaffected."
                        ),
                        "count": 1,
                        "severity": "info",
                    }
                )
                continue
            if package == "dyn":
                spatial_elems = [
                    elem
                    for elem in root.iter()
                    if _local_name(elem.tag) == "spatialComponent"
                    and str(getattr(elem, "tag", "")).startswith("{")
                    and "/dyn/" in str(elem.tag)[1:].split("}", 1)[0].lower()
                ]
                dyn_elems = [
                    elem
                    for elem in root.iter()
                    if _local_name(elem.tag) == "dynElement"
                    and str(getattr(elem, "tag", "")).startswith("{")
                    and "/dyn/" in str(elem.tag)[1:].split("}", 1)[0].lower()
                ]
                unlowered_dyn_targets: List[str] = []
                for de in dyn_elems:
                    parent = element_parents.get(de)
                    while parent is not None and _local_name(parent.tag) != "event":
                        parent = element_parents.get(parent)
                    target_ref = (
                        _attribute(de, "idRef") or _attribute(de, "metaIdRef") or ""
                    )
                    if parent is None:
                        unlowered_dyn_targets.append(target_ref or "<dynElement>")
                        continue
                    ev_id = _attribute(parent, "id") or ""
                    ev_obj = next((e for e in events if e.id == ev_id), None)
                    assigned_vars = (
                        {str(a.variable) for a in ev_obj.assignments}
                        if ev_obj is not None
                        else set()
                    )
                    if not target_ref or target_ref not in assigned_vars:
                        unlowered_dyn_targets.append(target_ref or "<dynElement>")
                if not spatial_elems and not unlowered_dyn_targets:
                    result.import_warnings.append(
                        {
                            "category": "package:dyn",
                            "message": (
                                'SBML "dyn" package elements annotate events '
                                "already represented by core eventAssignments; "
                                "core kinetic semantics are preserved."
                            ),
                            "count": count,
                            "severity": "info",
                        }
                    )
                    continue
                detail = (
                    "spatialComponent coordinate mappings"
                    if spatial_elems
                    else f"dynamic cellular/agent elements ({', '.join(unlowered_dyn_targets[:3])})"
                )
                result.import_warnings.append(
                    {
                        "category": "package:dyn",
                        "message": (
                            f'SBML "dyn" package detected ({count} element(s)): '
                            f"{detail} cannot be represented in BNGL ODE/SSA semantics."
                        ),
                        "count": count or 1,
                        "severity": "dropped",
                    }
                )
                continue
            if (
                package == "distrib"
                and not package_structure_counts.get(package)
                and count == supported_distrib_csymbol_count
            ):
                result.import_warnings.append(
                    {
                        "category": "package:distrib",
                        "message": (
                            f"{count} SBML distrib draw expression(s) are "
                            "lowered to seeded native event assignments."
                        ),
                        "count": count,
                        "severity": "info",
                    }
                )
                continue
            result.import_warnings.append(
                {
                    "category": f"package:{package}",
                    "message": (
                        f'SBML "{package}" package detected ({count} element(s)): '
                        f"{description}. This package is not imported; affected "
                        f"structure is missing from the atomized model."
                        f"{package_reasons.get(package, '')}"
                    ),
                    "count": count or 1,
                    "severity": "dropped",
                }
            )
        # A declared Level 3 package that is outside the vocabulary this
        # importer knows is dropped wholesale -- but only when it actually
        # carries structure outside a core ``<annotation>``/``<notes>``
        # container.  The annotation packages (fbam, sbo, bpmn) carry no
        # kinetics, so an annotation-only namespace costs nothing and must
        # not be reported as missing structure.  ``:required`` is advisory
        # author metadata and is routinely left false on genuine semantic
        # packages, so it never makes that call.
        described_packages = (
            set(dynamic_packages) | set(benign_packages) | {"core", "multi"}
        )
        for package, count in package_counts.items():
            if package in described_packages:
                continue
            if not count:
                if package_required.get(package):
                    result.import_warnings.append(
                        {
                            "category": f"package:{package}",
                            "message": (
                                f'SBML "{package}" package is declared with '
                                f'{package}:required="true" and is not supported '
                                "by the kinetic importer."
                            ),
                            "count": 1,
                            "severity": "dropped",
                        }
                    )
                continue
            if not package_structure_counts.get(package):
                result.import_warnings.append(
                    {
                        "category": f"package:{package}",
                        "message": (
                            f'SBML "{package}" package detected ({count} '
                            "element(s)); every element is inside a core "
                            "annotation container. The package is metadata "
                            "only, so this does not affect the mathematical "
                            "model."
                        ),
                        "count": count,
                        "severity": "info",
                    }
                )
                continue
            requirement_note = (
                f' The document declares {package}:required="true", so it is not '
                "a valid core-only model."
                if package_required.get(package)
                else ""
            )
            result.import_warnings.append(
                {
                    "category": f"package:{package}",
                    "message": (
                        f'SBML "{package}" package detected ({count} element(s)): '
                        "the package is not imported, so its structure is missing "
                        "from the atomized model."
                        f"{requirement_note}"
                    ),
                    "count": count,
                    "severity": "dropped",
                }
            )
        for package, description in benign_packages.items():
            if package not in package_counts:
                continue
            if package in METADATA_PACKAGE_NAMES:
                status_note = (
                    "imported as preserved non-kinetic metadata"
                    if package in package_metadata
                    else "declared as non-kinetic metadata"
                )
            else:
                status_note = "not imported"
            result.import_warnings.append(
                {
                    "category": f"package:{package}",
                    "message": (
                        f'SBML "{package}" package detected ({description}); '
                        f"{status_note}. This does not affect the mathematical model."
                    ),
                    "count": package_counts[package] or 1,
                    "severity": "info",
                }
            )
        if package_counts.get("qual", 0) > 0 and not result.reactions:
            raise ValueError(
                'Unsupported model class: SBML "qual" qualitative/logical '
                "model cannot be represented as a BNGL rule-based network."
            )
        result.import_warnings.extend(multi.warnings)
        result.multi_molecule_types = list(multi.bngl_molecule_types)
        result.multi_complex_patterns = [
            pattern for _type_id, pattern in multi.complex_patterns
        ]
        result.multi_seed_patterns = [
            f"{species}: {pattern}" for species, pattern in multi.seed_patterns
        ]
        result.multi_species_patterns = dict(multi.species_patterns)
        result.multi_species_pattern_variants = {
            key: list(value) for key, value in multi.species_pattern_variants.items()
        }
        result.multi_species_component_positions = dict(
            multi.species_component_positions
        )
        result.multi_species_variant_component_positions = {
            key: [list(pos) for pos in value]
            for key, value in multi.species_variant_component_positions.items()
        }
        result.multi_species_explicit_binding_positions = dict(
            multi.species_explicit_binding_positions
        )
        result.multi_species_allowed_feature_states = {
            key: {pos: set(vals) for pos, vals in value.items()}
            for key, value in multi.species_allowed_feature_states.items()
        }
        result.multi_abstract_species_ids = set(multi.abstract_species_ids)
        result.multi_type_patterns = dict(multi.type_patterns)
        result.multi_component_aliases = dict(multi.component_aliases)
        result.multi_reaction_mappings = dict(multi.reaction_product_maps)
        result.multi_compartment_references = dict(multi.compartment_references)
        result.multi_binding_site_placements = dict(multi.binding_site_placements)
        result.multi_numeric_values = dict(multi.numeric_values)
        result.multi_species_ref_observables = dict(multi.species_ref_observables)
        result.multi_feature_count_specs = dict(multi.feature_count_specs)
        result.multi_anchor_links = {
            key: list(value) for key, value in multi.anchor_links.items()
        }
        result.multi_executable = multi.executable
        constraints = SBMLParser._xml_items(model, "listOfConstraints", "constraint")
        unresolved_constraints = []
        for constraint in constraints:
            if (
                level_value == 3
                and version_value is not None
                and version_value >= 2
                and _first_child(constraint, "math") is None
            ):
                # SBML L3V2 Core Sec. 4.10.1 permits a constraint without math;
                # without a package extension it places no restriction on the
                # model. Do not confuse it with an unevaluable state predicate.
                continue
            value = SBMLParser._constant_constraint_value(constraint)
            if value is False:
                unresolved_constraints.append("constraint is false at t=0")
            elif value is None:
                unresolved_constraints.append(
                    "state-dependent constraint cannot be checked during execution"
                )
        if unresolved_constraints:
            result.import_warnings.append(
                {
                    "category": "constraint",
                    "message": (
                        f"{len(unresolved_constraints)} SBML constraint element(s) "
                        "cannot be preserved: "
                        + "; ".join(dict.fromkeys(unresolved_constraints))
                    ),
                    "count": len(unresolved_constraints),
                    "severity": "dropped",
                }
            )
        if native_dae_runtime:
            try:
                from bionetgen.atomizer.modern.writer import native_algebraic_targets

                if native_algebraic_targets(result):
                    result.import_warnings = [
                        warning
                        for warning in result.import_warnings
                        if warning.get("category") != "algebraicRule"
                    ]
            except ValueError:
                # Keep the explicit loss diagnostic when the native state
                # coordinates cannot represent this algebraic system.
                pass
        result.import_warnings = [
            coerce_import_warning(warning) for warning in result.import_warnings
        ]
        logger.info(
            "SBM004",
            f"Parsed SBML model: {len(result.species)} species, "
            f"{len(result.reactions)} reactions",
        )
        for warning in result.import_warnings:
            code = {
                "duplicateParameter": "SBM010",
            }.get(
                warning.get("category"),
                {
                    "dropped": "SBM020",
                    "approximated": "SBM021",
                }.get(warning.get("severity"), "SBM022"),
            )
            count = warning.get("count", 1)
            suffix = f" (x{count})" if count > 1 else ""
            logger.warning(
                code,
                f"[{warning.get('category', 'unknown')}] "
                f"{warning.get('message', '')}{suffix}",
            )
        return result

    @staticmethod
    def _fold_static_stoichiometry(model: SBMLModel) -> None:
        """Resolve species-reference stoichiometry that is static for the run."""

        controlled: Set[str] = set()
        for rule in model.rules:
            if rule.variable:
                var = str(rule.variable)
                controlled.add(var)
                controlled.add(standardize_name(var))
        for event in model.events:
            for assignment in event.assignments:
                if getattr(assignment, "variable", None):
                    var = str(assignment.variable)
                    controlled.add(var)
                    controlled.add(standardize_name(var))
        for assignment in model.initial_assignments:
            if assignment.symbol:
                sym = str(assignment.symbol)
                controlled.add(sym)
                controlled.add(standardize_name(sym))
        symbols: Dict[str, float] = {}
        for parameter_id, parameter in model.parameters.items():
            if (
                not parameter.constant
                or str(parameter_id) in controlled
                or standardize_name(str(parameter_id)) in controlled
            ):
                continue
            value = parameter.value
            if not math.isfinite(value):
                continue
            symbols[str(parameter_id)] = value
            symbols[standardize_name(str(parameter_id))] = value
        for compartment_id, compartment in model.compartments.items():
            if (
                not compartment.constant
                or str(compartment_id) in controlled
                or standardize_name(str(compartment_id)) in controlled
            ):
                continue
            value = compartment.size
            if not math.isfinite(value):
                continue
            symbols[str(compartment_id)] = value
            symbols[standardize_name(str(compartment_id))] = value

        # A speciesReference may carry an id and be assigned a fixed
        # stoichiometry by an initial/assignment rule instead of by
        # stoichiometryMath. Resolve only numerically static rules; rate rules,
        # event assignments, and state-dependent expressions remain variable.
        dynamic_targets: Set[str] = set()
        for rule in model.rules:
            if rule.variable and rule.type == "rate":
                var = str(rule.variable)
                dynamic_targets.add(var)
                dynamic_targets.add(standardize_name(var))
        event_targets: Set[str] = set()
        for event in model.events:
            for assignment in event.assignments:
                if getattr(assignment, "variable", None):
                    var = str(assignment.variable)
                    event_targets.add(var)
                    event_targets.add(standardize_name(var))
        controlled_targets = controlled | event_targets
        static_symbols = dict(symbols)
        reference_ids: set[str] = set()
        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                reference_id = str(reference.id or "")
                if not reference_id:
                    if (
                        not reference.stoichiometry_math
                        and reference_id not in controlled_targets
                    ):
                        reference.variable_stoichiometry = False
                    continue
                reference_ids.add(reference_id)
                if reference_id not in controlled_targets and math.isfinite(
                    reference.stoichiometry
                ):
                    # In SBML Level 3 the SpeciesReference id is a model-level
                    # symbol whose value is that reference's stoichiometry.
                    # When no rule/event overrides it, its literal value is a
                    # valid compile-time operand even if constant=false.
                    for name in (reference_id, standardize_name(reference_id)):
                        static_symbols[name] = reference.stoichiometry
        for _ in range(len(model.rules) + len(model.initial_assignments) + 1):
            changed = False
            for rule in model.rules:
                variable = str(rule.variable or "")
                if (
                    not variable
                    or rule.type != "assignment"
                    or variable in dynamic_targets
                    or variable in event_targets
                ):
                    continue
                value = _evaluate_static_arithmetic(
                    rule.math, static_symbols, model.function_definitions
                )
                if value is None:
                    continue
                for name in (variable, standardize_name(variable)):
                    if static_symbols.get(name) != value:
                        static_symbols[name] = value
                        changed = True
            for assignment in model.initial_assignments:
                symbol = str(assignment.symbol or "")
                if (
                    not symbol
                    or symbol in dynamic_targets
                    or symbol in event_targets
                    or any(
                        str(rule.variable) == symbol
                        and rule.type in {"assignment", "rate"}
                        for rule in model.rules
                    )
                ):
                    continue
                value = _evaluate_static_arithmetic(
                    assignment.math, static_symbols, model.function_definitions
                )
                if value is None:
                    continue
                for name in (symbol, standardize_name(symbol)):
                    if static_symbols.get(name) != value:
                        static_symbols[name] = value
                        changed = True
            if not changed:
                break

        # Event-controlled parameters and species references still need their
        # SBML initial assignment evaluated at t = 0 (SBML Level 3 Version 2
        # Core Sec. 4.8).  Build the complete t = 0 symbol table including
        # species, non-constant parameters/compartments, assignment rules, and
        # chained initial assignments while keeping ``static_symbols`` strictly
        # compile-time constant for stoichiometry folding below.
        event_target_initial_values: Dict[str, float] = {}
        event_initial_symbols: Dict[str, float] = dict(static_symbols)
        event_initial_symbols.setdefault("time", 0.0)
        event_initial_symbols.setdefault("pi", math.pi)
        event_initial_symbols.setdefault("exponentiale", math.e)
        event_initial_symbols.setdefault("avogadro", 6.02214179e23)
        event_initial_symbols.setdefault("__Avogadro__", 6.02214179e23)
        event_initial_symbols.setdefault("true", 1.0)
        event_initial_symbols.setdefault("false", 0.0)
        ia_target_keys = {
            standardize_name(str(assignment.symbol))
            for assignment in model.initial_assignments
            if assignment.symbol
        }
        ar_target_keys = {
            standardize_name(str(rule.variable))
            for rule in model.rules
            if rule.type == "assignment" and rule.variable
        }
        alg_symbol_keys = {
            standardize_name(token)
            for rule in model.rules
            if rule.type == "algebraic" and rule.math
            for token in re.findall(r"\b[A-Za-z_][A-Za-z0-9_]*\b", str(rule.math))
        }
        overridden_t0 = ia_target_keys | ar_target_keys
        for compartment_id, compartment in model.compartments.items():
            norm = standardize_name(str(compartment_id))
            if norm in overridden_t0 or norm in alg_symbol_keys:
                continue
            if math.isfinite(compartment.size):
                for name in (str(compartment_id), norm):
                    event_initial_symbols.setdefault(name, float(compartment.size))
        for parameter_id, parameter in model.parameters.items():
            norm = standardize_name(str(parameter_id))
            if norm in overridden_t0 or norm in alg_symbol_keys:
                continue
            if getattr(parameter, "value_set", True) and math.isfinite(parameter.value):
                for name in (str(parameter_id), norm):
                    event_initial_symbols.setdefault(name, float(parameter.value))
        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                ref_id = str(reference.id or "")
                if not ref_id or reference.stoichiometry_math:
                    continue
                norm = standardize_name(ref_id)
                if norm in overridden_t0 or norm in alg_symbol_keys:
                    continue
                if math.isfinite(reference.stoichiometry):
                    for name in (ref_id, norm):
                        event_initial_symbols.setdefault(
                            name, float(reference.stoichiometry)
                        )
        normalized_event_targets = {
            standardize_name(target) for target in event_targets
        }
        max_t0_passes = (
            len(model.initial_assignments) + len(model.rules) + len(model.species) + 2
        )
        for _ in range(max_t0_passes):
            changed = False
            for species_id, species in model.species.items():
                norm = standardize_name(str(species_id))
                if (
                    norm in overridden_t0
                    or norm in alg_symbol_keys
                    or str(species_id) in event_initial_symbols
                ):
                    continue
                sp_val: Optional[float] = None
                comp_id = str(species.compartment or "")
                comp_obj = model.compartments.get(comp_id) if comp_id else None
                comp_size = (
                    1.0
                    if (
                        not comp_id
                        or (comp_obj is not None and comp_obj.spatial_dimensions == 0)
                    )
                    else event_initial_symbols.get(
                        comp_id, event_initial_symbols.get(standardize_name(comp_id))
                    )
                )
                if species.has_only_substance_units:
                    if species.initial_amount_set and math.isfinite(
                        species.initial_amount
                    ):
                        sp_val = float(species.initial_amount)
                    elif (
                        species.initial_concentration_set
                        and math.isfinite(species.initial_concentration)
                        and comp_size is not None
                    ):
                        sp_val = float(species.initial_concentration) * float(comp_size)
                else:
                    if species.initial_concentration_set and math.isfinite(
                        species.initial_concentration
                    ):
                        sp_val = float(species.initial_concentration)
                    elif (
                        species.initial_amount_set
                        and math.isfinite(species.initial_amount)
                        and comp_size is not None
                        and comp_size != 0.0
                    ):
                        sp_val = float(species.initial_amount) / float(comp_size)
                if sp_val is not None and math.isfinite(sp_val):
                    for name in (str(species_id), norm):
                        if event_initial_symbols.get(name) != sp_val:
                            event_initial_symbols[name] = sp_val
                            changed = True
            for rule in model.rules:
                if rule.type != "assignment" or not rule.variable:
                    continue
                variable = str(rule.variable)
                normalized = standardize_name(variable)
                value = _evaluate_static_arithmetic(
                    rule.math, event_initial_symbols, model.function_definitions
                )
                if value is None:
                    continue
                for name in (variable, normalized):
                    if event_initial_symbols.get(name) != value:
                        event_initial_symbols[name] = value
                        changed = True
            for assignment in model.initial_assignments:
                symbol = str(assignment.symbol or "")
                normalized = standardize_name(symbol)
                if not symbol or normalized in ar_target_keys:
                    continue
                value = _evaluate_static_arithmetic(
                    assignment.math, event_initial_symbols, model.function_definitions
                )
                if value is None:
                    continue
                for name in (symbol, normalized):
                    if event_initial_symbols.get(name) != value:
                        event_initial_symbols[name] = value
                        changed = True
                if normalized in normalized_event_targets and not any(
                    rule.variable
                    and standardize_name(str(rule.variable)) == normalized
                    and rule.type == "assignment"
                    for rule in model.rules
                ):
                    event_target_initial_values[normalized] = value
            if not changed:
                break

        matching_reference_counts: Dict[str, int] = {}
        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                reference_id = str(reference.id or "")
                normalized = standardize_name(reference_id)
                if reference_id and normalized in normalized_event_targets:
                    matching_reference_counts[normalized] = (
                        matching_reference_counts.get(normalized, 0) + 1
                    )
        initial_assignment_counts: Dict[str, int] = {}
        for assignment in model.initial_assignments:
            normalized = standardize_name(str(assignment.symbol or ""))
            if normalized in normalized_event_targets:
                initial_assignment_counts[normalized] = (
                    initial_assignment_counts.get(normalized, 0) + 1
                )
        for normalized, reference_count in matching_reference_counts.items():
            if reference_count != 1 or initial_assignment_counts.get(normalized) != 1:
                continue
            if normalized in event_target_initial_values:
                continue
            model.import_warnings.append(
                {
                    "category": "stoichiometry",
                    "message": (
                        "An event-controlled species-reference initial assignment "
                        "could not be resolved to a numeric time-zero value."
                    ),
                    "count": 1,
                    "severity": "dropped",
                }
            )
        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                reference_id = str(reference.id or "")
                normalized = standardize_name(reference_id)
                initial_value = event_target_initial_values.get(normalized)
                if (
                    reference_id
                    and matching_reference_counts.get(normalized) == 1
                    and initial_assignment_counts.get(normalized) == 1
                    and initial_value is not None
                ):
                    reference.stoichiometry = initial_value

        matching_parameters: Dict[str, List[str]] = {}
        for parameter_id in model.parameters:
            normalized = standardize_name(str(parameter_id))
            if normalized in normalized_event_targets:
                matching_parameters.setdefault(normalized, []).append(str(parameter_id))
        for normalized, parameter_ids in matching_parameters.items():
            if (
                len(parameter_ids) != 1
                or initial_assignment_counts.get(normalized) != 1
            ):
                continue
            initial_value = event_target_initial_values.get(normalized)
            if initial_value is None:
                model.import_warnings.append(
                    {
                        "category": "parameter",
                        "message": (
                            "An event-controlled parameter initial assignment "
                            "could not be resolved to a numeric time-zero value."
                        ),
                        "count": 1,
                        "severity": "dropped",
                    }
                )
                continue
            model.parameters[parameter_ids[0]].value = initial_value

        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                expression = reference.stoichiometry_math or reference.id or ""
                if not expression:
                    continue
                value = _evaluate_static_arithmetic(
                    expression, static_symbols, model.function_definitions
                )
                if value is None:
                    continue
                reference.stoichiometry = value
                reference.variable_stoichiometry = False

        # A species reference whose id is assigned by an initial assignment or
        # rule takes its stoichiometry from that assignment, not from the
        # ``stoichiometry`` attribute (SBML Level 3 Version 2 Core, Sec. 4.11.3:
        # "the ``stoichiometry`` attribute in that case is ignored").  When the
        # assigned value cannot be resolved to a number, say so instead of
        # silently keeping the attribute's value.
        initial_assignment_targets = {
            str(assignment.symbol)
            for assignment in model.initial_assignments
            if assignment.symbol
        }
        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                reference_id = str(reference.id or "")
                if not reference_id or reference_id not in initial_assignment_targets:
                    continue
                if not reference.constant:
                    # A reference with constant="false" may be changed by a
                    # rule or an event, and the writer has a dedicated path
                    # for that; only a fixed reference takes its value from
                    # the initial assignment alone.
                    continue
                if static_symbols.get(reference_id) is not None or (
                    static_symbols.get(standardize_name(reference_id)) is not None
                ):
                    continue
                if reference.stoichiometry_math:
                    continue
                model.import_warnings.append(
                    {
                        "category": "stoichiometry",
                        "message": (
                            f'The stoichiometry of species "{reference.species}" '
                            f'in reaction "{reaction.id}" is assigned by '
                            f'"{reference_id}", whose value could not be '
                            "resolved to a number at initialization."
                        ),
                        "count": 1,
                        "severity": "dropped",
                    }
                )

        folded_reference_ids = {
            str(reference.id)
            for reaction in model.reactions.values()
            for reference in [*reaction.reactants, *reaction.products]
            if reference.id and not reference.variable_stoichiometry
        }
        for reference_id in sorted(folded_reference_ids):
            value = static_symbols.get(reference_id)
            if value is None:
                value = static_symbols.get(standardize_name(reference_id))
            if value is None or reference_id in model.parameters:
                continue
            model.parameters[reference_id] = SBMLParameter(
                id=reference_id,
                value=float(value),
                constant=True,
            )
        if folded_reference_ids:
            model.rules = [
                rule
                for rule in model.rules
                if str(rule.variable or "") not in folded_reference_ids
            ]
            model.initial_assignments = [
                assignment
                for assignment in model.initial_assignments
                if str(assignment.symbol or "") not in folded_reference_ids
            ]

    @staticmethod
    def _resolve_t0_initial_symbols(
        model: SBMLModel, *, include_species: bool = True
    ) -> Dict[str, float]:
        """Resolve all deterministic SBML symbol values at t = 0 in dependency order.

        Follows SBML Level 3 Version 2 Core Sec. 3.4.8 / 4.8.5 / 4.9.3:
        declared attribute values seed only entities not overridden by an
        ``initialAssignment`` or ``assignmentRule``; rate-ruled and
        event-targeted entities still contribute their declared t = 0 values;
        assignment rules and initial assignments then converge in one unified
        fixed-point pass across parameters, compartments, species, and
        species references.
        """

        ia_counts: Dict[str, int] = {}
        for assignment in model.initial_assignments:
            symbol = str(getattr(assignment, "symbol", "") or "")
            if symbol:
                norm = standardize_name(symbol)
                ia_counts[norm] = ia_counts.get(norm, 0) + 1
        ar_counts: Dict[str, int] = {}
        for rule in model.rules:
            if getattr(rule, "type", "") == "assignment" and rule.variable:
                norm = standardize_name(str(rule.variable))
                ar_counts[norm] = ar_counts.get(norm, 0) + 1

        overridden_keys = set(ia_counts) | set(ar_counts)
        alg_symbol_keys = {
            standardize_name(token)
            for rule in model.rules
            if getattr(rule, "type", "") == "algebraic" and rule.math
            for token in _IDENTIFIER_PATTERN.findall(str(rule.math))
        }
        standardized_species_ids = {
            standardize_name(str(species_id)) for species_id in model.species
        }

        base_symbols: Dict[str, float] = {"time": 0.0}
        for parameter_id, parameter in model.parameters.items():
            pid = str(parameter_id)
            norm = standardize_name(pid)
            if norm in overridden_keys:
                continue
            if not parameter.constant and norm in alg_symbol_keys:
                continue
            if not (getattr(parameter, "value_set", True) or parameter.constant):
                continue
            if math.isfinite(parameter.value):
                base_symbols[pid] = float(parameter.value)
                base_symbols[norm] = float(parameter.value)

        for compartment_id, compartment in model.compartments.items():
            cid = str(compartment_id)
            norm = standardize_name(cid)
            if norm in overridden_keys:
                continue
            if not compartment.constant and norm in alg_symbol_keys:
                continue
            if math.isfinite(compartment.size):
                base_symbols[cid] = float(compartment.size)
                base_symbols[norm] = float(compartment.size)

        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                ref_id = str(getattr(reference, "id", "") or "")
                if not ref_id or getattr(reference, "stoichiometry_math", ""):
                    continue
                norm = standardize_name(ref_id)
                if norm in overridden_keys or norm in alg_symbol_keys:
                    continue
                if ref_id in base_symbols or norm in base_symbols:
                    continue
                try:
                    stoich = float(reference.stoichiometry)
                except (TypeError, ValueError):
                    continue
                if math.isfinite(stoich):
                    base_symbols[ref_id] = stoich
                    base_symbols[norm] = stoich

        species_values: Dict[str, float] = {}
        rule_values: Dict[str, float] = {}
        ia_values: Dict[str, float] = {}

        def merged() -> Dict[str, float]:
            view = dict(base_symbols)
            view.update(species_values)
            view.update(rule_values)
            view.update(ia_values)
            return view

        max_passes = (
            len(model.initial_assignments) + len(model.rules) + len(model.species) + 2
        )
        for _ in range(max_passes):
            progressed = False
            if include_species:
                view = merged()
                for species_id, species in model.species.items():
                    sid = str(species_id)
                    norm = standardize_name(sid)
                    if (
                        norm in overridden_keys
                        or (not species.constant and norm in alg_symbol_keys)
                        or sid in species_values
                    ):
                        continue
                    comp_id = str(getattr(species, "compartment", "") or "")
                    comp_obj = model.compartments.get(comp_id) if comp_id else None
                    comp_dims = (
                        3.0
                        if (
                            comp_obj is None
                            or getattr(comp_obj, "spatial_dimensions", None) is None
                        )
                        else float(comp_obj.spatial_dimensions)
                    )
                    comp_size = (
                        1.0
                        if (not comp_id or comp_dims == 0.0)
                        else view.get(comp_id, view.get(standardize_name(comp_id)))
                    )
                    sp_val: Optional[float] = None
                    if bool(getattr(species, "has_only_substance_units", False)):
                        if bool(
                            getattr(species, "initial_amount_set", False)
                        ) and math.isfinite(float(species.initial_amount)):
                            sp_val = float(species.initial_amount)
                        elif (
                            bool(getattr(species, "initial_concentration_set", False))
                            and math.isfinite(float(species.initial_concentration))
                            and comp_size is not None
                        ):
                            sp_val = float(species.initial_concentration) * float(
                                comp_size
                            )
                    else:
                        if bool(
                            getattr(species, "initial_concentration_set", False)
                        ) and math.isfinite(float(species.initial_concentration)):
                            sp_val = float(species.initial_concentration)
                        elif (
                            bool(getattr(species, "initial_amount_set", False))
                            and math.isfinite(float(species.initial_amount))
                            and comp_size is not None
                            and comp_size != 0.0
                        ):
                            sp_val = float(species.initial_amount) / float(comp_size)
                    if sp_val is not None and math.isfinite(sp_val):
                        species_values[sid] = sp_val
                        species_values[norm] = sp_val
                        progressed = True

            for rule in model.rules:
                if getattr(rule, "type", "") != "assignment" or not rule.variable:
                    continue
                variable = str(rule.variable)
                norm = standardize_name(variable)
                if ar_counts.get(norm, 0) != 1:
                    continue
                if not include_species and (
                    variable in model.species or norm in standardized_species_ids
                ):
                    continue
                value = _evaluate_static_arithmetic(
                    str(getattr(rule, "math", "") or ""),
                    merged(),
                    model.function_definitions,
                )
                if value is None or not math.isfinite(value):
                    continue
                if rule_values.get(variable) != value or rule_values.get(norm) != value:
                    rule_values[variable] = value
                    rule_values[norm] = value
                    progressed = True

            for assignment in model.initial_assignments:
                symbol = str(getattr(assignment, "symbol", "") or "")
                if not symbol:
                    continue
                norm = standardize_name(symbol)
                if ia_counts.get(norm, 0) != 1:
                    continue
                if not include_species and (
                    symbol in model.species or norm in standardized_species_ids
                ):
                    continue
                value = _evaluate_static_arithmetic(
                    str(getattr(assignment, "math", "") or ""),
                    merged(),
                    model.function_definitions,
                )
                if value is None or not math.isfinite(value):
                    continue
                if ia_values.get(symbol) != value or ia_values.get(norm) != value:
                    ia_values[symbol] = value
                    ia_values[norm] = value
                    progressed = True

            if not progressed:
                break

        return merged()

    @staticmethod
    def _fold_static_compartment_initial_assignments(model: SBMLModel) -> None:
        """Apply an initial assignment that sets a compartment's size.

        SBML Level 3 Version 2 Core (Sec. 4.8.5) states that the value
        calculated by an ``initialAssignment`` overrides the value assigned by
        the object that defines the symbol: "if a Compartment's size is set
        in its definition, and the model also contains an InitialAssignment
        having that compartment's id as its symbol value, then the size
        assigned in the Compartment object definition should be ignored".
        A compartment whose size is set by an initial assignment therefore
        has that size at t=0, so the seed amounts and the emitted
        compartment size must use it rather than the ``size`` attribute.

        Only a compartment whose t=0 size is settled by the initial
        assignment is folded.  An assignment rule governs its target at
        every time (Sec. 3.4.8 gives rules precedence over the value an
        element carries in its definition), and an event assignment may
        replace the value again, so those compartments keep their declared
        size.  A rate rule only governs t>0 (Sec. 3.4.8), so a rate-ruled
        compartment still takes its t=0 size from the initial assignment.
        """

        if not model.initial_assignments:
            return

        assignment_rule_targets = {
            str(rule.variable)
            for rule in model.rules
            if rule.type == "assignment" and rule.variable
        }
        event_targets = {
            str(assignment.variable)
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        }
        ia_counts: Dict[str, int] = {}
        for assignment in model.initial_assignments:
            symbol = str(getattr(assignment, "symbol", "") or "")
            if symbol:
                norm = standardize_name(symbol)
                ia_counts[norm] = ia_counts.get(norm, 0) + 1
        pending = []
        for assignment in model.initial_assignments:
            symbol = str(getattr(assignment, "symbol", "") or "")
            if symbol not in model.compartments:
                continue
            if symbol in assignment_rule_targets or symbol in event_targets:
                continue
            if ia_counts.get(standardize_name(symbol), 0) != 1:
                continue
            pending.append(assignment)
        if not pending:
            return

        symbols = SBMLParser._resolve_t0_initial_symbols(model, include_species=True)
        for assignment in pending:
            symbol = str(assignment.symbol)
            expression = str(getattr(assignment, "math", "") or "")
            if not expression:
                continue
            value = symbols.get(symbol)
            if value is None or not math.isfinite(value):
                continue
            model.compartments[symbol].size = value
            model.compartments[symbol].size_set = True

    @staticmethod
    def _fold_static_species_assignments(model: SBMLModel) -> None:
        """Lower isolated constant species assignment rules to initial values."""

        assignment_rules = [
            rule
            for rule in model.rules
            if rule.type == "assignment"
            and rule.variable in model.species
            and rule.math
        ]
        if not assignment_rules:
            return

        controlled = {str(rule.variable) for rule in model.rules if rule.variable}
        controlled.update(
            str(assignment.variable)
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        )
        controlled.update(
            str(assignment.symbol)
            for assignment in model.initial_assignments
            if assignment.symbol
        )
        symbols: Dict[str, float] = {}
        for parameter_id, parameter in model.parameters.items():
            if not parameter.constant or parameter_id in controlled:
                continue
            if math.isfinite(parameter.value):
                symbols[str(parameter_id)] = parameter.value
                symbols[standardize_name(str(parameter_id))] = parameter.value
        for compartment_id, compartment in model.compartments.items():
            if not compartment.constant or compartment_id in controlled:
                continue
            if math.isfinite(compartment.size):
                symbols[str(compartment_id)] = compartment.size
                symbols[standardize_name(str(compartment_id))] = compartment.size

        participants = {
            reference.species
            for reaction in model.reactions.values()
            for reference in [*reaction.reactants, *reaction.products]
        }
        event_targets = {
            str(assignment.variable)
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        }

        def references_identifier(expression: str, variable: str) -> bool:
            names = {str(variable), standardize_name(str(variable))}
            return any(
                re.search(rf"\b{re.escape(name)}\b", expression)
                for name in names
                if name
            )

        def reaction_math(reaction: SBMLReaction) -> str:
            law = reaction.kinetic_law
            if isinstance(law, Mapping):
                return str(law.get("math", "") or "")
            return str(getattr(law, "math", "") or "")

        other_expressions = [
            *(reaction_math(reaction) for reaction in model.reactions.values()),
            *(
                str(rule.math or "")
                for rule in model.rules
                if rule not in assignment_rules
            ),
            *(
                str(function.math or "")
                for function in model.function_definitions.values()
            ),
            *(str(event.trigger or "") for event in model.events),
            *(str(event.delay or "") for event in model.events),
            *(str(event.priority or "") for event in model.events),
            *(
                str(assignment.math or "")
                for event in model.events
                for assignment in event.assignments
            ),
            *(str(assignment.math or "") for assignment in model.initial_assignments),
        ]
        fold: Dict[int, float] = {}
        for rule in assignment_rules:
            variable = str(rule.variable)
            if (
                getattr(rule, "math_from_empty_boolean", False)
                or variable in participants
                or variable in event_targets
                or sum(
                    candidate.variable == rule.variable
                    for candidate in assignment_rules
                )
                != 1
                or any(
                    references_identifier(expression, variable)
                    for expression in other_expressions
                )
            ):
                continue
            value = _evaluate_static_arithmetic(
                rule.math, symbols, model.function_definitions
            )
            if value is not None:
                fold[id(rule)] = value

        if not fold:
            return
        for rule in assignment_rules:
            value = fold.get(id(rule))
            if value is None:
                continue
            species = model.species[str(rule.variable)]
            if species.has_only_substance_units:
                species.initial_amount = value
                species.initial_amount_set = True
                species.initial_concentration_set = False
            else:
                species.initial_concentration = value
                species.initial_concentration_set = True
                # An assignment rule defines the species value at t=0 even
                # when the source also carries an ignored initialAmount.
                species.initial_amount_set = False
            model.import_warnings.append(
                {
                    "category": "speciesAssignmentRule",
                    "message": (
                        f'Constant assignment rule for species "{rule.variable}" '
                        "was lowered to its initial value; the species is not a "
                        "reaction or event state."
                    ),
                    "count": 1,
                    "severity": "info",
                }
            )
        model.rules = [rule for rule in model.rules if id(rule) not in fold]

    @staticmethod
    def _fold_constant_parameter_assignment_rules(model: SBMLModel) -> None:
        """Fix constant parameters that an assignment rule targets at t=0.

        SBML declares a parameter with ``constant="true"`` unchangeable after
        initialization.  A rule targeting it therefore establishes its value
        once, at the start of the simulation; independent readers freeze that
        t=0 value rather than re-evaluating the rule at every step.  Emitting a
        live BNGL function instead makes the parameter track a dynamic species
        and changes the trajectory.  Fold the t=0 value when it is computable.
        """

        def _resolve_parameter_key(symbol: str) -> Optional[str]:
            if not symbol:
                return None
            if symbol in model.parameters:
                return symbol
            if symbol in model.species or symbol in model.compartments:
                return None
            standardized = standardize_name(symbol)
            if standardized in model.parameters:
                return standardized
            return None

        rules: List[tuple[Any, str]] = []
        for rule in model.rules:
            if getattr(rule, "type", "") != "assignment":
                continue
            param_key = _resolve_parameter_key(str(getattr(rule, "variable", "") or ""))
            if param_key is not None and model.parameters[param_key].constant:
                rules.append((rule, param_key))
        if not rules:
            return

        symbols = SBMLParser._resolve_t0_initial_symbols(model, include_species=True)
        ar_counts: Dict[str, int] = {}
        for rule in model.rules:
            if getattr(rule, "type", "") == "assignment" and rule.variable:
                norm = standardize_name(str(rule.variable))
                ar_counts[norm] = ar_counts.get(norm, 0) + 1

        folded: List[object] = []
        for rule, param_key in rules:
            variable = str(rule.variable)
            if ar_counts.get(standardize_name(variable), 0) != 1:
                continue
            value = symbols.get(variable)
            if value is None:
                value = symbols.get(param_key)
            if value is None or not math.isfinite(value):
                continue
            parameter = model.parameters[param_key]
            parameter.value = value
            parameter.value_set = True
            folded.append(rule)
        if folded:
            model.rules = [rule for rule in model.rules if rule not in folded]

    def _fold_static_parameter_initial_assignments(
        model: SBMLModel, delayed_history_symbols: Optional[Set[str]] = None
    ) -> None:
        """Lower static initial assignments for parameters to their values.

        SBML Level 3 Version 2 Core (Sec. 4.8) evaluates every
        ``initialAssignment`` once, at the start of the simulation, where the
        start time is zero.  An initial assignment whose target is a parameter
        therefore fixes that parameter's value for the whole run.  Emitting it
        as a BNGL function would instead re-evaluate the expression at every
        time point, so a resolved t = 0 initial assignment is folded into the
        parameter's declared value here.
        """

        if not model.initial_assignments:
            return
        delayed_history_symbols = set(delayed_history_symbols or ())

        species_ids = set(model.species)
        compartment_ids = set(model.compartments)
        rule_targets = {str(rule.variable) for rule in model.rules if rule.variable}
        rule_targets_norm = {standardize_name(target) for target in rule_targets}
        event_targets = {
            str(assignment.variable)
            for event in model.events
            for assignment in event.assignments
            if getattr(assignment, "variable", None)
        }
        event_targets_norm = {standardize_name(target) for target in event_targets}
        ia_counts: Dict[str, int] = {}
        for assignment in model.initial_assignments:
            symbol = str(getattr(assignment, "symbol", "") or "")
            if symbol:
                norm = standardize_name(symbol)
                ia_counts[norm] = ia_counts.get(norm, 0) + 1

        pending: List[tuple[Any, str]] = []
        for assignment in model.initial_assignments:
            symbol = str(getattr(assignment, "symbol", "") or "")
            if not symbol or symbol in species_ids or symbol in compartment_ids:
                continue
            norm = standardize_name(symbol)
            param_key = (
                symbol
                if symbol in model.parameters
                else (norm if norm in model.parameters else None)
            )
            if (
                param_key is None
                or symbol in rule_targets
                or norm in rule_targets_norm
                or symbol in event_targets
                or norm in event_targets_norm
                or ia_counts.get(norm, 0) != 1
            ):
                continue
            pending.append((assignment, param_key))
        if not pending:
            return

        # Identify species that evolve dynamically via reactions, rules, or events.
        dynamic_species_keys: Set[str] = set()
        for reaction in model.reactions.values():
            for reference in [*reaction.reactants, *reaction.products]:
                if getattr(reference, "species", None):
                    dynamic_species_keys.add(standardize_name(str(reference.species)))
        for rule in model.rules:
            if rule.variable and str(rule.variable) in species_ids:
                dynamic_species_keys.add(standardize_name(str(rule.variable)))
        for target in event_targets:
            if target in species_ids:
                dynamic_species_keys.add(standardize_name(target))

        base_t0 = SBMLParser._resolve_t0_initial_symbols(model, include_species=False)
        full_t0 = SBMLParser._resolve_t0_initial_symbols(model, include_species=True)

        folded: List[Any] = []
        retained: List[Any] = []
        for assignment, param_key in pending:
            expression = str(getattr(assignment, "math", "") or "")
            if not expression:
                continue
            symbol = str(assignment.symbol)
            parameter = model.parameters[param_key]
            eval_symbols = (
                full_t0
                if (parameter.constant or bool(dynamic_species_keys))
                else base_t0
            )
            value = eval_symbols.get(symbol)
            if value is None:
                value = eval_symbols.get(param_key)
            if value is None or not math.isfinite(value):
                continue
            parameter.value = value
            parameter.value_set = True
            if (
                re.search(r"\btime\b", expression)
                and standardize_name(symbol) in delayed_history_symbols
            ):
                # The assignment reads the simulation time and a delayed
                # read observes the symbol's pre-simulation history, where
                # the assignment is evaluated at the delayed time (SBML
                # Level 3 Version 2 Core Sec. 3.4.8, "Initial conditions
                # and special considerations").
                # The symbol's own value is the one the assignment had at
                # t = 0, so the assignment stays in the model.
                retained.append(assignment)
            else:
                folded.append(assignment)

        if not folded:
            return
        model.initial_assignments = [
            assignment
            for assignment in model.initial_assignments
            if assignment not in folded
        ]
        for assignment in folded:
            model.import_warnings.append(
                {
                    "category": "initialAssignment",
                    "message": (
                        f'Initial assignment for parameter "{assignment.symbol}" '
                        "was evaluated at the start of the simulation and "
                        "lowered to a fixed value."
                    ),
                    "count": 1,
                    "severity": "info",
                }
            )
        for assignment in retained:
            model.import_warnings.append(
                {
                    "category": "initialAssignment",
                    "message": (
                        f'Initial assignment for parameter "{assignment.symbol}" '
                        "reads the simulation time, so it keeps the "
                        "parameter's pre-simulation history; the parameter "
                        "itself holds the value the assignment had at the "
                        "start of the simulation."
                    ),
                    "count": 1,
                    "severity": "info",
                }
            )

    @staticmethod
    def _parse_xml_compartments(model: Any) -> Dict[str, SBMLCompartment]:
        result: Dict[str, SBMLCompartment] = OrderedDict()
        for item in SBMLParser._xml_items(model, "listOfCompartments", "compartment"):
            item_id = str(_attribute(item, "id", "") or "")
            if not item_id:
                continue
            result[item_id] = SBMLCompartment(
                id=item_id,
                name=str(_attribute(item, "name", item_id) or item_id),
                spatial_dimensions=_declared_value(
                    _attribute(item, "spatialDimensions"), 3
                ),
                size=_declared_value(
                    _attribute(item, "size", _attribute(item, "volume")), 1
                ),
                units=str(_attribute(item, "units", "") or ""),
                constant=_bool(_attribute(item, "constant"), True),
                outside=(str(_attribute(item, "outside", "") or "") or None),
                compartment_type=_attribute(item, "compartmentType"),
                is_type=_bool(_attribute(item, "isType"), False),
                size_set=(
                    _attribute(item, "size") is not None
                    or _attribute(item, "volume") is not None
                ),
                **_source_metadata(item),
            )
        return result

    @staticmethod
    def _parse_xml_annotations(item: Any) -> List[AnnotationInfo]:
        result: List[AnnotationInfo] = []
        for annotation in _children(item, "annotation"):
            resources: List[str] = []
            qualifier_type = -1
            biological = None
            model_qualifier = None
            qualifier_name = None
            for descendant in annotation.iter():
                resource = _attribute(descendant, "resource")
                if resource is not None and _local_name(descendant.tag) == "li":
                    resources.append(str(resource))
                namespace = str(descendant.tag)
                if "biology-qualifiers" in namespace:
                    qualifier_type = 1
                    biological = 0 if _local_name(descendant.tag) == "is" else None
                    qualifier_name = "BQB_" + _local_name(descendant.tag).upper()
                elif "model-qualifiers" in namespace:
                    qualifier_type = 2
                    model_qualifier = 0 if _local_name(descendant.tag) == "is" else None
                    qualifier_name = "BQM_" + _local_name(descendant.tag).upper()
            if resources:
                result.append(
                    AnnotationInfo(
                        qualifier_type=qualifier_type,
                        biological_qualifier=biological,
                        model_qualifier=model_qualifier,
                        resources=resources,
                        qualifier=qualifier_name,
                    )
                )
        return result

    @staticmethod
    def _parse_xml_species(model: Any) -> Dict[str, SBMLSpecies]:
        result: Dict[str, SBMLSpecies] = OrderedDict()
        for item in SBMLParser._xml_items(model, "listOfSpecies", "species"):
            item_id = str(_attribute(item, "id", "") or "")
            if not item_id:
                continue
            result[item_id] = SBMLSpecies(
                id=item_id,
                name=str(_attribute(item, "name", item_id) or item_id),
                compartment=str(_attribute(item, "compartment", "") or ""),
                initial_concentration=_declared_value(
                    _attribute(item, "initialConcentration"), 0
                ),
                initial_amount=_declared_value(_attribute(item, "initialAmount"), 0),
                substance_units=str(_attribute(item, "substanceUnits", "") or ""),
                has_only_substance_units=_bool(
                    _attribute(item, "hasOnlySubstanceUnits"), False
                ),
                boundary_condition=_bool(_attribute(item, "boundaryCondition"), False),
                constant=_bool(_attribute(item, "constant"), False),
                annotations=SBMLParser._parse_xml_annotations(item),
                initial_amount_set=_attribute(item, "initialAmount") is not None,
                initial_concentration_set=(
                    _attribute(item, "initialConcentration") is not None
                ),
                conversion_factor=_attribute(item, "conversionFactor"),
                charge=(
                    _float(_attribute(item, "charge"))
                    if _attribute(item, "charge") is not None
                    else None
                ),
                species_type=_attribute(item, "speciesType"),
                **_source_metadata(item),
            )
        return result

    @staticmethod
    def _parse_xml_parameters(
        model: Any,
        warnings: Optional[List[Dict[str, Any]]] = None,
        aliases: Optional[Dict[str, str]] = None,
    ) -> Dict[str, SBMLParameter]:
        result: Dict[str, SBMLParameter] = OrderedDict()
        raw_parameter_ids: "OrderedDict[str, str]" = OrderedDict()
        for item in SBMLParser._xml_items(model, "listOfParameters", "parameter"):
            raw_id = str(_attribute(item, "id", "") or "")
            if not raw_id:
                continue
            item_id = standardize_name(raw_id)
            raw_value = _attribute(item, "value")
            declared_value = _declared_value(raw_value)
            parameter = SBMLParameter(
                id=item_id,
                name=str(_attribute(item, "name", item_id) or item_id),
                value=declared_value,
                units=str(_attribute(item, "units", "") or ""),
                constant=_bool(_attribute(item, "constant"), True),
                value_set=_attribute(item, "value") is not None,
                scope="global",
                **_source_metadata(item),
            )
            existing = result.get(item_id)
            if existing is not None:
                values_match = existing.value == parameter.value or (
                    math.isfinite(existing.value)
                    and math.isfinite(parameter.value)
                    and abs(existing.value - parameter.value) <= 1e-12
                )
                if values_match:
                    # Match the reference parser: duplicate declarations with
                    # the same value are one parameter, not a silent overwrite.
                    if aliases is not None:
                        SBMLParser._register_alias(aliases, parameter.name, existing.id)
                    continue
                suffix = 2
                remapped_id = f"{item_id}_{suffix}"
                while remapped_id in result:
                    suffix += 1
                    remapped_id = f"{item_id}_{suffix}"
                parameter.id = remapped_id
                if warnings is not None:
                    warnings.append(
                        {
                            "category": "duplicateParameter",
                            "message": (
                                f'Duplicate parameter id "{item_id}" remapped '
                                f'to "{remapped_id}"'
                            ),
                            "count": 1,
                            "severity": "approximated",
                        }
                    )
            result[parameter.id] = parameter
            raw_parameter_ids.setdefault(raw_id, parameter.id)
            if aliases is not None:
                SBMLParser._register_alias(aliases, raw_id, parameter.id)
                SBMLParser._register_alias(aliases, parameter.id, parameter.id)
                SBMLParser._register_alias(aliases, parameter.name, parameter.id)
        if aliases is not None:
            # Exact SBML IDs are authoritative over display names and over
            # another parameter's standardized spelling.
            SBMLParser._reassert_raw_id_aliases(aliases, raw_parameter_ids)
        return result

    @staticmethod
    def _parse_xml_reference(
        item: Any, parameter_aliases: Optional[Dict[str, str]] = None
    ) -> SBMLSpeciesReference:
        species = str(_attribute(item, "species", "") or "")
        stoichiometry_set = _attribute(item, "stoichiometry") is not None
        stoichiometry = (
            _declared_value(_attribute(item, "stoichiometry"), 1)
            if stoichiometry_set
            else 1
        )
        denominator = _float(_attribute(item, "denominator"), 0)
        if denominator not in {0, 1}:
            stoichiometry /= denominator
        constant = _bool(_attribute(item, "constant"), True)
        stoichiometry_math = SBMLParser._normalize_formula_identifiers(
            SBMLParser._xml_math(_first_child(item, "stoichiometryMath")),
            parameter_aliases,
        )
        map_parent = _first_child(item, "listOfSpeciesTypeComponentMapsInProduct")
        component_maps = []
        if map_parent is not None:
            for mapping in _children(map_parent, "speciesTypeComponentMapInProduct"):
                component_maps.append(
                    SBMLMultiComponentMap(
                        reactant=str(_attribute(mapping, "reactant", "") or ""),
                        reactant_component=str(
                            _attribute(mapping, "reactantComponent", "") or ""
                        ),
                        product_component=str(
                            _attribute(mapping, "productComponent", "") or ""
                        ),
                        id=(
                            str(_attribute(mapping, "id"))
                            if _attribute(mapping, "id")
                            else None
                        ),
                        name=str(_attribute(mapping, "name", "") or ""),
                    )
                )
        return SBMLSpeciesReference(
            species=species,
            stoichiometry=stoichiometry,
            constant=constant,
            id=(str(_attribute(item, "id")) if _attribute(item, "id") else None),
            stoichiometry_set=stoichiometry_set,
            variable_stoichiometry=not constant or bool(stoichiometry_math),
            stoichiometry_math=stoichiometry_math,
            compartment_reference=(
                str(_attribute(item, "compartmentReference"))
                if _attribute(item, "compartmentReference")
                else None
            ),
            multi_component_maps=component_maps,
        )

    @staticmethod
    def _parse_xml_kinetic_law(
        item: Any,
        parameter_aliases: Optional[Dict[str, str]] = None,
        protected_entity_ids: Optional[Set[str]] = None,
        non_param_protected_ids: Optional[Set[str]] = None,
    ) -> Optional[SBMLKineticLaw]:
        if item is None:
            return None
        math = SBMLParser._xml_math(item)
        local_parameters: List[SBMLParameter] = []
        local_parent = _first_child(item, "listOfLocalParameters")
        if local_parent is None:
            local_parent = _first_child(item, "listOfParameters")
        if local_parent is not None:
            local_aliases: Dict[str, str] = {}
            raw_local_ids: "OrderedDict[str, str]" = OrderedDict()
            # SBML Level 3 uses ``localParameter`` while SBML Level 2 puts
            # reaction-local declarations in ``listOfParameters`` as
            # ``parameter``.  Both spellings have identical scope here.
            local_items = [
                child
                for child in list(local_parent)
                if _local_name(child.tag) in {"localParameter", "parameter"}
            ]
            for local_index, local in enumerate(local_items):
                raw_local_id = str(_attribute(local, "id", "") or "")
                if not raw_local_id:
                    continue
                local_id = standardize_name(raw_local_id)
                if local_id in local_aliases:
                    local_id = f"{local_id}_{local_index + 1}"
                parameter = SBMLParameter(
                    id=local_id,
                    name=str(_attribute(local, "name", local_id) or local_id),
                    value=_declared_value(_attribute(local, "value"), 0),
                    units=str(_attribute(local, "units", "") or ""),
                    scope="local",
                    **_source_metadata(local),
                )
                local_parameters.append(parameter)
                SBMLParser._register_alias(local_aliases, raw_local_id, parameter.id)
                SBMLParser._register_alias(local_aliases, parameter.id, parameter.id)
                SBMLParser._register_alias(local_aliases, parameter.name, parameter.id)
                raw_local_ids.setdefault(raw_local_id, parameter.id)
            # Same exact-id-wins repair as the global parameter list: without
            # it a local id that is another local id's standardized form
            # (``k-1`` and ``k_1``) leaves the second parameter unreachable.
            SBMLParser._reassert_raw_id_aliases(local_aliases, raw_local_ids)
            has_mathml = _first_child(item, "math") is not None
            ids_to_protect = (
                protected_entity_ids
                if has_mathml or non_param_protected_ids is None
                else non_param_protected_ids
            )
            if ids_to_protect:
                own_local_ids = set(raw_local_ids) | set(raw_local_ids.values())
                for symbol_id in ids_to_protect:
                    for alias in {str(symbol_id), standardize_name(str(symbol_id))}:
                        if alias not in own_local_ids:
                            local_aliases.pop(alias, None)
        else:
            local_aliases = {}
        return SBMLKineticLaw(
            math=SBMLParser._normalize_formula_identifiers(
                math, local_aliases, parameter_aliases
            ),
            math_ml=(
                ET.tostring(_first_child(item, "math"), encoding="unicode")
                if _first_child(item, "math") is not None
                else ""
            ),
            local_parameters=local_parameters,
        )

    @staticmethod
    def _parse_xml_reactions(
        model: Any,
        parameter_aliases: Optional[Dict[str, str]] = None,
        warnings: Optional[List[Dict[str, Any]]] = None,
        protected_entity_ids: Optional[Set[str]] = None,
        non_param_protected_ids: Optional[Set[str]] = None,
    ) -> Dict[str, SBMLReaction]:
        result: Dict[str, SBMLReaction] = OrderedDict()
        reaction_parent = _first_child(model, "listOfReactions")
        reaction_items = (
            [
                item
                for item in list(reaction_parent)
                if _local_name(item.tag) in {"reaction", "intraSpeciesReaction"}
            ]
            if reaction_parent is not None
            else []
        )
        missing_kinetic_law: List[str] = []
        for item in reaction_items:
            item_id = str(_attribute(item, "id", "") or "")
            if not item_id:
                continue
            reactant_parent = _first_child(item, "listOfReactants")
            product_parent = _first_child(item, "listOfProducts")
            modifier_parent = _first_child(item, "listOfModifiers")
            kinetic_law = SBMLParser._parse_xml_kinetic_law(
                _first_child(item, "kineticLaw"),
                parameter_aliases,
                protected_entity_ids=protected_entity_ids,
                non_param_protected_ids=non_param_protected_ids,
            )
            # A reaction whose kinetic law carries no MathML has no rate in the
            # source model.  Record it so the substituted fallback rate is
            # reported rather than passed off as the source dynamics.
            if kinetic_law is None or not str(kinetic_law.math or "").strip():
                missing_kinetic_law.append(item_id)
            result[item_id] = SBMLReaction(
                id=item_id,
                name=str(_attribute(item, "name", item_id) or item_id),
                reversible=_bool(_attribute(item, "reversible"), False),
                fast=_bool(_attribute(item, "fast"), False),
                reactants=(
                    [
                        SBMLParser._parse_xml_reference(reference, parameter_aliases)
                        for reference in _children(reactant_parent, "speciesReference")
                    ]
                    if reactant_parent is not None
                    else []
                ),
                products=(
                    [
                        SBMLParser._parse_xml_reference(reference, parameter_aliases)
                        for reference in _children(product_parent, "speciesReference")
                    ]
                    if product_parent is not None
                    else []
                ),
                modifiers=(
                    [
                        SBMLModifierSpeciesReference(
                            str(_attribute(reference, "species", "") or "")
                        )
                        for reference in _children(
                            modifier_parent, "modifierSpeciesReference"
                        )
                    ]
                    if modifier_parent is not None
                    else []
                ),
                kinetic_law=kinetic_law,
                compartment=(
                    str(_attribute(item, "compartment"))
                    if _attribute(item, "compartment")
                    else None
                ),
                conversion_factor=_attribute(item, "conversionFactor"),
                multi_intra_species=(_local_name(item.tag) == "intraSpeciesReaction"),
                **_source_metadata(item),
            )
        if missing_kinetic_law and warnings is not None:
            listed = ", ".join(missing_kinetic_law[:5])
            if len(missing_kinetic_law) > 5:
                listed += ", ..."
            warnings.append(
                {
                    "category": "missingMath",
                    "message": (
                        f"{len(missing_kinetic_law)} reaction(s) have no MathML "
                        f"kinetic law ({listed}); the source document is valid "
                        "SBML, but SBML Level 3 Version 2 Core Sec. 4.11.1 leaves "
                        "the rate of such a reaction undefined and states that a "
                        "simulator's choice is not standardized, so each is "
                        "emitted with rate 0 (the 'effective rate is zero' "
                        "reading) and the model is not claimed to be supported."
                    ),
                    "count": len(missing_kinetic_law),
                    "severity": "dropped",
                }
            )
        return result

    @staticmethod
    def _parse_xml_rules(
        model: Any,
        parameter_aliases: Optional[Dict[str, str]] = None,
        warnings: Optional[List[Dict[str, Any]]] = None,
        *,
        level: Optional[int] = None,
        version: Optional[int] = None,
    ) -> List[SBMLRule]:
        result: List[SBMLRule] = []
        parent = _first_child(model, "listOfRules")
        if parent is None:
            return result
        for item in list(parent):
            kind = {
                "assignmentRule": "assignment",
                "rateRule": "rate",
                "algebraicRule": "algebraic",
            }.get(_local_name(item.tag))
            if kind is None:
                continue
            math = SBMLParser._normalize_formula_identifiers(
                SBMLParser._xml_math(item), parameter_aliases
            )
            math_element = _first_child(item, "math")
            empty_boolean_identity = any(
                _local_name(element.tag) == "apply"
                and len(list(element)) == 1
                and _local_name(list(element)[0].tag) in {"and", "or"}
                for element in (math_element.iter() if math_element is not None else [])
            )
            if not math.strip():
                if warnings is not None:
                    variable = _attribute(item, "variable")
                    target = f' for "{variable}"' if variable else ""
                    if _math_element_is_optional(level, version):
                        # SBML Level 3 Version 2 Core Sec. 4.9.1: a Rule with
                        # no math element leaves the model unchanged, so the
                        # rule carries no dynamics and omitting it preserves
                        # the source model exactly.
                        warnings.append(
                            {
                                "category": "missingMath",
                                "message": (
                                    f"{kind} rule{target} has no MathML "
                                    "expression; SBML Level 3 Version 2 Core "
                                    "Sec. 4.9.1 defines a rule without a math "
                                    "element as leaving the model unchanged, so "
                                    "the rule is not emitted and the source "
                                    "dynamics are preserved."
                                ),
                                "count": 1,
                                "severity": "info",
                            }
                        )
                    else:
                        # Level 2 and Level 3 Version 1 require the math
                        # element, so the source document itself is invalid.
                        warnings.append(
                            {
                                "category": "invalidSource",
                                "message": (
                                    f"{kind} rule{target} has no MathML "
                                    "expression; the math element is required in "
                                    "SBML Level 2 and Level 3 Version 1, so this "
                                    "source document does not conform to the SBML "
                                    "specification and the rule was not emitted."
                                ),
                                "count": 1,
                                "severity": "dropped",
                            }
                        )
                continue
            result.append(
                SBMLRule(
                    type=kind,
                    variable=(
                        str(_attribute(item, "variable"))
                        if _attribute(item, "variable") is not None
                        else None
                    ),
                    math=math,
                    math_from_empty_boolean=empty_boolean_identity,
                    **_source_metadata(item),
                )
            )
        return result

    @staticmethod
    def _function_is_called(
        model: Any,
        function_id: str,
        definition: Any,
        parents: Mapping[Any, Any],
        referenced_ids: Mapping[str, int],
    ) -> bool:
        """Report whether the model calls a user-defined function.

        A MathML ``ci`` element naming the function is the only way an SBML
        model can call it (SBML Level 3 Version 2 Core Sec. 4.3.4).
        """

        if function_id not in referenced_ids:
            return False
        for element in model.iter():
            if _local_name(element.tag) != "ci":
                continue
            if (element.text or "").strip() != function_id:
                continue
            ancestor = parents.get(element)
            while ancestor is not None:
                if ancestor is definition:
                    break
                ancestor = parents.get(ancestor)
            else:
                return True
        return False

    @staticmethod
    def _parse_xml_functions(
        model: Any,
        parameter_aliases: Optional[Dict[str, str]] = None,
        warnings: Optional[List[Dict[str, Any]]] = None,
        *,
        level: Optional[int] = None,
        version: Optional[int] = None,
    ) -> Dict[str, SBMLFunctionDefinition]:
        result: Dict[str, SBMLFunctionDefinition] = OrderedDict()
        items = SBMLParser._xml_items(
            model, "listOfFunctionDefinitions", "functionDefinition"
        )
        if not items:
            return result
        parents = {child: parent for parent in model.iter() for child in parent}
        referenced_ids = {
            (element.text or "").strip()
            for element in model.iter()
            if _local_name(element.tag) == "ci" and (element.text or "").strip()
        }
        for item in items:
            item_id = str(_attribute(item, "id", "") or "")
            if not item_id:
                continue
            math_element = _first_child(item, "math")
            lambda_element = (
                _first_child(math_element, "lambda")
                if math_element is not None
                else None
            )
            arguments: List[str] = []
            body = math_element
            if lambda_element is not None:
                for bvar in _children(lambda_element, "bvar"):
                    argument = list(bvar)[0] if list(bvar) else None
                    name = _mathml_to_formula(argument)
                    if name:
                        arguments.append(name)
                children = [
                    child
                    for child in list(lambda_element)
                    if _local_name(child.tag) != "bvar"
                ]
                body = children[-1] if children else None
            # A function's bvars are local binders.  A global parameter whose
            # display name equals a formal (for example parameter id ``k1_1``
            # named ``k1`` alongside ``lambda(k1, S1, ...)``) must not hijack
            # that formal inside the function body: SBML resolves the bvar
            # first, so the call's actual argument, not the same-named global,
            # supplies the value.  Drop both the raw and standardized formal
            # spellings from the alias map before normalizing the body.
            bound = {str(name) for name in arguments}
            bound.update(standardize_name(str(name)) for name in arguments)
            function_aliases = (
                {
                    alias: canonical
                    for alias, canonical in (parameter_aliases or {}).items()
                    if str(alias) not in bound
                }
                if parameter_aliases
                else None
            )
            math = SBMLParser._normalize_formula_identifiers(
                _mathml_to_formula(body), function_aliases
            )
            if not math.strip():
                called = SBMLParser._function_is_called(
                    model, item_id, item, parents, referenced_ids
                )
                if warnings is not None:
                    if _math_element_is_optional(level, version):
                        if called:
                            # SBML Level 3 Version 2 Core Sec. 4.3.4: a call to
                            # a function that has no math content is
                            # mathematically meaningless, so the source model
                            # does not define the call's value.
                            warnings.append(
                                {
                                    "category": "missingMath",
                                    "message": (
                                        f'Function definition "{item_id}" has no '
                                        "MathML expression; SBML Level 3 Version 2 "
                                        "Core Sec. 4.3.4 states that a call to a "
                                        "function with no math content is "
                                        "mathematically meaningless, so the call "
                                        "site is emitted as the constant zero "
                                        "function."
                                    ),
                                    "count": 1,
                                    "severity": "approximated",
                                }
                            )
                        else:
                            # Sec. 4.3.2: the definition carries no
                            # mathematical meaning, and the model never calls
                            # it, so the model is unchanged without it.
                            warnings.append(
                                {
                                    "category": "missingMath",
                                    "message": (
                                        f'Function definition "{item_id}" has no '
                                        "MathML expression; SBML Level 3 Version 2 "
                                        "Core Sec. 4.3.2 gives it no mathematical "
                                        "meaning and the model never calls it, so "
                                        "the definition is not emitted and the "
                                        "source dynamics are preserved."
                                    ),
                                    "count": 1,
                                    "severity": "info",
                                }
                            )
                    else:
                        # Level 2 and Level 3 Version 1 require the math
                        # element, so the source document itself is invalid.
                        warnings.append(
                            {
                                "category": "invalidSource",
                                "message": (
                                    f'Function definition "{item_id}" has no MathML '
                                    "expression; the math element is required in "
                                    "SBML Level 2 and Level 3 Version 1, so this "
                                    "source document does not conform to the SBML "
                                    "specification and the definition was emitted "
                                    "as the constant zero function."
                                ),
                                "count": 1,
                                "severity": "dropped",
                            }
                        )
                math = (
                    ""
                    if not called and _math_element_is_optional(level, version)
                    else "0"
                )
            result[item_id] = SBMLFunctionDefinition(
                id=item_id,
                name=str(_attribute(item, "name", item_id) or item_id),
                math=math,
                arguments=arguments,
                **_source_metadata(item),
            )
        return result

    @staticmethod
    def _parse_xml_events(
        model: Any,
        parameter_aliases: Optional[Dict[str, str]] = None,
        *,
        level: Optional[int] = None,
        version: Optional[int] = None,
    ) -> List[SBMLEvent]:
        result: List[SBMLEvent] = []
        for index, item in enumerate(
            SBMLParser._xml_items(model, "listOfEvents", "event")
        ):
            trigger = _first_child(item, "trigger")
            assignments_parent = _first_child(item, "listOfEventAssignments")
            assignments = []
            if assignments_parent is not None:
                for assignment in _children(assignments_parent, "eventAssignment"):
                    assignment_math = SBMLParser._xml_math(assignment)
                    if (
                        not assignment_math
                        and level == 3
                        and version is not None
                        and version >= 2
                    ):
                        # In SBML Level 3 Version 2, EventAssignment.math is
                        # optional; omitting it is equivalent to omitting the
                        # EventAssignment itself.
                        continue
                    assignments.append(
                        (
                            str(_attribute(assignment, "variable", "") or ""),
                            SBMLParser._normalize_formula_identifiers(
                                assignment_math, parameter_aliases
                            ),
                        )
                    )
            priority = _first_child(item, "priority")
            result.append(
                SBMLEvent(
                    id=str(
                        _attribute(item, "id", f"event_{index + 1}")
                        or f"event_{index + 1}"
                    ),
                    name=str(
                        _attribute(
                            item, "name", _attribute(item, "id", f"event_{index + 1}")
                        )
                        or f"event_{index + 1}"
                    ),
                    trigger=complement_negated_comparison(
                        SBMLParser._normalize_formula_identifiers(
                            SBMLParser._xml_math(trigger), parameter_aliases
                        )
                    ),
                    delay=SBMLParser._normalize_formula_identifiers(
                        SBMLParser._xml_math(_first_child(item, "delay")),
                        parameter_aliases,
                    )
                    or None,
                    use_values_from_trigger_time=_bool(
                        _attribute(item, "useValuesFromTriggerTime"), True
                    ),
                    assignments=assignments,
                    trigger_initial_value=(
                        _bool(_attribute(trigger, "initialValue"), True)
                        if trigger is not None
                        else None
                    ),
                    trigger_persistent=(
                        _bool(_attribute(trigger, "persistent"), True)
                        if trigger is not None
                        else None
                    ),
                    priority=SBMLParser._normalize_formula_identifiers(
                        SBMLParser._xml_math(priority), parameter_aliases
                    )
                    or None,
                    **_source_metadata(item),
                )
            )
        return result

    @staticmethod
    def _parse_xml_initial_assignments(
        model: Any,
        parameter_aliases: Optional[Dict[str, str]] = None,
        warnings: Optional[List[Dict[str, Any]]] = None,
        *,
        level: Optional[int] = None,
        version: Optional[int] = None,
    ) -> List[SBMLInitialAssignment]:
        result: List[SBMLInitialAssignment] = []
        for item in SBMLParser._xml_items(
            model, "listOfInitialAssignments", "initialAssignment"
        ):
            symbol = _attribute(item, "symbol")
            if symbol is not None:
                math = SBMLParser._normalize_formula_identifiers(
                    SBMLParser._xml_math(item), parameter_aliases
                )
                if not math.strip():
                    if warnings is not None:
                        if _math_element_is_optional(level, version):
                            # SBML Level 3 Version 2 Core Sec. 4.8.3: an
                            # initial assignment with no math element makes no
                            # assignment, so the model keeps the value its
                            # definition gave the symbol.
                            warnings.append(
                                {
                                    "category": "missingMath",
                                    "message": (
                                        f'Initial assignment "{symbol}" has no MathML '
                                        "expression; SBML Level 3 Version 2 Core "
                                        "Sec. 4.8.3 defines an initial assignment "
                                        "without a math element as leaving the "
                                        "model unchanged, so the assignment is not "
                                        "emitted and the source dynamics are "
                                        "preserved."
                                    ),
                                    "count": 1,
                                    "severity": "info",
                                }
                            )
                        else:
                            # Level 2 and Level 3 Version 1 require the math
                            # element, so the source document itself is invalid.
                            warnings.append(
                                {
                                    "category": "invalidSource",
                                    "message": (
                                        f'Initial assignment "{symbol}" has no MathML '
                                        "expression; the math element is required in "
                                        "SBML Level 2 and Level 3 Version 1, so this "
                                        "source document does not conform to the "
                                        "SBML specification and the assignment was "
                                        "not emitted."
                                    ),
                                    "count": 1,
                                    "severity": "dropped",
                                }
                            )
                    continue
                result.append(
                    SBMLInitialAssignment(
                        symbol=str(symbol),
                        math=math,
                        **_source_metadata(item),
                    )
                )
        return result

    @staticmethod
    def _parse_xml_units(model: Any) -> Dict[str, Any]:
        result: Dict[str, Any] = OrderedDict()
        for definition in SBMLParser._xml_items(
            model, "listOfUnitDefinitions", "unitDefinition"
        ):
            definition_id = str(_attribute(definition, "id", "") or "")
            if not definition_id:
                continue
            units = []
            parent = _first_child(definition, "listOfUnits")
            if parent is not None:
                for unit in _children(parent, "unit"):
                    units.append(
                        {
                            "kind": _attribute(unit, "kind", ""),
                            "scale": int(_float(_attribute(unit, "scale"), 0)),
                            "exponent": _float(_attribute(unit, "exponent"), 1),
                            "multiplier": _float(_attribute(unit, "multiplier"), 1),
                        }
                    )
            result[definition_id] = units
        return result

    @staticmethod
    def _raw_elements(root: Any) -> Dict[str, Dict[str, Dict[str, str]]]:
        result: Dict[str, Dict[str, Dict[str, str]]] = {
            "compartment": {},
            "species": {},
            "reaction": {},
        }
        for element in root.iter():
            kind = _local_name(element.tag)
            element_id = element.attrib.get("id")
            if kind in result and element_id:
                result[kind][element_id] = dict(element.attrib)
        return result

    @staticmethod
    def _parse_compartments(
        model: Any, raw: Dict[str, Dict[str, str]]
    ) -> Mapping[str, SBMLCompartment]:
        result: Dict[str, SBMLCompartment] = OrderedDict()
        for index in range(model.getNumCompartments()):
            item = model.getCompartment(index)
            item_id = str(item.getId())
            attrs = raw.get(item_id, {})
            result[item_id] = SBMLCompartment(
                id=item_id,
                name=str(item.getName() or item_id),
                spatial_dimensions=_float(item.getSpatialDimensions(), 3),
                size=_float(item.getSize(), 1),
                units=str(item.getUnits() or ""),
                constant=(
                    bool(item.getConstant()) if hasattr(item, "getConstant") else True
                ),
                outside=str(item.getOutside() or attrs.get("outside") or "") or None,
                compartment_type=attrs.get("compartmentType"),
                size_set="size" in attrs or "volume" in attrs,
                metaid=attrs.get("metaid"),
                sbo_term=attrs.get("sboTerm"),
            )
        return result

    @staticmethod
    def _parse_species(
        model: Any, raw: Dict[str, Dict[str, str]], libsbml: Any
    ) -> Mapping[str, SBMLSpecies]:
        result: Dict[str, SBMLSpecies] = OrderedDict()
        for index in range(model.getNumSpecies()):
            item = model.getSpecies(index)
            item_id = str(item.getId())
            attrs = raw.get(item_id, {})
            result[item_id] = SBMLSpecies(
                id=item_id,
                name=str(item.getName() or item_id),
                compartment=str(item.getCompartment() or ""),
                initial_concentration=_float(item.getInitialConcentration(), 0),
                initial_amount=_float(item.getInitialAmount(), 0),
                substance_units=(
                    str(item.getSubstanceUnits() or "")
                    if hasattr(item, "getSubstanceUnits")
                    else ""
                ),
                has_only_substance_units=bool(item.getHasOnlySubstanceUnits()),
                boundary_condition=bool(item.getBoundaryCondition()),
                constant=bool(item.getConstant()),
                annotations=SBMLParser._parse_annotations(item),
                initial_amount_set="initialAmount" in attrs,
                initial_concentration_set="initialConcentration" in attrs,
                sbo_term=attrs.get("sboTerm"),
                conversion_factor=attrs.get("conversionFactor"),
                charge=_float(attrs["charge"]) if "charge" in attrs else None,
                species_type=attrs.get("speciesType"),
                metaid=attrs.get("metaid"),
            )
        return result

    @staticmethod
    def _parse_annotations(item: Any) -> List[AnnotationInfo]:
        result: List[AnnotationInfo] = []
        if not hasattr(item, "getNumCVTerms"):
            return result
        for index in range(item.getNumCVTerms()):
            term = item.getCVTerm(index)
            qualifier_type = int(term.getQualifierType())
            resources = [
                str(term.getResourceURI(resource_index))
                for resource_index in range(term.getNumResources())
            ]
            biological = None
            model = None
            if qualifier_type == 1 and hasattr(term, "getBiologicalQualifierType"):
                biological = int(term.getBiologicalQualifierType())
            elif hasattr(term, "getModelQualifierType"):
                model = int(term.getModelQualifierType())
            result.append(AnnotationInfo(qualifier_type, biological, model, resources))
        return result

    @staticmethod
    def _parse_parameters(
        model: Any, raw: Optional[Dict[str, Dict[str, str]]] = None
    ) -> Mapping[str, SBMLParameter]:
        result: Dict[str, SBMLParameter] = OrderedDict()
        raw = raw or {}
        for index in range(model.getNumParameters()):
            item = model.getParameter(index)
            item_id = str(item.getId())
            result[item_id] = SBMLParameter(
                id=item_id,
                name=str(item.getName() or item_id),
                value=_float(item.getValue(), 0),
                units=str(item.getUnits() or "") if hasattr(item, "getUnits") else "",
                constant=(
                    bool(item.getConstant()) if hasattr(item, "getConstant") else True
                ),
                scope="global",
                metaid=raw.get(item_id, {}).get("metaid"),
                sbo_term=raw.get(item_id, {}).get("sboTerm"),
            )
        return result

    @staticmethod
    def _parse_reference(ref: Any) -> SBMLSpeciesReference:
        stoichiometry = _float(ref.getStoichiometry(), 1)
        is_set = (
            bool(ref.isSetStoichiometry())
            if hasattr(ref, "isSetStoichiometry")
            else stoichiometry != 1
        )
        return SBMLSpeciesReference(
            species=str(ref.getSpecies()),
            stoichiometry=stoichiometry,
            constant=bool(ref.getConstant()) if hasattr(ref, "getConstant") else True,
            id=(
                str(ref.getId() or "")
                if hasattr(ref, "getId") and ref.getId()
                else None
            ),
            stoichiometry_set=is_set,
            variable_stoichiometry=(
                not bool(ref.getConstant()) if hasattr(ref, "getConstant") else False
            ),
        )

    @staticmethod
    def _parse_reactions(
        model: Any, raw: Dict[str, Dict[str, str]], libsbml: Any
    ) -> Mapping[str, SBMLReaction]:
        result: Dict[str, SBMLReaction] = OrderedDict()
        for index in range(model.getNumReactions()):
            item = model.getReaction(index)
            item_id = str(item.getId())
            kinetic = item.getKineticLaw()
            law = None
            if kinetic is not None:
                math_node = kinetic.getMath() if hasattr(kinetic, "getMath") else None
                math = _formula_from_math(math_node, libsbml)
                if not math and hasattr(kinetic, "getFormula"):
                    math = str(kinetic.getFormula() or "").strip()
                local_parameters: List[SBMLParameter] = []
                count = (
                    kinetic.getNumLocalParameters()
                    if hasattr(kinetic, "getNumLocalParameters")
                    else 0
                )
                for local_index in range(count):
                    local = kinetic.getLocalParameter(local_index)
                    local_id = str(local.getId())
                    local_parameters.append(
                        SBMLParameter(
                            id=local_id,
                            name=str(local.getName() or local_id),
                            value=_float(local.getValue(), 0),
                            units=(
                                str(local.getUnits() or "")
                                if hasattr(local, "getUnits")
                                else ""
                            ),
                            constant=True,
                            scope="local",
                        )
                    )
                math_ml = (
                    str(math_node.toMathML())
                    if math_node is not None and hasattr(math_node, "toMathML")
                    else ""
                )
                law = SBMLKineticLaw(
                    math=math, math_ml=math_ml, local_parameters=local_parameters
                )

            result[item_id] = SBMLReaction(
                id=item_id,
                name=str(item.getName() or item_id),
                reversible=bool(item.getReversible()),
                fast=bool(item.getFast()) if hasattr(item, "getFast") else False,
                reactants=[
                    SBMLParser._parse_reference(item.getReactant(i))
                    for i in range(item.getNumReactants())
                ],
                products=[
                    SBMLParser._parse_reference(item.getProduct(i))
                    for i in range(item.getNumProducts())
                ],
                modifiers=[
                    SBMLModifierSpeciesReference(str(item.getModifier(i).getSpecies()))
                    for i in range(item.getNumModifiers())
                ],
                kinetic_law=law,
                compartment=str(
                    item.getCompartment()
                    or raw.get(item_id, {}).get("compartment")
                    or ""
                )
                or None,
                conversion_factor=raw.get(item_id, {}).get("conversionFactor"),
                metaid=raw.get(item_id, {}).get("metaid"),
                sbo_term=raw.get(item_id, {}).get("sboTerm"),
            )
        return result

    @staticmethod
    def _formula_for_sbase(item: Any, libsbml: Any) -> str:
        math_node = item.getMath() if hasattr(item, "getMath") else None
        formula = _formula_from_math(math_node, libsbml)
        if not formula and hasattr(item, "getFormula"):
            formula = str(item.getFormula() or "").strip()
        return formula

    @staticmethod
    def _parse_rules(model: Any, libsbml: Any) -> List[SBMLRule]:
        result: List[SBMLRule] = []
        for index in range(model.getNumRules()):
            item = model.getRule(index)
            if item.isAssignment() if hasattr(item, "isAssignment") else False:
                kind = "assignment"
            elif item.isRate() if hasattr(item, "isRate") else False:
                kind = "rate"
            elif item.isAlgebraic() if hasattr(item, "isAlgebraic") else False:
                kind = "algebraic"
            else:
                continue
            result.append(
                SBMLRule(
                    type=kind,
                    variable=(
                        str(item.getVariable() or "")
                        if hasattr(item, "getVariable")
                        else None
                    ),
                    math=SBMLParser._formula_for_sbase(item, libsbml),
                )
            )
        return result

    @staticmethod
    def _parse_functions(
        model: Any, libsbml: Any
    ) -> Mapping[str, SBMLFunctionDefinition]:
        result: Dict[str, SBMLFunctionDefinition] = OrderedDict()
        count = (
            model.getNumFunctionDefinitions()
            if hasattr(model, "getNumFunctionDefinitions")
            else 0
        )
        for index in range(count):
            item = model.getFunctionDefinition(index)
            item_id = str(item.getId())
            arguments = []
            for arg_index in range(
                item.getNumArguments() if hasattr(item, "getNumArguments") else 0
            ):
                argument = item.getArgument(arg_index)
                arguments.append(
                    str(argument.getName() or argument.getCharacter() or "arg")
                )
            result[item_id] = SBMLFunctionDefinition(
                id=item_id,
                name=str(item.getName() or item_id),
                math=SBMLParser._formula_for_sbase(item, libsbml),
                arguments=arguments,
            )
        return result

    @staticmethod
    def _parse_events(model: Any, libsbml: Any) -> List[SBMLEvent]:
        result: List[SBMLEvent] = []
        count = model.getNumEvents() if hasattr(model, "getNumEvents") else 0
        for index in range(count):
            item = model.getEvent(index)
            trigger = item.getTrigger() if hasattr(item, "getTrigger") else None
            delay = item.getDelay() if hasattr(item, "getDelay") else None
            assignments = []
            for assignment_index in range(item.getNumEventAssignments()):
                assignment = item.getEventAssignment(assignment_index)
                assignments.append(
                    (
                        str(assignment.getVariable()),
                        SBMLParser._formula_for_sbase(assignment, libsbml),
                    )
                )
            priority = item.getPriority() if hasattr(item, "getPriority") else None
            result.append(
                SBMLEvent(
                    id=str(item.getId() or f"event_{index + 1}"),
                    name=str(item.getName() or item.getId() or f"event_{index + 1}"),
                    trigger=complement_negated_comparison(
                        SBMLParser._formula_for_sbase(trigger, libsbml)
                    ),
                    delay=SBMLParser._formula_for_sbase(delay, libsbml) or None,
                    use_values_from_trigger_time=bool(
                        item.getUseValuesFromTriggerTime()
                    ),
                    assignments=assignments,
                    trigger_initial_value=(
                        bool(trigger.getInitialValue())
                        if trigger is not None and hasattr(trigger, "getInitialValue")
                        else None
                    ),
                    trigger_persistent=(
                        bool(trigger.getPersistent())
                        if trigger is not None and hasattr(trigger, "getPersistent")
                        else None
                    ),
                    priority=SBMLParser._formula_for_sbase(priority, libsbml) or None,
                )
            )
        return result

    @staticmethod
    def _parse_initial_assignments(
        model: Any, libsbml: Any
    ) -> List[SBMLInitialAssignment]:
        result: List[SBMLInitialAssignment] = []
        count = (
            model.getNumInitialAssignments()
            if hasattr(model, "getNumInitialAssignments")
            else 0
        )
        for index in range(count):
            item = model.getInitialAssignment(index)
            result.append(
                SBMLInitialAssignment(
                    symbol=str(item.getSymbol()),
                    math=SBMLParser._formula_for_sbase(item, libsbml),
                )
            )
        return result

    @staticmethod
    def _parse_units(model: Any) -> Mapping[str, Any]:
        result: Dict[str, Any] = OrderedDict()
        count = (
            model.getNumUnitDefinitions()
            if hasattr(model, "getNumUnitDefinitions")
            else 0
        )
        for index in range(count):
            definition = model.getUnitDefinition(index)
            units = []
            for unit_index in range(definition.getNumUnits()):
                unit = definition.getUnit(unit_index)
                units.append(
                    {
                        "kind": int(unit.getKind()),
                        "scale": int(unit.getScale()),
                        "exponent": int(unit.getExponent()),
                        "multiplier": _float(unit.getMultiplier(), 1),
                    }
                )
            result[str(definition.getId())] = units
        return result


def extract_uniprot_ids(resources: Iterable[str]) -> List[str]:
    """Extract UniProt identifiers from MIRIAM/identifiers.org resources."""

    result = []
    for resource in resources:
        match = re.search(r"uniprot[:/]([A-Z0-9]+)", str(resource), re.IGNORECASE)
        if match:
            result.append(match.group(1))
    return result


def extract_go_terms(resources: Iterable[str]) -> List[str]:
    result = []
    for resource in resources:
        match = re.search(r"GO[:/](\d+)", str(resource), re.IGNORECASE)
        if match:
            result.append(f"GO:{match.group(1)}")
    return result


extractGOTerms = extract_go_terms
extractUniProtIds = extract_uniprot_ids


__all__ = [
    "SBMLParser",
    "extractGOTerms",
    "extractUniProtIds",
    "extract_go_terms",
    "extract_uniprot_ids",
]
