"""Playground-derived SBML atomizer facade backed by C++."""

from __future__ import annotations

import math
import os
from collections import OrderedDict
from pathlib import Path
from typing import Any, Dict, Mapping, Optional

from . import core as _core_mod
from .annotation import (
    AnnotationStats,
    ParsedAnnotation,
    annotations_to_json,
    annotations_to_yaml,
    build_rdf_database,
    compute_annotation_stats,
    extract_uniprot_accessions,
    find_equivalent_species,
    getAnnotationsByQualifier,
    get_all_annotations,
    get_annotations_by_database,
    get_annotations_by_qualifier,
    get_canonical_species,
    get_equivalence,
    parse_resource_uri,
    parse_species_annotations,
)
from .archive import (
    ArchiveSource,
    CombineArchiveExtraction,
    _archive_bytes,
    extract_sbml_from_archive,
    extract_sbml_from_combine_archive,
    extract_sbml_from_omex,
)
from .arrays import (
    ARRAYS_NAMESPACE_V1,
    ArraysFlatteningError,
    flatten_arrays_package,
    flatten_arrays_sbml,
    has_arrays_constructs,
)
from .bng_xml import convertBNGXmlToBNGL, convert_bng_xml_to_bngl
from .core import (
    MODIFICATION_SITES,
    SBO_ADDITIVE_MODIFICATIONS,
    SBO_REMOVAL_MODIFICATIONS,
    EditDistanceMatrixResult,
    ModificationInference,
    addToDependencyGraph,
    add_to_dependency_graph,
    analyzeNamingConventions,
    analyzeReactions,
    analyze_naming_conventions,
    analyze_reactions,
    analyze_structural_topology,
    buildSpeciesCompositionTable,
    build_species_composition_table,
    classifyReaction,
    classify_reaction,
    compute_weights,
    defineEditDistanceMatrix,
    define_edit_distance_matrix,
    disambiguateCollidingSpecies,
    disambiguate_colliding_species,
    findLongestSubstring,
    find_longest_substring,
    getMoleculeTypes,
    getSeedSpecies,
    get_differences,
    get_molecule_types,
    get_seed_species,
    infer_modification,
    levenshtein,
    normalize_sbo_term,
    reconcileSCT,
    reconcile_sct,
    sbo_modification,
    similarity,
    structural_report,
    topologicalSort,
    topological_sort,
)
from .events import (
    EventActionsResult,
    EventSet,
    EventTranslationContext,
    EventTranslationResult,
    foldNumeric,
    fold_numeric,
    parseTimeThreshold,
    parse_time_threshold,
    synthesizeEventActions,
    synthesize_event_actions,
)
from .helpers import (
    BindingException,
    Counter,
    CycleError,
    DefaultDict,
    LogMessage,
    Logger,
    Memoize,
    MemoizeMapped,
    TranslationException,
    cleanParameterValue,
    clean_parameter_value,
    comb,
    compareLists,
    compare_lists,
    convertMathFunction,
    convert_math_function,
    deepCopy,
    deep_copy,
    factorial,
    isNode,
    isValidBNGLName,
    is_valid_bngl_name,
    logMess,
    log_mess,
    logger,
    longestCommonSubstring,
    longest_common_substring,
    pmemoize,
    randInt,
    rand_int,
    sequenceMatcherRatio,
    sequence_matcher_ratio,
    setDifference,
    setIntersection,
    setUnion,
    set_difference,
    set_intersection,
    set_union,
    standardizeName,
)
from .metadata import (
    METADATA_PACKAGE_NAMES,
    attach_preserved_package_metadata,
    extract_package_metadata,
    metadata_payload,
    recover_package_metadata_from_payload,
    source_metadata_payload,
    source_metadata_summary,
)
from .multi import MultiParseResult, parse_multi_package
from .parser import (
    SBMLParser,
    extractGOTerms,
    extractUniProtIds,
    extract_go_terms,
    extract_uniprot_ids,
)
from .rulifier import (
    StateTransition,
    StateTransitionDiagram,
    TransformationCenter,
    TransformationContext,
    analyze_rate_law,
    build_state_transition_diagram,
    collapse_redundant_rules,
    extract_parameters,
    extract_transformation_center,
    find_redundant_rules,
    group_by_reaction_center,
    species_equal,
)
from .structures import (
    Action,
    AtomicPatternResult,
    Component,
    Databases,
    Molecule,
    Rule,
    Species,
    States,
    readFromString,
    read_from_string,
)
from .types import *  # noqa: F401,F403
from .types import AtomizerResult, _model_from_dict, _native_cpp, _sct_from_dict
from .uniprot import (
    UniProtEntry,
    clear_uniprot_cache,
    fetch_uniprot_entry,
)
from .units import apply_unit_scaling, resolve_unit_factor, unit_conversion_factor
from .writer import (
    BNGLGenerationResult,
    ProcessedRate,
    ReversibleRateSplit,
    bnglFunction,
    bnglReaction,
    bngl_function,
    bngl_reaction,
    checkMassAction,
    check_mass_action,
    convert_math_expression,
    curateParameters,
    curate_parameters,
    extendFunction,
    extend_function,
    generateBNGL,
    generate_bngl,
    inlineSBMLFunctions,
    inline_sbml_functions,
    processReactionRate,
    process_reaction_rate,
    splitReversibleRate,
    split_reversible_rate,
    writeCompartments,
    writeFunctions,
    writeMoleculeTypes,
    writeObservables,
    writeParameters,
    writeReactionRules,
    writeReactionRulesAtomized,
    writeReactionRulesFlat,
    writeReactionRulesFlat_V2,
    writeSeedSpecies,
    write_compartments,
    write_functions,
    write_molecule_types,
    write_observables,
    write_parameters,
    write_reaction_rules,
    write_reaction_rules_atomized,
    write_reaction_rules_flat,
    write_reaction_rules_flat_v2,
    write_seed_species,
)

DEFAULT_ATOMIZER_OPTIONS: Dict[str, Any] = {
    "use_id": False,
    "annotation": False,
    "atomize": False,
    "naming_conventions": DEFAULT_NAMING_CONVENTIONS,
    "quiet_mode": False,
    "log_level": "WARNING",
    "actions": "",
    "t_end": 10,
    "n_steps": 100,
    "replace_loc_params": True,
}

_SOURCE_OPTION_ALIASES = {
    "useId": "use_id",
    "namingConventions": "naming_conventions",
    "quietMode": "quiet_mode",
    "logLevel": "log_level",
    "tEnd": "t_end",
    "nSteps": "n_steps",
    "replaceLocParams": "replace_loc_params",
}

_ORIG_DISAMBIGUATE = disambiguate_colliding_species
_ORIG_GENERATE_BNGL = generate_bngl
_ORIG_CONNECT_UNBOUND = _core_mod._connect_unbound_molecules
_ORIG_PARSER_PARSE = SBMLParser.parse
_ORIG_EXTRACT_ARCHIVE = extract_sbml_from_combine_archive


def _normalize_options(options: Mapping[str, Any]) -> Dict[str, Any]:
    normalized = dict(options)
    for source_name, python_name in _SOURCE_OPTION_ALIASES.items():
        if source_name in options:
            if python_name not in options:
                normalized[python_name] = options[source_name]
            normalized.pop(source_name, None)
    return normalized


class Atomizer:
    """BioNetGen-style SBML-to-BNGL atomizer backed by C++."""

    def __init__(
        self, options: Optional[Mapping[str, Any]] = None, **kwargs: Any
    ) -> None:
        self.options = dict(DEFAULT_ATOMIZER_OPTIONS)
        if options:
            self.options.update(_normalize_options(options))
        self.options.update(_normalize_options(kwargs))
        self.parser = SBMLParser()
        self.model = None
        self.sct = None
        self.databases = Databases()
        self._configure_logger()

    def _configure_logger(self) -> None:
        level = self.options.get("logLevel", self.options.get("log_level", "WARNING"))
        quiet_mode = self.options.get(
            "quietMode", self.options.get("quiet_mode", False)
        )
        logger.setLevel(str(level).upper())
        logger.setQuietMode(bool(quiet_mode))

    def set_options(self, options: Mapping[str, Any]) -> None:
        self.options.update(_normalize_options(options))
        self._configure_logger()

    def get_options(self) -> Dict[str, Any]:
        return dict(self.options)

    @staticmethod
    def _initial_amount_expression(species: SBMLSpecies) -> str:
        from .math_builtins import format_number

        if species.initial_amount_set or species.has_only_substance_units:
            return format_number(species.initial_amount)
        if species.initial_concentration_set:
            comp = standardize_name(species.compartment) if species.compartment else ""
            if comp:
                return f"({format_number(species.initial_concentration)} * __compartment_{comp}__)"
            return format_number(species.initial_concentration)
        return format_number(species.initial_amount)

    @staticmethod
    def _parse_t_end_option(raw: Any) -> float:
        if raw is None:
            return 10.0
        if isinstance(raw, bool):
            raise ValueError("t_end must be a non-negative number")
        try:
            value = float(raw)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("t_end must be a non-negative number") from exc
        if math.isnan(value) or value < 0.0:
            raise ValueError("t_end must be a non-negative number")
        return value

    @staticmethod
    def _parse_n_steps_option(raw: Any) -> int:
        if raw is None:
            return 100
        if isinstance(raw, bool):
            raise ValueError("n_steps must be a non-negative integer")
        if isinstance(raw, int):
            if raw < 0:
                raise ValueError("n_steps must be a non-negative integer")
            return raw
        try:
            numeric = float(raw)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("n_steps must be a non-negative integer") from exc
        if not math.isfinite(numeric) or numeric < 0.0 or not numeric.is_integer():
            raise ValueError("n_steps must be a non-negative integer")
        return int(numeric)

    def _atomize_via_python_hooks(
        self, sbml_string: str, source_path: Optional[Path] = None
    ) -> AtomizerResult:
        t_end = self._parse_t_end_option(self.options.get("t_end", 10))
        n_steps = self._parse_n_steps_option(self.options.get("n_steps", 100))
        logger.info("ATM003", "Parsing SBML model...")
        self.model = self.parser.parse(
            sbml_string,
            source_path=source_path,
            native_dae_runtime=bool(self.options.get("native_dae_runtime", False)),
        )
        logger.info(
            "ATM004",
            f'Model "{self.model.name}": {len(self.model.species)} species, '
            f"{len(self.model.reactions)} reactions",
        )
        logger.info("ATM005", "Building species composition table...")
        self.sct = build_species_composition_table(
            self.model,
            use_id=bool(self.options.get("use_id", False)),
            use_annotations=bool(self.options.get("annotation", False)),
            atomize=bool(self.options.get("atomize", False)),
            naming_conventions=self.options.get(
                "naming_conventions", self.options.get("naming_patterns")
            ),
        )
        disambiguated = disambiguate_colliding_species(
            self.sct, self.model, atomize=bool(self.options.get("atomize", False))
        )
        if disambiguated > 0:
            logger.info(
                "ATM008",
                f"Disambiguated {disambiguated} colliding species (isoform collapse)",
            )
        molecule_types = get_molecule_types(
            self.sct,
            self.model.multi_molecule_types if self.model.multi_executable else None,
        )
        logger.info("ATM006", f"Found {len(molecule_types)} molecule types")
        reconcile_sct(
            self.sct, molecule_types, preserve_partial=self.model.multi_executable
        )
        seed_species = get_seed_species(self.sct, self.model)
        logger.info("ATM007", f"Found {len(seed_species)} seed species")
        logger.info("ATM008", "Generating BNGL model...")
        bngl, observable_map = generate_bngl(
            self.model,
            self.sct,
            molecule_types,
            seed_species,
            atomize=bool(self.options.get("atomize", False)),
            actions=str(self.options.get("actions", "") or ""),
            t_end=t_end,
            n_steps=n_steps,
            replace_loc_params=bool(self.options.get("replace_loc_params", True)),
            native_dae_runtime=bool(self.options.get("native_dae_runtime", False)),
        )
        logger.info("ATM009", "BNGL generation complete")
        annotation = self._annotation_data() if self.options.get("annotation") else None
        structural = (
            structural_report(self.sct)
            if bool(self.options.get("atomize", False))
            else None
        )
        result = AtomizerResult(
            bngl=bngl,
            database=self.databases,
            annotation=annotation,
            observable_map=observable_map,
            reaction_rate_functions=dict(self.model.reaction_rate_functions),
            log=logger.getMessages(),
            success=True,
            package_metadata=dict(self.model.package_metadata),
            structural_inference=structural,
        )
        result.requires_ida = bool(
            any(r.type == "algebraic" for r in self.model.rules)
            or getattr(result, "fast_equilibrium_rules", None)
            or getattr(self.model, "fast_equilibrium_rules", None)
        )
        return result

    def _hooks_patched(self, include_archive: bool = False) -> bool:
        return (
            disambiguate_colliding_species is not _ORIG_DISAMBIGUATE
            or generate_bngl is not _ORIG_GENERATE_BNGL
            or _core_mod._connect_unbound_molecules is not _ORIG_CONNECT_UNBOUND
            or type(self.parser).parse is not _ORIG_PARSER_PARSE
            or (
                include_archive
                and extract_sbml_from_combine_archive is not _ORIG_EXTRACT_ARCHIVE
            )
        )

    def _native_options(self, source_path: Optional[Path] = None) -> Dict[str, Any]:
        t_end = self._parse_t_end_option(self.options.get("t_end", 10))
        n_steps = self._parse_n_steps_option(self.options.get("n_steps", 100))
        opts = dict(self.options)
        raw_actions = self.options.get("actions", "")
        opts["actions"] = str(raw_actions) if isinstance(raw_actions, str) else ""
        opts["t_end"] = t_end
        opts["n_steps"] = n_steps
        if source_path is not None:
            opts["source_path"] = str(source_path)
        return opts

    def _build_result_from_native(self, raw: Mapping[str, Any]) -> AtomizerResult:
        if raw.get("model") is not None:
            self.model = _model_from_dict(raw["model"])
            setattr(
                self.model,
                "fast_equilibrium_rules",
                [
                    (str(a), str(b))
                    for a, b in (raw.get("fast_equilibrium_rules") or [])
                ],
            )
        else:
            self.model = None
        self.sct = _sct_from_dict(raw["sct"]) if raw.get("sct") is not None else None

        archive_meta = raw.get("archive_metadata")
        archive_metadata = (
            dict(archive_meta) if archive_meta is not None else OrderedDict()
        )

        if not raw.get("success", False):
            err = str(raw.get("error", "Atomization failed"))
            logger.error("ATM010", f"Atomization failed: {err}")
            result = AtomizerResult(
                bngl="",
                database=self.databases,
                annotation=None,
                observable_map={},
                log=logger.getMessages(),
                success=False,
                error=err,
                archive_metadata=archive_metadata,
            )
            result.requires_ida = bool(raw.get("requires_ida", False))
            if archive_meta and archive_meta.get("warnings"):
                result.log.extend(str(w) for w in archive_meta["warnings"])
            return result

        if self.model is not None:
            logger.info(
                "ATM004",
                f'Model "{self.model.name}": {len(self.model.species)} species, '
                f"{len(self.model.reactions)} reactions",
            )
            for w in self.model.import_warnings:
                if w.category in ("compChecksum", "fastReaction"):
                    logger.warning("ATM004", f"[{w.category}] {w.message}")
        fast_path_msg = next(
            (
                str(entry)
                for entry in (raw.get("log") or [])
                if "Large-model flat fast path enabled" in str(entry)
            ),
            None,
        )
        if fast_path_msg is not None:
            logger.warning("ATM011", fast_path_msg)
        else:
            logger.info("ATM005", "Building species composition table...")
            if self.sct is not None:
                mts = get_molecule_types(
                    self.sct,
                    (
                        self.model.multi_molecule_types
                        if self.model is not None and self.model.multi_executable
                        else None
                    ),
                )
                logger.info("ATM006", f"Found {len(mts)} molecule types")
                seeds = (
                    get_seed_species(self.sct, self.model)
                    if self.model is not None
                    else []
                )
                logger.info("ATM007", f"Found {len(seeds)} seed species")
            logger.info("ATM008", "Generating BNGL model...")
            logger.info("ATM009", "BNGL generation complete")

        result = AtomizerResult(
            bngl=str(raw.get("bngl", "")),
            database=self.databases,
            annotation=raw.get("annotation"),
            observable_map=OrderedDict(
                (str(k), str(v)) for k, v in (raw.get("observable_map") or {}).items()
            ),
            reaction_rate_functions=dict(raw.get("reaction_rate_functions") or {}),
            log=logger.getMessages(),
            success=True,
            archive_metadata=archive_metadata,
            package_metadata=dict(raw.get("package_metadata") or {}),
            structural_inference=raw.get("structural_inference"),
        )
        result.requires_ida = bool(raw.get("requires_ida", False))
        if archive_meta and archive_meta.get("warnings"):
            result.log.extend(str(w) for w in archive_meta["warnings"])
        return result

    def atomize(
        self, sbml_string: str, source_path: Optional[Path] = None
    ) -> AtomizerResult:
        logger.clear()
        try:
            if self._hooks_patched():
                return self._atomize_via_python_hooks(
                    sbml_string, source_path=source_path
                )

            opts = self._native_options(source_path=source_path)
            logger.info("ATM003", "Parsing SBML model...")
            raw = _native_cpp().atomize_sbml(sbml_string, opts)
            return self._build_result_from_native(raw)
        except Exception as exc:
            logger.error("ATM010", f"Atomization failed: {exc}")
            return AtomizerResult(
                bngl="",
                database=self.databases,
                annotation=None,
                observable_map={},
                log=logger.getMessages(),
                success=False,
                error=str(exc),
            )

    def atomize_archive(
        self, archive: ArchiveSource, member: Optional[str] = None
    ) -> AtomizerResult:
        """Extract the selected SBML document from a COMBINE/OMEX archive."""

        if self._hooks_patched(include_archive=True):
            extraction = extract_sbml_from_combine_archive(archive, member=member)
            result = self.atomize(extraction.sbml)
            result.archive_metadata = {
                "format": "COMBINE/OMEX",
                "member": extraction.member,
                "candidates": list(extraction.candidates),
                "manifestMember": extraction.manifest_member,
                "manifestEntries": [
                    dict(entry) for entry in extraction.manifest_entries
                ],
            }
            if extraction.warnings:
                result.log.extend(extraction.warnings)
                result.archive_metadata["warnings"] = list(extraction.warnings)
            return result

        archive_bytes = (
            bytes(archive)
            if isinstance(archive, memoryview)
            else _archive_bytes(archive)
        )
        logger.clear()
        try:
            opts = self._native_options()
        except ValueError as exc:
            logger.error("ATM010", f"Atomization failed: {exc}")
            return AtomizerResult(
                bngl="",
                database=self.databases,
                annotation=None,
                observable_map={},
                log=logger.getMessages(),
                success=False,
                error=str(exc),
            )
        logger.info("ATM003", "Parsing SBML model...")
        raw = _native_cpp().atomize_archive(archive_bytes, opts, member=member)
        return self._build_result_from_native(raw)

    def flat_translation(self, sbml_string: str) -> AtomizerResult:
        previous = self.options.get("atomize", False)
        self.options["atomize"] = False
        try:
            return self.atomize(sbml_string)
        finally:
            self.options["atomize"] = previous

    def full_atomization(self, sbml_string: str) -> AtomizerResult:
        previous = self.options.get("atomize", False)
        self.options["atomize"] = True
        try:
            return self.atomize(sbml_string)
        finally:
            self.options["atomize"] = previous

    def get_model(self):
        return self.model

    def get_sct(self):
        return self.sct

    def get_databases(self) -> Databases:
        return self.databases

    def get_uniprot_ids(self, species_id: str) -> list:
        if self.model is None or species_id not in self.model.species:
            return []
        resources = [
            resource
            for annotation in self.model.species[species_id].annotations
            for resource in annotation.resources
        ]
        return extract_uniprot_ids(resources)

    def analyze_naming(self):
        if self.model is None:
            return None
        return analyze_naming_conventions(
            [item.name or item_id for item_id, item in self.model.species.items()],
            self.options.get("naming_conventions", self.options.get("naming_patterns")),
        )

    def analyze_reaction_patterns(self):
        return analyze_reactions(self.model) if self.model is not None else None

    def structural_report(self) -> Optional[Dict[str, Any]]:
        if self.sct is None:
            return None
        return structural_report(self.sct)

    def clear(self) -> None:
        self.model = None
        self.sct = None
        self.databases = Databases()
        logger.clear()

    def _annotation_data(self) -> Dict[str, Any]:
        if self.model is None:
            return {}
        return {
            "species": {
                species_id: {
                    "name": species.name,
                    "annotations": [
                        {
                            "type": annotation.qualifier_type,
                            "biologicalQualifier": annotation.biological_qualifier,
                            "modelQualifier": annotation.model_qualifier,
                            "resources": list(annotation.resources),
                        }
                        for annotation in species.annotations
                    ],
                }
                for species_id, species in self.model.species.items()
                if species.annotations
            },
            "reactions": {},
            "compartments": {
                compartment_id: {
                    "name": compartment.name,
                    "dimensions": compartment.spatial_dimensions,
                    "size": compartment.size,
                }
                for compartment_id, compartment in self.model.compartments.items()
            },
        }

    setOptions = set_options
    getOptions = get_options
    atomizeArchive = atomize_archive
    flatTranslation = flat_translation
    fullAtomization = full_atomization
    getModel = get_model
    getSCT = get_sct
    getDatabases = get_databases
    getUniProtIds = get_uniprot_ids
    analyzeNaming = analyze_naming
    analyzeReactionPatterns = analyze_reaction_patterns
    structuralReport = structural_report


def sbml_to_bngl(
    sbml_string: str, options: Optional[Mapping[str, Any]] = None, **kwargs: Any
) -> AtomizerResult:
    return Atomizer(options, **kwargs).atomize(sbml_string)


def sbml_to_bngl_flat(
    sbml_string: str, options: Optional[Mapping[str, Any]] = None, **kwargs: Any
) -> AtomizerResult:
    return Atomizer(options, atomize=False, **kwargs).flat_translation(sbml_string)


def sbml_to_bngl_atomized(
    sbml_string: str, options: Optional[Mapping[str, Any]] = None, **kwargs: Any
) -> AtomizerResult:
    return Atomizer(options, atomize=True, **kwargs).full_atomization(sbml_string)


sbmlToBngl = sbml_to_bngl
sbmlToBnglFlat = sbml_to_bngl_flat
sbmlToBnglAtomized = sbml_to_bngl_atomized


__all__ = [
    "Action",
    "ArchiveSource",
    "Atomizer",
    "AtomicPatternResult",
    "AnnotationStats",
    "BindingException",
    "BNGLGenerationResult",
    "BNGL_LEXER_KEYWORDS",
    "Component",
    "CombineArchiveExtraction",
    "Counter",
    "CycleError",
    "DefaultDict",
    "DEFAULT_ATOMIZER_OPTIONS",
    "DEFAULT_NAMING_CONVENTIONS",
    "Databases",
    "EditDistanceMatrixResult",
    "EventActionsResult",
    "EventSet",
    "EventTranslationContext",
    "EventTranslationResult",
    "LogMessage",
    "Logger",
    "Memoize",
    "MemoizeMapped",
    "Molecule",
    "ModificationInference",
    "MODIFICATION_SITES",
    "NamingConventions",
    "SBO_ADDITIVE_MODIFICATIONS",
    "SBO_REMOVAL_MODIFICATIONS",
    "MultiParseResult",
    "ParsedAnnotation",
    "Rule",
    "ReversibleRateSplit",
    "SBMLParser",
    "Species",
    "States",
    "StateTransition",
    "StateTransitionDiagram",
    "TransformationCenter",
    "TransformationContext",
    "TranslationException",
    "UniProtEntry",
    "analyze_naming_conventions",
    "analyzeNamingConventions",
    "analyze_reactions",
    "analyzeReactions",
    "analyze_structural_topology",
    "analyze_rate_law",
    "annotations_to_json",
    "annotations_to_yaml",
    "apply_unit_scaling",
    "addToDependencyGraph",
    "add_to_dependency_graph",
    "build_state_transition_diagram",
    "build_species_composition_table",
    "buildSpeciesCompositionTable",
    "cleanParameterValue",
    "clean_parameter_value",
    "convertBNGXmlToBNGL",
    "convert_bng_xml_to_bngl",
    "bngl_function",
    "bnglFunction",
    "bnglReaction",
    "bngl_reaction",
    "curateParameters",
    "curate_parameters",
    "classify_reaction",
    "classifyReaction",
    "clear_uniprot_cache",
    "comb",
    "compareLists",
    "compare_lists",
    "compute_annotation_stats",
    "collapse_redundant_rules",
    "convertMathFunction",
    "convert_math_function",
    "deepCopy",
    "deep_copy",
    "defineEditDistanceMatrix",
    "define_edit_distance_matrix",
    "disambiguate_colliding_species",
    "disambiguateCollidingSpecies",
    "extend_function",
    "extract_go_terms",
    "extractGOTerms",
    "extractUniProtIds",
    "extract_uniprot_accessions",
    "extract_sbml_from_combine_archive",
    "extract_sbml_from_archive",
    "extract_sbml_from_omex",
    "extract_uniprot_ids",
    "extract_parameters",
    "extract_transformation_center",
    "factorial",
    "find_equivalent_species",
    "findLongestSubstring",
    "find_longest_substring",
    "find_redundant_rules",
    "fold_numeric",
    "foldNumeric",
    "fetch_uniprot_entry",
    "generate_bngl",
    "generateBNGL",
    "write_reaction_rules",
    "writeReactionRules",
    "write_reaction_rules_flat",
    "writeReactionRulesFlat",
    "write_reaction_rules_atomized",
    "writeReactionRulesAtomized",
    "write_reaction_rules_flat_v2",
    "writeReactionRulesFlat_V2",
    "inlineSBMLFunctions",
    "inline_sbml_functions",
    "get_molecule_types",
    "getMoleculeTypes",
    "get_all_annotations",
    "getAnnotationsByQualifier",
    "get_annotations_by_database",
    "get_annotations_by_qualifier",
    "get_canonical_species",
    "get_equivalence",
    "get_seed_species",
    "getSeedSpecies",
    "group_by_reaction_center",
    "build_rdf_database",
    "isNode",
    "isValidBNGLName",
    "is_valid_bngl_name",
    "levenshtein",
    "logMess",
    "log_mess",
    "logger",
    "longestCommonSubstring",
    "longest_common_substring",
    "pmemoize",
    "randInt",
    "rand_int",
    "read_from_string",
    "readFromString",
    "resolve_unit_factor",
    "reconcileSCT",
    "parse_time_threshold",
    "parseTimeThreshold",
    "ARRAYS_NAMESPACE_V1",
    "ArraysFlatteningError",
    "flatten_arrays_package",
    "flatten_arrays_sbml",
    "has_arrays_constructs",
    "parse_multi_package",
    "METADATA_PACKAGE_NAMES",
    "attach_preserved_package_metadata",
    "extract_package_metadata",
    "metadata_payload",
    "recover_package_metadata_from_payload",
    "source_metadata_summary",
    "source_metadata_payload",
    "parse_resource_uri",
    "parse_species_annotations",
    "sbml_to_bngl",
    "sbml_to_bngl_atomized",
    "sbml_to_bngl_flat",
    "sbmlToBngl",
    "sbmlToBnglAtomized",
    "sbmlToBnglFlat",
    "species_equal",
    "splitReversibleRate",
    "split_reversible_rate",
    "sequenceMatcherRatio",
    "sequence_matcher_ratio",
    "setDifference",
    "setIntersection",
    "setUnion",
    "set_difference",
    "set_intersection",
    "set_union",
    "similarity",
    "topological_sort",
    "topologicalSort",
    "structural_report",
    "normalize_sbo_term",
    "sbo_modification",
    "synthesize_event_actions",
    "standardizeName",
    "unit_conversion_factor",
]
