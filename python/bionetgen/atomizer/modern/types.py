"""Data contracts for the Playground-derived Python atomizer."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Mapping as MappingABC
from dataclasses import dataclass, field
from typing import Any, Dict, Iterator, List, Mapping, Optional, Set, Tuple, Union

from .structures import Species


@dataclass
class AnnotationInfo:
    qualifier_type: int = -1
    biological_qualifier: Optional[int] = None
    model_qualifier: Optional[int] = None
    resources: List[str] = field(default_factory=list)
    # Keep the source qualifier spelling when the XML parser can provide it.
    # Integer enum fields remain the public compatibility contract.
    qualifier: Optional[str] = None


@dataclass
class SBMLCompartment:
    id: str
    name: str = ""
    spatial_dimensions: float = 3
    size: float = 1
    units: str = ""
    constant: bool = True
    outside: Optional[str] = None
    compartment_type: Optional[str] = None
    # SBML Multi marks type compartments with multi:isType.  Core
    # compartments remain false by default.
    is_type: bool = False
    size_set: bool = False
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""


@dataclass
class SBMLParameter:
    id: str
    name: str = ""
    value: float = 0
    units: str = ""
    constant: bool = True
    # True when the SBML ``value`` attribute was present.  A non-constant
    # parameter without a value attribute has no defined initial value in SBML
    # (its value is supplied by an assignment rule, if any) and must not be
    # seeded with the default 0, which would shadow that rule.
    value_set: bool = False
    scope: str = "global"
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""


@dataclass
class SBMLSpecies:
    id: str
    name: str = ""
    compartment: str = ""
    initial_concentration: float = 0
    initial_amount: float = 0
    substance_units: str = ""
    has_only_substance_units: bool = False
    boundary_condition: bool = False
    constant: bool = False
    annotations: List[AnnotationInfo] = field(default_factory=list)
    # ``None`` represents an unavailable raw-SBML presence flag.  This mirrors
    # the Playground contract, where an absent flag falls back to a non-zero
    # parsed value while an explicit false remains authoritative.
    initial_amount_set: Optional[bool] = None
    initial_concentration_set: Optional[bool] = None
    sbo_term: Optional[str] = None
    conversion_factor: Optional[str] = None
    charge: Optional[float] = None
    species_type: Optional[str] = None
    metaid: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""


@dataclass
class SBMLSpeciesReference:
    species: str
    stoichiometry: float = 1
    constant: bool = True
    id: Optional[str] = None
    stoichiometry_set: bool = False
    variable_stoichiometry: bool = False
    stoichiometry_math: str = ""
    compartment_reference: Optional[str] = None
    multi_component_maps: List[Any] = field(default_factory=list)


@dataclass
class SBMLModifierSpeciesReference:
    species: str


@dataclass
class SBMLMultiComponentMap:
    """Structured SBML Multi component-map record."""

    reactant: str
    reactant_component: str
    product_component: str
    id: Optional[str] = None
    name: str = ""

    @property
    def reactantComponent(self) -> str:
        return self.reactant_component

    @property
    def productComponent(self) -> str:
        return self.product_component


class SBMLKineticLaw(dict):
    """Mapping-compatible kinetic law with convenient attribute access."""

    def __init__(
        self,
        math: str = "",
        math_ml: str = "",
        local_parameters: Optional[List[SBMLParameter]] = None,
    ) -> None:
        super().__init__(
            math=math, mathML=math_ml, localParameters=local_parameters or []
        )
        self.math = math
        self.math_ml = math_ml
        self.local_parameters = local_parameters or []


@dataclass
class SBMLReaction:
    id: str
    name: str = ""
    reversible: bool = False
    fast: bool = False
    reactants: List[SBMLSpeciesReference] = field(default_factory=list)
    products: List[SBMLSpeciesReference] = field(default_factory=list)
    modifiers: List[Union[str, SBMLModifierSpeciesReference]] = field(
        default_factory=list
    )
    kinetic_law: Optional[Any] = None
    compartment: Optional[str] = None
    conversion_factor: Optional[str] = None
    multi_intra_species: bool = False
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""


@dataclass
class SBMLRule:
    type: str
    variable: Optional[str] = None
    math: str = ""
    math_from_empty_boolean: bool = False
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""


@dataclass
class SBMLFunctionDefinition:
    id: str
    name: str = ""
    math: str = ""
    arguments: List[str] = field(default_factory=list)
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""


@dataclass
class SBMLEventAssignment(MappingABC[str, str]):
    """Structured event assignment matching the Playground object contract."""

    variable: str
    math: str

    _FIELDS = ("variable", "math")

    def __getitem__(self, key: Union[str, int]) -> str:
        if isinstance(key, int):
            return (self.variable, self.math)[key]
        if key not in self._FIELDS:
            raise KeyError(key)
        return getattr(self, key)

    def __iter__(self) -> Iterator[str]:
        return iter(self._FIELDS)

    def __len__(self) -> int:
        return len(self._FIELDS)

    def get(self, key: str, default: Any = None) -> Any:
        return getattr(self, key, default)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, SBMLEventAssignment):
            return (self.variable, self.math) == (other.variable, other.math)
        if isinstance(other, MappingABC):
            return self.variable == other.get("variable") and self.math == other.get(
                "math"
            )
        if isinstance(other, (tuple, list)):
            return len(other) == 2 and (self.variable, self.math) == tuple(other)
        return NotImplemented


def coerce_event_assignment(assignment: Any) -> SBMLEventAssignment:
    """Convert legacy tuple/list or mapping assignments to source-shaped records."""

    if isinstance(assignment, SBMLEventAssignment):
        return assignment
    if isinstance(assignment, MappingABC):
        return SBMLEventAssignment(
            variable=str(assignment.get("variable", "")),
            math=str(assignment.get("math", "")),
        )
    if isinstance(assignment, (tuple, list)):
        return SBMLEventAssignment(
            variable=str(assignment[0]) if len(assignment) > 0 else "",
            math=str(assignment[1]) if len(assignment) > 1 else "",
        )
    return SBMLEventAssignment(variable="", math="")


@dataclass
class SBMLEvent:
    id: str
    name: str = ""
    trigger: str = ""
    delay: Optional[str] = None
    use_values_from_trigger_time: bool = True
    assignments: List[Union[SBMLEventAssignment, Tuple[str, str]]] = field(
        default_factory=list
    )
    trigger_initial_value: Optional[bool] = None
    trigger_persistent: Optional[bool] = None
    priority: Optional[str] = None
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""

    def __post_init__(self) -> None:
        self.assignments = [
            coerce_event_assignment(assignment) for assignment in self.assignments
        ]


@dataclass
class SBMLInitialAssignment:
    symbol: str
    math: str
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""


@dataclass
class SBMLImportWarning(MappingABC[str, Any]):
    """Structured import diagnostic matching the Playground record contract.

    The mapping view preserves BNG3's existing ``warning["category"]`` and
    ``warning.get(...)`` callers while exposing the source-shaped attributes.
    """

    category: str
    message: str
    count: int
    severity: str

    _FIELDS = ("category", "message", "count", "severity")

    def __getitem__(self, key: str) -> Any:
        if key not in self._FIELDS:
            raise KeyError(key)
        return getattr(self, key)

    def __iter__(self) -> Iterator[str]:
        return iter(self._FIELDS)

    def __len__(self) -> int:
        return len(self._FIELDS)

    def get(self, key: str, default: Any = None) -> Any:
        return getattr(self, key, default)


def coerce_import_warning(warning: Any) -> SBMLImportWarning:
    """Convert legacy dictionary diagnostics to source-shaped records."""

    if isinstance(warning, SBMLImportWarning):
        return warning
    if isinstance(warning, Mapping):
        try:
            count = int(warning.get("count", 1))
        except (TypeError, ValueError):
            count = 1
        return SBMLImportWarning(
            category=str(warning.get("category", "import")),
            message=str(warning.get("message", "")),
            count=count,
            severity=str(warning.get("severity", "info")),
        )
    return SBMLImportWarning(
        category="import", message=str(warning), count=1, severity="info"
    )


@dataclass
class SBMLModel:
    id: str
    name: str = ""
    compartments: Mapping[str, SBMLCompartment] = field(default_factory=OrderedDict)
    species: Mapping[str, SBMLSpecies] = field(default_factory=OrderedDict)
    parameters: Mapping[str, SBMLParameter] = field(default_factory=OrderedDict)
    reactions: Mapping[str, SBMLReaction] = field(default_factory=OrderedDict)
    rules: List[SBMLRule] = field(default_factory=list)
    function_definitions: Mapping[str, SBMLFunctionDefinition] = field(
        default_factory=OrderedDict
    )
    events: List[SBMLEvent] = field(default_factory=list)
    initial_assignments: List[SBMLInitialAssignment] = field(default_factory=list)
    species_by_compartment: Mapping[str, List[str]] = field(default_factory=OrderedDict)
    unit_definitions: Mapping[str, Any] = field(default_factory=OrderedDict)
    level: Optional[int] = None
    version: Optional[int] = None
    substance_units: str = ""
    time_units: str = ""
    volume_units: str = ""
    area_units: str = ""
    length_units: str = ""
    extent_units: str = ""
    conversion_factor: Optional[str] = None
    constraint_count: int = 0
    metaid: Optional[str] = None
    sbo_term: Optional[str] = None
    notes_xml: str = ""
    annotation_xml: str = ""
    source_metadata_payload: str = ""
    package_metadata: Mapping[str, Any] = field(default_factory=OrderedDict)
    declared_packages: Mapping[str, str] = field(default_factory=OrderedDict)
    package_required: Mapping[str, bool] = field(default_factory=OrderedDict)
    package_counts: Mapping[str, int] = field(default_factory=OrderedDict)
    multi_molecule_types: List[str] = field(default_factory=list)
    multi_complex_patterns: List[str] = field(default_factory=list)
    multi_seed_patterns: List[str] = field(default_factory=list)
    # Executable SBML Multi reconstruction.  The legacy string fields above
    # remain for callers that only consume diagnostics/comments.
    multi_species_patterns: Mapping[str, str] = field(default_factory=OrderedDict)
    multi_species_pattern_variants: Mapping[str, List[str]] = field(
        default_factory=OrderedDict
    )
    multi_species_component_positions: Mapping[str, Any] = field(
        default_factory=OrderedDict
    )
    multi_species_variant_component_positions: Mapping[str, Any] = field(
        default_factory=OrderedDict
    )
    multi_species_explicit_binding_positions: Mapping[str, Any] = field(
        default_factory=OrderedDict
    )
    multi_species_allowed_feature_states: Mapping[str, Any] = field(
        default_factory=OrderedDict
    )
    multi_abstract_species_ids: Set[str] = field(default_factory=set)
    multi_type_patterns: Mapping[str, str] = field(default_factory=OrderedDict)
    multi_component_aliases: Mapping[str, Any] = field(default_factory=OrderedDict)
    multi_reaction_mappings: Mapping[str, Any] = field(default_factory=OrderedDict)
    multi_compartment_references: Mapping[str, Any] = field(default_factory=OrderedDict)
    multi_binding_site_placements: Mapping[str, Any] = field(
        default_factory=OrderedDict
    )
    multi_numeric_values: Mapping[str, str] = field(default_factory=OrderedDict)
    multi_species_ref_observables: Mapping[Tuple[str, str], Tuple[str, str]] = field(
        default_factory=OrderedDict
    )
    multi_feature_count_specs: Mapping[Tuple[str, str], Any] = field(
        default_factory=OrderedDict
    )
    multi_anchor_links: Mapping[str, List[str]] = field(default_factory=OrderedDict)
    multi_executable: bool = False
    # The BNGL function that states each reaction's rate, keyed by the
    # source reaction id.  SBML Level 3 Version 2 Core, Sec. 4.11.8: the
    # value of a Reaction's ``id`` denotes that reaction's rate.
    reaction_rate_functions: Mapping[str, str] = field(default_factory=OrderedDict)
    import_warnings: List[Union[Dict[str, Any], SBMLImportWarning]] = field(
        default_factory=list
    )

    def __post_init__(self) -> None:
        self.import_warnings = [
            coerce_import_warning(warning) for warning in self.import_warnings
        ]


@dataclass
class ReactionPattern:
    type: str
    reactants: List[str]
    products: List[str]
    modifiers: List[str] = field(default_factory=list)
    catalyst: Optional[str] = None


@dataclass
class StructuralInference:
    """Machine-readable record of one structural atomization decision.

    The record states which molecular interpretation was inferred for an SBML
    species, how confident that interpretation is, and which alternative
    interpretations remain consistent with the SBML source.  ``confidence`` is
    one of ``explicit-pattern``, ``sbo-term``, ``reaction-topology``,
    ``name-heuristic`` or ``elemental``.
    """

    species_id: str
    name: str = ""
    molecules: List[str] = field(default_factory=list)
    sites: List[str] = field(default_factory=list)
    bonds: List[Tuple[str, str]] = field(default_factory=list)
    states: Dict[str, str] = field(default_factory=dict)
    confidence: str = "elemental"
    reason: str = ""
    alternatives: List[Dict[str, Any]] = field(default_factory=list)
    is_elemental: bool = True


@dataclass
class SCTEntry:
    structure: Species
    components: List[str]
    sbml_id: str
    is_elemental: bool
    modifications: Dict[str, str] = field(default_factory=dict)
    weight: int = 0
    bonds: List[Tuple[str, str]] = field(default_factory=list)
    inference: Optional[StructuralInference] = None


@dataclass
class SpeciesCompositionTable:
    entries: Mapping[str, SCTEntry] = field(default_factory=OrderedDict)
    dependencies: Mapping[str, set] = field(default_factory=OrderedDict)
    reverse_dependencies: Mapping[str, set] = field(default_factory=OrderedDict)
    sorted_species: List[str] = field(default_factory=list)
    weights: List[Tuple[str, int]] = field(default_factory=list)
    inferences: Mapping[str, StructuralInference] = field(default_factory=OrderedDict)


@dataclass
class SeedSpeciesEntry:
    species: Species
    concentration: str
    compartment: str
    sbml_id: str


@dataclass
class AtomizerResult:
    bngl: str
    database: Any = None
    annotation: Any = None
    observable_map: Mapping[str, str] = field(default_factory=OrderedDict)
    # The BNGL function that states each reaction's rate, keyed by the
    # source reaction id.  SBML Level 3 Version 2 Core, Sec. 4.11.8: the
    # value of a Reaction's ``id`` denotes that reaction's rate.
    reaction_rate_functions: Mapping[str, str] = field(default_factory=OrderedDict)
    log: List[Any] = field(default_factory=list)
    success: bool = True
    error: Optional[str] = None
    archive_metadata: Mapping[str, Any] = field(default_factory=OrderedDict)
    package_metadata: Mapping[str, Any] = field(default_factory=OrderedDict)
    # Machine-readable structural atomization record.  Present for the
    # atomized translation; ``None`` for the flat translation.
    structural_inference: Optional[Mapping[str, Any]] = None
    requires_ida: bool = False


@dataclass
class NamingConventions:
    """Playground naming-convention configuration with Python-native keys."""

    modification_list: List[str] = field(default_factory=list)
    reaction_site: List[str] = field(default_factory=list)
    reaction_state: List[str] = field(default_factory=list)
    definitions: List[Dict[str, int]] = field(default_factory=list)
    patterns: Mapping[Tuple[str, ...], str] = field(default_factory=OrderedDict)


def _alias_property(target: str) -> property:
    """Create a writable camel-case view over a snake_case data field."""

    return property(
        lambda instance: getattr(instance, target),
        lambda instance, value: setattr(instance, target, value),
    )


# Preserve the public field spellings from the TypeScript config contracts
# alongside BNG3's snake_case Python data model.
AnnotationInfo.qualifierType = _alias_property("qualifier_type")
AnnotationInfo.biologicalQualifier = _alias_property("biological_qualifier")
AnnotationInfo.modelQualifier = _alias_property("model_qualifier")

SBMLCompartment.spatialDimensions = _alias_property("spatial_dimensions")
SBMLCompartment.isType = _alias_property("is_type")
SBMLCompartment.sizeSet = _alias_property("size_set")
SBMLCompartment.metaId = _alias_property("metaid")
SBMLCompartment.sboTerm = _alias_property("sbo_term")

SBMLParameter.metaId = _alias_property("metaid")
SBMLParameter.sboTerm = _alias_property("sbo_term")

SBMLSpecies.initialConcentration = _alias_property("initial_concentration")
SBMLSpecies.initialAmount = _alias_property("initial_amount")
SBMLSpecies.substanceUnits = _alias_property("substance_units")
SBMLSpecies.hasOnlySubstanceUnits = _alias_property("has_only_substance_units")
SBMLSpecies.boundaryCondition = _alias_property("boundary_condition")
SBMLSpecies.initialAmountSet = _alias_property("initial_amount_set")
SBMLSpecies.initialConcentrationSet = _alias_property("initial_concentration_set")
SBMLSpecies.sboTerm = _alias_property("sbo_term")
SBMLSpecies.conversionFactor = _alias_property("conversion_factor")
SBMLSpecies.speciesType = _alias_property("species_type")
SBMLSpecies.metaId = _alias_property("metaid")

SBMLSpeciesReference.stoichiometrySet = _alias_property("stoichiometry_set")
SBMLSpeciesReference.variableStoichiometry = _alias_property("variable_stoichiometry")
SBMLSpeciesReference.compartmentReference = _alias_property("compartment_reference")
SBMLSpeciesReference.multiComponentMaps = _alias_property("multi_component_maps")

SBMLKineticLaw.mathML = _alias_property("math_ml")
SBMLKineticLaw.localParameters = _alias_property("local_parameters")

SBMLReaction.kineticLaw = _alias_property("kinetic_law")
SBMLReaction.conversionFactor = _alias_property("conversion_factor")
SBMLReaction.multiIntraSpecies = _alias_property("multi_intra_species")
SBMLReaction.metaId = _alias_property("metaid")
SBMLReaction.sboTerm = _alias_property("sbo_term")

SBMLRule.metaId = _alias_property("metaid")
SBMLRule.sboTerm = _alias_property("sbo_term")
SBMLFunctionDefinition.metaId = _alias_property("metaid")
SBMLFunctionDefinition.sboTerm = _alias_property("sbo_term")

SBMLEvent.useValuesFromTriggerTime = _alias_property("use_values_from_trigger_time")
SBMLEvent.triggerInitialValue = _alias_property("trigger_initial_value")
SBMLEvent.triggerPersistent = _alias_property("trigger_persistent")
SBMLEvent.metaId = _alias_property("metaid")
SBMLEvent.sboTerm = _alias_property("sbo_term")
SBMLInitialAssignment.metaId = _alias_property("metaid")
SBMLInitialAssignment.sboTerm = _alias_property("sbo_term")

SBMLModel.functionDefinitions = _alias_property("function_definitions")
SBMLModel.speciesByCompartment = _alias_property("species_by_compartment")
SBMLModel.substanceUnits = _alias_property("substance_units")
SBMLModel.timeUnits = _alias_property("time_units")
SBMLModel.volumeUnits = _alias_property("volume_units")
SBMLModel.areaUnits = _alias_property("area_units")
SBMLModel.lengthUnits = _alias_property("length_units")
SBMLModel.extentUnits = _alias_property("extent_units")
SBMLModel.conversionFactor = _alias_property("conversion_factor")
SBMLModel.constraintCount = _alias_property("constraint_count")
SBMLModel.metaId = _alias_property("metaid")
SBMLModel.sboTerm = _alias_property("sbo_term")
SBMLModel.declaredPackages = _alias_property("declared_packages")
SBMLModel.packageMetadata = _alias_property("package_metadata")
SBMLModel.packageRequired = _alias_property("package_required")
SBMLModel.packageCounts = _alias_property("package_counts")
SBMLModel.multiMoleculeTypes = _alias_property("multi_molecule_types")
SBMLModel.multiComplexPatterns = _alias_property("multi_complex_patterns")
SBMLModel.multiSeedPatterns = _alias_property("multi_seed_patterns")
SBMLModel.multiSpeciesPatterns = _alias_property("multi_species_patterns")
SBMLModel.multiTypePatterns = _alias_property("multi_type_patterns")
SBMLModel.multiComponentAliases = _alias_property("multi_component_aliases")
SBMLModel.multiReactionMappings = _alias_property("multi_reaction_mappings")
SBMLModel.multiCompartmentReferences = _alias_property("multi_compartment_references")
SBMLModel.multiBindingSitePlacements = _alias_property("multi_binding_site_placements")
SBMLModel.multiNumericValues = _alias_property("multi_numeric_values")
SBMLModel.multiExecutable = _alias_property("multi_executable")
SBMLModel.importWarnings = _alias_property("import_warnings")

SCTEntry.sbmlId = _alias_property("sbml_id")
SCTEntry.isElemental = _alias_property("is_elemental")
SpeciesCompositionTable.reverseDependencies = _alias_property("reverse_dependencies")
SpeciesCompositionTable.sortedSpecies = _alias_property("sorted_species")
SeedSpeciesEntry.sbmlId = _alias_property("sbml_id")
AtomizerResult.observableMap = _alias_property("observable_map")
AtomizerResult.packageMetadata = _alias_property("package_metadata")
AtomizerResult.structuralInference = _alias_property("structural_inference")
NamingConventions.modificationList = _alias_property("modification_list")
NamingConventions.reactionSite = _alias_property("reaction_site")
NamingConventions.reactionState = _alias_property("reaction_state")

StructuralInference.speciesId = _alias_property("species_id")
StructuralInference.isElemental = _alias_property("is_elemental")


DEFAULT_NAMING_PATTERNS = {
    ("+ p",): "Phosphorylation",
    ("+ P",): "Phosphorylation",
    ("+ _", "+ p"): "Phosphorylation",
    ("+ _", "+ P"): "Phosphorylation",
    ("+ p", "+ h", "+ o", "+ s"): "Phosphorylation",
    ("+ p", "+ h", "+ o", "+ s", "+ p", "+ h", "+ o"): "Phosphorylation",
    ("+ p", "+ p"): "Double-Phosphorylation",
    ("+ P", "+ P"): "Double-Phosphorylation",
    ("+ _", "+ P", "+ P"): "Double-Phosphorylation",
    ("+ P", "+ P", "+ _"): "Double-Phosphorylation",
    ("+ _", "+ p", "+ p"): "Double-Phosphorylation",
    ("+ p", "+ p", "+ p"): "Triple-Phosphorylation",
    ("+ P", "+ P", "+ P"): "Triple-Phosphorylation",
    ("+ u", "+ b"): "Ubiquitination",
    ("+ U", "+ b"): "Ubiquitination",
    ("+ _", "+ u", "+ b"): "Ubiquitination",
    ("+ _", "+ U", "+ b"): "Ubiquitination",
    ("+ u", "+ b", "+ i", "+ q"): "Ubiquitination",
    ("+ a", "+ c"): "Acetylation",
    ("+ A", "+ c"): "Acetylation",
    ("+ _", "+ a", "+ c"): "Acetylation",
    ("+ a", "+ c", "+ e", "+ t"): "Acetylation",
    ("+ m", "+ e"): "Methylation",
    ("+ M", "+ e"): "Methylation",
    ("+ _", "+ m", "+ e"): "Methylation",
    ("+ m", "+ e", "+ t", "+ h"): "Methylation",
    ("+ a",): "Activation",
    ("+ A",): "Activation",
    ("+ *",): "Activation",
    ("+ _", "+ a"): "Activation",
    ("+ _", "+ A"): "Activation",
    ("+ _", "+ a", "+ c", "+ t"): "Activation",
    ("+ a", "+ c", "+ t", "+ i", "+ v", "+ e"): "Activation",
    ("+ i",): "Inactivation",
    ("+ I",): "Inactivation",
    ("+ _", "+ i"): "Inactivation",
    ("+ _", "+ I"): "Inactivation",
    ("+ i", "+ n", "+ a", "+ c", "+ t"): "Inactivation",
    ("+ _",): "Binding",
    ("+ _", "+ b", "+ o", "+ u", "+ n", "+ d"): "Binding",
    ("+ _", "+ c", "+ y", "+ t"): "Localization",
    ("+ _", "+ n", "+ u", "+ c"): "Localization",
    ("+ _", "+ m", "+ e", "+ m"): "Localization",
    ("+ _", "+ p", "+ m"): "Localization",
    ("+ _", "+ e", "+ r"): "Localization",
    ("+ 2",): "Dimerization",
    ("+ _", "+ d", "+ i", "+ m"): "Dimerization",
    ("+ _", "+ d", "+ i", "+ m", "+ e", "+ r"): "Dimerization",
    ("+ 3",): "Trimerization",
    ("+ _", "+ t", "+ r", "+ i", "+ m"): "Trimerization",
}


DEFAULT_NAMING_CONVENTIONS = NamingConventions(
    modification_list=[
        "Phosphorylation",
        "Double-Phosphorylation",
        "Triple-Phosphorylation",
        "Dephosphorylation",
        "Ubiquitination",
        "Deubiquitination",
        "Acetylation",
        "Deacetylation",
        "Methylation",
        "Demethylation",
        "Activation",
        "Inactivation",
        "Binding",
        "Unbinding",
        "Localization",
        "Translocation",
        "Dimerization",
        "Trimerization",
        "Oligomerization",
        "Cleavage",
        "Synthesis",
        "Degradation",
    ],
    reaction_site=[
        "phospho",
        "phos",
        "p",
        "ub",
        "ubiq",
        "ac",
        "acet",
        "me",
        "methyl",
        "act",
        "active",
        "inact",
        "inactive",
    ],
    reaction_state=[
        "P",
        "PP",
        "PPP",
        "U",
        "UU",
        "Ac",
        "Me",
        "MeMe",
        "A",
        "I",
        "0",
        "1",
    ],
    definitions=[
        {"rsi": 0, "rst": 0},
        {"rsi": 0, "rst": 1},
        {"rsi": 1, "rst": 2},
    ],
    patterns=DEFAULT_NAMING_PATTERNS,
)


_SBML_TO_BNGL_TRANSLATION = {
    "^": "",
    "'": "",
    "*": "m",
    " ": "_",
    "#": "sh",
    ":": "_",
    "\u03b1": "a",
    "\u03b2": "b",
    "\u03b3": "g",
    "\u03b4": "d",
    "\u03b5": "e",
    "\u03b6": "z",
    "\u03b7": "h",
    "\u03b8": "th",
    "\u03b9": "i",
    "\u03ba": "k",
    "\u03bb": "l",
    "\u03bc": "u",
    "\u03bd": "n",
    "\u03be": "x",
    "\u03bf": "o",
    "\u03c0": "pi",
    "\u03c1": "r",
    "\u03c2": "s",
    "\u03c3": "s",
    "\u03c4": "t",
    "\u03c5": "u",
    "\u03c6": "ph",
    "\u03c7": "ch",
    "\u03c8": "ps",
    "\u03c9": "o",
    "\u0391": "A",
    "\u0392": "B",
    "\u0393": "G",
    "\u0394": "D",
    "\u0395": "E",
    "+": "pl",
    "/": "_",
    "-": "_",
    ".": "_",
    "?": "unkn",
    ",": "_",
    "(": "",
    ")": "",
    "[": "",
    "]": "",
    ">": "_",
    "<": "_",
    "&": "and",
    "|": "or",
    "=": "eq",
    "%": "pct",
    "@": "at",
    "!": "",
    "~": "",
    "`": "",
    '"': "",
    "\\": "_",
}

# Keep this synchronized with the generated BNGL lexer.  Exact keyword
# collisions are lexical errors, even when the spelling is otherwise a valid
# identifier (for example, an SBML species named ``time``).  The C++ runtime
# also treats the legacy spelling ``t`` as the independent-time operand, so
# SBML model identifiers using that spelling must be renamed before emission.
BNGL_LEXER_KEYWORDS = frozenset(
    {
        "_e",
        "_pi",
        "exponentiale",
        "pi",
        "abs",
        "acos",
        "acosh",
        "actions",
        "addConcentration",
        "argfile",
        "Arrhenius",
        "asin",
        "asinh",
        "atan",
        "atanh",
        "atol",
        "atomize",
        "avg",
        "background",
        "bdf",
        "begin",
        "bifurcate",
        "binary_output",
        "blocks",
        "check_iso",
        "collapse",
        "compartments",
        "complex",
        "continue",
        "cos",
        "cosh",
        "Counter",
        "DeleteMolecules",
        "end",
        "energy",
        "equil",
        "evaluate_expressions",
        "exclude_products",
        "exclude_reactants",
        "execute",
        "exp",
        "false",
        "file",
        "format",
        "FunctionProduct",
        "functions",
        "generate_hybrid_model",
        "get_final_state",
        "gml",
        "groups",
        "Hill",
        "if",
        "include_model",
        "include_network",
        "include_products",
        "include_reactants",
        "ln",
        "log_scale",
        "log10",
        "log2",
        "max",
        "max_agg",
        "max_conv_fails",
        "max_err_test_fails",
        "max_iter",
        "max_num_steps",
        "max_sim_steps",
        "max_step",
        "max_stoich",
        "maxOrder",
        "method",
        "min",
        "MM",
        "model",
        "molecular",
        "molecule_types",
        "molecules",
        "MoveConnected",
        "mratio",
        "n_output_steps",
        "n_scan_pts",
        "netfile",
        "nf",
        "nocslf",
        "notf",
        "observables",
        "ode",
        "opts",
        "output_step_interval",
        "overwrite",
        "par_max",
        "par_min",
        "param",
        "parameter",
        "parameter_scan",
        "parameters",
        "patterns",
        "pla",
        "pla_config",
        "pla_output",
        "population",
        "prefix",
        "pretty_formatting",
        "print_CDAT",
        "print_end",
        "print_functions",
        "print_iter",
        "print_net",
        "print_on_stop",
        "priority",
        "quit",
        "reaction",
        "reaction_rules",
        "readFile",
        "reset_conc",
        "resetConcentrations",
        "resetParameters",
        "rint",
        "rtol",
        "rules",
        "safe",
        "sample_times",
        "Sat",
        "save_progress",
        "saveConcentrations",
        "saveParameters",
        "seed",
        "setConcentration",
        "setModelName",
        "setOption",
        "setParameter",
        "setVolume",
        "simulate",
        "simulate_nf",
        "simulate_ode",
        "simulate_pla",
        "simulate_psa",
        "simulate_rm",
        "sin",
        "sinh",
        "skip_actions",
        "sparse",
        "species",
        "sqrt",
        "ssa",
        "stats",
        "steady_state",
        "stiff",
        "stop_if",
        "substanceUnits",
        "suffix",
        "sum",
        "t",
        "t_end",
        "t_start",
        "tan",
        "tanh",
        "TextReaction",
        "TextSpecies",
        "TFUN",
        "time",
        "TotalRate",
        "true",
        "type",
        "types",
        "utl",
        "verbose",
        "version",
        "visualize",
        "writeFile",
        "writeLatex",
        "writeMDL",
        "writeMexfile",
        "writeMfile",
        "writeModel",
        "writeNetwork",
        "writeSBML",
        "writeSSC",
        "writeSSCcfg",
        "writeXML",
    }
)


def _native_cpp():
    import importlib.util
    import sys
    import sysconfig
    from pathlib import Path
    import bionetgen.model as _bng_model

    if _bng_model._cpp is None:
        search_dirs = [Path(__file__).resolve().parents[4] / "build" / "cpp"]
        for key in ("platlib", "purelib"):
            plat = sysconfig.get_path(key)
            if plat:
                search_dirs.append(Path(plat) / "bionetgen")
        for entry in sys.path:
            if entry:
                search_dirs.append(Path(entry) / "bionetgen")
        so_path = None
        for directory in search_dirs:
            if not directory.is_dir():
                continue
            for pattern in ("_bionetgen_cpp*.so", "_bionetgen_cpp*.pyd"):
                so_path = next(iter(directory.glob(pattern)), None)
                if so_path is not None:
                    break
            if so_path is not None:
                break
        if so_path is not None:
            mod_name = "bionetgen._bionetgen_cpp"
            spec = importlib.util.spec_from_file_location(mod_name, str(so_path))
            if spec is not None and spec.loader is not None:
                mod = importlib.util.module_from_spec(spec)
                sys.modules[mod_name] = mod
                spec.loader.exec_module(mod)
                _bng_model._cpp = mod
                pkg = sys.modules.get("bionetgen")
                if pkg is not None:
                    setattr(pkg, "_bionetgen_cpp", mod)
    return _bng_model._cpp


def standardize_name(value: str) -> str:
    """Return a BNGL-safe identifier, matching Playground normalization."""

    return _native_cpp().standardize_name(str(value or ""))


def _annotation_from_dict(raw: Any) -> AnnotationInfo:
    if isinstance(raw, AnnotationInfo):
        return raw
    qt = raw.get("qualifier_type", 0)
    return AnnotationInfo(
        qualifier_type=(
            int(qt)
            if isinstance(qt, (int, float)) or (isinstance(qt, str) and qt.isdigit())
            else qt
        ),
        biological_qualifier=raw.get("biological_qualifier"),
        model_qualifier=raw.get("model_qualifier"),
        resources=list(raw.get("resources") or []),
        qualifier=raw.get("qualifier"),
    )


def _coerce_spatial_dimensions(val: Any) -> Union[int, float]:
    fval = float(val)
    return int(fval) if fval.is_integer() else fval


def _compartment_from_dict(raw: Any) -> SBMLCompartment:
    if isinstance(raw, SBMLCompartment):
        return raw
    return SBMLCompartment(
        id=str(raw.get("id", "")),
        name=str(raw.get("name", "")),
        spatial_dimensions=_coerce_spatial_dimensions(raw.get("spatial_dimensions", 3)),
        size=float(raw.get("size", 1.0)),
        units=str(raw.get("units", "")),
        constant=bool(raw.get("constant", True)),
        outside=raw.get("outside"),
        compartment_type=raw.get("compartment_type"),
        is_type=bool(raw.get("is_type", False)),
        size_set=bool(raw.get("size_set", True)),
        metaid=raw.get("metaid"),
        sbo_term=raw.get("sbo_term"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _parameter_from_dict(raw: Any) -> SBMLParameter:
    if isinstance(raw, SBMLParameter):
        return raw
    return SBMLParameter(
        id=str(raw.get("id", "")),
        name=str(raw.get("name", "")),
        value=float(raw.get("value", 0.0)),
        units=str(raw.get("units", "")),
        constant=bool(raw.get("constant", True)),
        value_set=bool(raw.get("value_set", True)),
        scope=str(raw.get("scope", "global")),
        metaid=raw.get("metaid"),
        sbo_term=raw.get("sbo_term"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _species_ir_from_dict(raw: Any) -> SBMLSpecies:
    if isinstance(raw, SBMLSpecies):
        return raw
    return SBMLSpecies(
        id=str(raw.get("id", "")),
        name=str(raw.get("name", "")),
        compartment=str(raw.get("compartment", "")),
        initial_concentration=float(raw.get("initial_concentration", 0.0)),
        initial_amount=float(raw.get("initial_amount", 0.0)),
        substance_units=str(raw.get("substance_units", "")),
        has_only_substance_units=bool(raw.get("has_only_substance_units", False)),
        boundary_condition=bool(raw.get("boundary_condition", False)),
        constant=bool(raw.get("constant", False)),
        annotations=[_annotation_from_dict(a) for a in (raw.get("annotations") or [])],
        initial_amount_set=raw.get("initial_amount_set"),
        initial_concentration_set=raw.get("initial_concentration_set"),
        sbo_term=raw.get("sbo_term"),
        conversion_factor=raw.get("conversion_factor"),
        charge=raw.get("charge"),
        species_type=raw.get("species_type"),
        metaid=raw.get("metaid"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _species_ref_from_dict(raw: Any) -> SBMLSpeciesReference:
    if isinstance(raw, SBMLSpeciesReference):
        return raw
    maps = [
        (
            m
            if isinstance(m, SBMLMultiComponentMap)
            else SBMLMultiComponentMap(
                reactant=str(m.get("reactant", "")),
                reactant_component=str(m.get("reactant_component", "")),
                product_component=str(m.get("product_component", "")),
                id=m.get("id"),
                name=str(m.get("name", "")),
            )
        )
        for m in (raw.get("multi_component_maps") or [])
    ]
    return SBMLSpeciesReference(
        species=str(raw.get("species", "")),
        stoichiometry=float(raw.get("stoichiometry", 1.0)),
        constant=bool(raw.get("constant", True)),
        id=raw.get("id"),
        stoichiometry_set=bool(raw.get("stoichiometry_set", True)),
        variable_stoichiometry=bool(raw.get("variable_stoichiometry", False)),
        stoichiometry_math=str(raw.get("stoichiometry_math", "")),
        compartment_reference=raw.get("compartment_reference"),
        multi_component_maps=maps,
    )


def _reaction_from_dict(raw: Any) -> SBMLReaction:
    if isinstance(raw, SBMLReaction):
        return raw
    kl_raw = raw.get("kinetic_law")
    kl: Optional[SBMLKineticLaw] = None
    if kl_raw is not None:
        if isinstance(kl_raw, SBMLKineticLaw):
            kl = kl_raw
        else:
            kl = SBMLKineticLaw(
                math=str(kl_raw.get("math", "")),
                math_ml=str(kl_raw.get("math_ml", kl_raw.get("mathML", ""))),
                local_parameters=[
                    _parameter_from_dict(lp)
                    for lp in (
                        kl_raw.get("local_parameters", kl_raw.get("localParameters"))
                        or []
                    )
                ],
            )
    mods = [
        (
            m
            if isinstance(m, SBMLModifierSpeciesReference)
            else SBMLModifierSpeciesReference(
                species=str(
                    m.get("species", "")
                    if isinstance(m, Mapping)
                    else getattr(m, "species", m)
                )
            )
        )
        for m in (raw.get("modifiers") or [])
    ]
    return SBMLReaction(
        id=str(raw.get("id", "")),
        name=str(raw.get("name", "")),
        reversible=bool(raw.get("reversible", True)),
        fast=bool(raw.get("fast", False)),
        reactants=[_species_ref_from_dict(r) for r in (raw.get("reactants") or [])],
        products=[_species_ref_from_dict(p) for p in (raw.get("products") or [])],
        modifiers=mods,
        kinetic_law=kl,
        compartment=raw.get("compartment"),
        conversion_factor=raw.get("conversion_factor"),
        multi_intra_species=bool(raw.get("multi_intra_species", False)),
        metaid=raw.get("metaid"),
        sbo_term=raw.get("sbo_term"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _sbml_rule_from_dict(raw: Any) -> SBMLRule:
    if isinstance(raw, SBMLRule):
        return raw
    return SBMLRule(
        type=str(raw.get("type", "assignment")),
        variable=raw.get("variable"),
        math=str(raw.get("math", "")),
        math_from_empty_boolean=bool(raw.get("math_from_empty_boolean", False)),
        metaid=raw.get("metaid"),
        sbo_term=raw.get("sbo_term"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _function_def_from_dict(raw: Any) -> SBMLFunctionDefinition:
    if isinstance(raw, SBMLFunctionDefinition):
        return raw
    return SBMLFunctionDefinition(
        id=str(raw.get("id", "")),
        name=str(raw.get("name", "")),
        math=str(raw.get("math", "")),
        arguments=list(raw.get("arguments") or []),
        metaid=raw.get("metaid"),
        sbo_term=raw.get("sbo_term"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _event_from_dict(raw: Any) -> SBMLEvent:
    if isinstance(raw, SBMLEvent):
        return raw
    return SBMLEvent(
        id=str(raw.get("id", "")),
        name=str(raw.get("name", "")),
        trigger=str(raw.get("trigger", "")),
        delay=raw.get("delay"),
        use_values_from_trigger_time=bool(
            raw.get("use_values_from_trigger_time", True)
        ),
        assignments=[
            coerce_event_assignment(a) for a in (raw.get("assignments") or [])
        ],
        trigger_initial_value=raw.get("trigger_initial_value"),
        trigger_persistent=raw.get("trigger_persistent"),
        priority=raw.get("priority"),
        metaid=raw.get("metaid"),
        sbo_term=raw.get("sbo_term"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _initial_assignment_from_dict(raw: Any) -> SBMLInitialAssignment:
    if isinstance(raw, SBMLInitialAssignment):
        return raw
    return SBMLInitialAssignment(
        symbol=str(raw.get("symbol", "")),
        math=str(raw.get("math", "")),
        metaid=raw.get("metaid"),
        sbo_term=raw.get("sbo_term"),
        notes_xml=str(raw.get("notes_xml", "")),
        annotation_xml=str(raw.get("annotation_xml", "")),
    )


def _sync_compartment(existing: Optional[SBMLCompartment], raw: Any) -> SBMLCompartment:
    if isinstance(raw, SBMLCompartment):
        return raw
    if existing is None:
        return _compartment_from_dict(raw)
    existing.id = str(raw.get("id", getattr(existing, "id", "")))
    existing.name = str(raw.get("name", getattr(existing, "name", "")))
    existing.spatial_dimensions = _coerce_spatial_dimensions(
        raw.get("spatial_dimensions", getattr(existing, "spatial_dimensions", 3))
    )
    existing.size = float(raw.get("size", getattr(existing, "size", 1.0)))
    existing.units = str(raw.get("units", getattr(existing, "units", "")))
    existing.constant = bool(raw.get("constant", getattr(existing, "constant", True)))
    existing.outside = raw.get("outside")
    existing.compartment_type = raw.get("compartment_type")
    existing.is_type = bool(raw.get("is_type", getattr(existing, "is_type", False)))
    existing.size_set = bool(raw.get("size_set", getattr(existing, "size_set", False)))
    existing.metaid = raw.get("metaid")
    existing.sbo_term = raw.get("sbo_term")
    existing.notes_xml = str(raw.get("notes_xml", getattr(existing, "notes_xml", "")))
    existing.annotation_xml = str(
        raw.get("annotation_xml", getattr(existing, "annotation_xml", ""))
    )
    return existing


def _sync_parameter(existing: Optional[SBMLParameter], raw: Any) -> SBMLParameter:
    if isinstance(raw, SBMLParameter):
        return raw
    if existing is None:
        return _parameter_from_dict(raw)
    existing.id = str(raw.get("id", getattr(existing, "id", "")))
    existing.name = str(raw.get("name", getattr(existing, "name", "")))
    existing.value = float(raw.get("value", getattr(existing, "value", 0.0)))
    existing.units = str(raw.get("units", getattr(existing, "units", "")))
    existing.constant = bool(raw.get("constant", getattr(existing, "constant", True)))
    existing.value_set = bool(
        raw.get("value_set", getattr(existing, "value_set", False))
    )
    existing.scope = str(raw.get("scope", getattr(existing, "scope", "global")))
    existing.metaid = raw.get("metaid")
    existing.sbo_term = raw.get("sbo_term")
    existing.notes_xml = str(raw.get("notes_xml", getattr(existing, "notes_xml", "")))
    existing.annotation_xml = str(
        raw.get("annotation_xml", getattr(existing, "annotation_xml", ""))
    )
    return existing


def _sync_species_ir(existing: Optional[SBMLSpecies], raw: Any) -> SBMLSpecies:
    if isinstance(raw, SBMLSpecies):
        return raw
    if existing is None:
        return _species_ir_from_dict(raw)
    existing.id = str(raw.get("id", getattr(existing, "id", "")))
    existing.name = str(raw.get("name", getattr(existing, "name", "")))
    existing.compartment = str(
        raw.get("compartment", getattr(existing, "compartment", ""))
    )
    existing.initial_concentration = float(
        raw.get(
            "initial_concentration", getattr(existing, "initial_concentration", 0.0)
        )
    )
    existing.initial_amount = float(
        raw.get("initial_amount", getattr(existing, "initial_amount", 0.0))
    )
    existing.substance_units = str(
        raw.get("substance_units", getattr(existing, "substance_units", ""))
    )
    existing.has_only_substance_units = bool(
        raw.get(
            "has_only_substance_units",
            getattr(existing, "has_only_substance_units", False),
        )
    )
    existing.boundary_condition = bool(
        raw.get("boundary_condition", getattr(existing, "boundary_condition", False))
    )
    existing.constant = bool(raw.get("constant", getattr(existing, "constant", False)))
    existing.annotations = [
        _annotation_from_dict(a) for a in (raw.get("annotations") or [])
    ]
    existing.initial_amount_set = raw.get("initial_amount_set")
    existing.initial_concentration_set = raw.get("initial_concentration_set")
    existing.sbo_term = raw.get("sbo_term")
    existing.conversion_factor = raw.get("conversion_factor")
    existing.charge = raw.get("charge")
    existing.species_type = raw.get("species_type")
    existing.metaid = raw.get("metaid")
    existing.notes_xml = str(raw.get("notes_xml", getattr(existing, "notes_xml", "")))
    existing.annotation_xml = str(
        raw.get("annotation_xml", getattr(existing, "annotation_xml", ""))
    )
    return existing


def _sync_reaction(existing: Optional[SBMLReaction], raw: Any) -> SBMLReaction:
    if isinstance(raw, SBMLReaction):
        return raw
    if existing is None:
        return _reaction_from_dict(raw)
    existing.id = str(raw.get("id", getattr(existing, "id", "")))
    existing.name = str(raw.get("name", getattr(existing, "name", "")))
    existing.reversible = bool(
        raw.get("reversible", getattr(existing, "reversible", False))
    )
    existing.fast = bool(raw.get("fast", getattr(existing, "fast", False)))
    existing.reactants = [
        _species_ref_from_dict(r) for r in (raw.get("reactants") or [])
    ]
    existing.products = [_species_ref_from_dict(p) for p in (raw.get("products") or [])]
    existing.modifiers = [
        (
            m
            if isinstance(m, SBMLModifierSpeciesReference)
            else SBMLModifierSpeciesReference(
                species=str(
                    m.get("species", "")
                    if isinstance(m, Mapping)
                    else getattr(m, "species", m)
                )
            )
        )
        for m in (raw.get("modifiers") or [])
    ]
    kl_raw = raw.get("kinetic_law")
    existing_kl = getattr(existing, "kinetic_law", None)
    if kl_raw is None:
        existing.kinetic_law = None
    elif existing_kl is not None and isinstance(kl_raw, Mapping):
        existing_lps = list(getattr(existing_kl, "local_parameters", []) or [])
        lp_by_id = {lp.id: lp for lp in existing_lps if hasattr(lp, "id")}
        new_lps = [
            (
                _sync_parameter(lp_by_id.get(str(lp.get("id", ""))), lp)
                if isinstance(lp, Mapping)
                else lp
            )
            for lp in (
                kl_raw.get("local_parameters", kl_raw.get("localParameters")) or []
            )
        ]
        new_math = str(kl_raw.get("math", ""))
        new_math_ml = str(kl_raw.get("math_ml", kl_raw.get("mathML", "")))
        if isinstance(existing_kl, SBMLKineticLaw):
            existing_kl.math = new_math
            existing_kl.math_ml = new_math_ml
            existing_kl.local_parameters = new_lps
            existing_kl["math"] = new_math
            existing_kl["mathML"] = new_math_ml
            existing_kl["localParameters"] = new_lps
        elif isinstance(existing_kl, dict):
            existing_kl["math"] = new_math
            existing_kl["mathML"] = new_math_ml
            existing_kl["localParameters"] = new_lps
        else:
            existing_kl.math = new_math
    else:
        existing.kinetic_law = _reaction_from_dict({"kinetic_law": kl_raw}).kinetic_law
    existing.compartment = raw.get("compartment")
    existing.conversion_factor = raw.get("conversion_factor")
    existing.multi_intra_species = bool(
        raw.get("multi_intra_species", getattr(existing, "multi_intra_species", False))
    )
    existing.metaid = raw.get("metaid")
    existing.sbo_term = raw.get("sbo_term")
    existing.notes_xml = str(raw.get("notes_xml", getattr(existing, "notes_xml", "")))
    existing.annotation_xml = str(
        raw.get("annotation_xml", getattr(existing, "annotation_xml", ""))
    )
    return existing


def _model_from_dict(raw: Any) -> SBMLModel:
    if isinstance(raw, SBMLModel):
        return raw
    model = SBMLModel(id=str(raw.get("id", "")), name=str(raw.get("name", "")))
    _sync_model_from_dict(model, raw)
    return model


def _sync_model_from_dict(model: SBMLModel, raw: Any) -> SBMLModel:
    if raw is model:
        return model
    if isinstance(raw, SBMLModel):
        for field_name in model.__dataclass_fields__:
            setattr(model, field_name, getattr(raw, field_name))
        if hasattr(raw, "event_affine_source_trajectory"):
            setattr(
                model,
                "event_affine_source_trajectory",
                dict(getattr(raw, "event_affine_source_trajectory")),
            )
        return model
    model.id = str(raw.get("id", ""))
    model.name = str(raw.get("name", ""))
    prev_comps = dict(model.compartments or {})
    model.compartments = OrderedDict(
        (str(k), _sync_compartment(prev_comps.get(str(k)), v))
        for k, v in (raw.get("compartments") or {}).items()
    )
    prev_species = dict(model.species or {})
    model.species = OrderedDict(
        (str(k), _sync_species_ir(prev_species.get(str(k)), v))
        for k, v in (raw.get("species") or {}).items()
    )
    prev_params = dict(model.parameters or {})
    model.parameters = OrderedDict(
        (str(k), _sync_parameter(prev_params.get(str(k)), v))
        for k, v in (raw.get("parameters") or {}).items()
    )
    prev_rxns = dict(model.reactions or {})
    model.reactions = OrderedDict(
        (str(k), _sync_reaction(prev_rxns.get(str(k)), v))
        for k, v in (raw.get("reactions") or {}).items()
    )
    model.rules = [_sbml_rule_from_dict(r) for r in (raw.get("rules") or [])]
    model.function_definitions = {
        str(k): _function_def_from_dict(v)
        for k, v in (raw.get("function_definitions") or {}).items()
    }
    model.events = [_event_from_dict(ev) for ev in (raw.get("events") or [])]
    model.initial_assignments = [
        _initial_assignment_from_dict(ia)
        for ia in (raw.get("initial_assignments") or [])
    ]
    model.species_by_compartment = {
        str(k): list(v) for k, v in (raw.get("species_by_compartment") or {}).items()
    }
    model.unit_definitions = {
        str(k): list(v) for k, v in (raw.get("unit_definitions") or {}).items()
    }
    model.level = raw.get("level")
    model.version = raw.get("version")
    model.substance_units = str(raw.get("substance_units", ""))
    model.time_units = str(raw.get("time_units", ""))
    model.volume_units = str(raw.get("volume_units", ""))
    model.area_units = str(raw.get("area_units", ""))
    model.length_units = str(raw.get("length_units", ""))
    model.extent_units = str(raw.get("extent_units", ""))
    model.conversion_factor = raw.get("conversion_factor")
    model.constraint_count = int(raw.get("constraint_count", 0))
    model.metaid = raw.get("metaid")
    model.sbo_term = raw.get("sbo_term")
    model.notes_xml = str(raw.get("notes_xml", ""))
    model.annotation_xml = str(raw.get("annotation_xml", ""))
    model.source_metadata_payload = str(raw.get("source_metadata_payload", ""))
    model.package_metadata = dict(raw.get("package_metadata") or {})
    model.declared_packages = {
        str(k): str(v) for k, v in (raw.get("declared_packages") or {}).items()
    }
    model.package_required = {
        str(k): bool(v) for k, v in (raw.get("package_required") or {}).items()
    }
    model.package_counts = {
        str(k): int(v) for k, v in (raw.get("package_counts") or {}).items()
    }
    model.multi_molecule_types = list(raw.get("multi_molecule_types") or [])
    model.multi_complex_patterns = list(raw.get("multi_complex_patterns") or [])
    model.multi_seed_patterns = list(raw.get("multi_seed_patterns") or [])
    model.multi_species_patterns = {
        str(k): str(v) for k, v in (raw.get("multi_species_patterns") or {}).items()
    }
    model.multi_species_pattern_variants = {
        str(k): list(v)
        for k, v in (raw.get("multi_species_pattern_variants") or {}).items()
    }
    model.multi_species_component_positions = {
        str(k): [tuple(p) for p in v]
        for k, v in (raw.get("multi_species_component_positions") or {}).items()
    }
    model.multi_species_variant_component_positions = {
        str(k): [[tuple(p) for p in inner] for inner in v]
        for k, v in (raw.get("multi_species_variant_component_positions") or {}).items()
    }
    model.multi_species_explicit_binding_positions = {
        str(k): [tuple(p) for p in v]
        for k, v in (raw.get("multi_species_explicit_binding_positions") or {}).items()
    }
    model.multi_species_allowed_feature_states = {
        str(k): {tuple(ik): set(iv) for ik, iv in v.items()}
        for k, v in (raw.get("multi_species_allowed_feature_states") or {}).items()
    }
    model.multi_abstract_species_ids = set(raw.get("multi_abstract_species_ids") or [])
    model.multi_type_patterns = {
        str(k): str(v) for k, v in (raw.get("multi_type_patterns") or {}).items()
    }
    model.multi_component_aliases = dict(raw.get("multi_component_aliases") or {})
    model.multi_reaction_mappings = dict(raw.get("multi_reaction_mappings") or {})
    model.multi_compartment_references = {
        str(k): dict(v)
        for k, v in (raw.get("multi_compartment_references") or {}).items()
    }
    model.multi_binding_site_placements = {
        str(k): dict(v)
        for k, v in (raw.get("multi_binding_site_placements") or {}).items()
    }
    model.multi_numeric_values = {
        str(k): str(v) for k, v in (raw.get("multi_numeric_values") or {}).items()
    }
    model.multi_species_ref_observables = {
        tuple(k): tuple(v)
        for k, v in (raw.get("multi_species_ref_observables") or {}).items()
    }
    model.multi_feature_count_specs = {
        tuple(k): dict(v)
        for k, v in (raw.get("multi_feature_count_specs") or {}).items()
    }
    model.multi_anchor_links = {
        str(k): list(v) for k, v in (raw.get("multi_anchor_links") or {}).items()
    }
    model.multi_executable = bool(raw.get("multi_executable", False))
    model.reaction_rate_functions = {
        str(k): str(v) for k, v in (raw.get("reaction_rate_functions") or {}).items()
    }
    model.import_warnings = [
        coerce_import_warning(w) for w in (raw.get("import_warnings") or [])
    ]
    traj = raw.get("event_affine_source_trajectory") or {}
    if traj or hasattr(model, "event_affine_source_trajectory"):
        setattr(
            model,
            "event_affine_source_trajectory",
            {str(k): tuple(v) for k, v in traj.items()},
        )
    return model


def _inference_from_dict(raw: Any) -> Optional[StructuralInference]:
    if raw is None or isinstance(raw, StructuralInference):
        return raw
    return StructuralInference(
        species_id=str(raw.get("species_id", "")),
        name=str(raw.get("name", "")),
        molecules=list(raw.get("molecules") or []),
        sites=list(raw.get("sites") or []),
        bonds=[tuple(b) for b in (raw.get("bonds") or [])],
        states={str(k): str(v) for k, v in (raw.get("states") or {}).items()},
        confidence=str(raw.get("confidence", "elemental")),
        reason=str(raw.get("reason", "")),
        alternatives=list(raw.get("alternatives") or []),
        is_elemental=bool(raw.get("is_elemental", True)),
    )


def _sct_from_dict(raw: Any) -> SpeciesCompositionTable:
    if isinstance(raw, SpeciesCompositionTable):
        return raw
    sct = SpeciesCompositionTable()
    _sync_sct_from_dict(sct, raw)
    return sct


def _sync_sct_from_dict(
    sct: SpeciesCompositionTable, raw: Any
) -> SpeciesCompositionTable:
    if raw is sct:
        return sct
    if isinstance(raw, SpeciesCompositionTable):
        sct.entries = raw.entries
        sct.dependencies = raw.dependencies
        sct.reverse_dependencies = raw.reverse_dependencies
        sct.sorted_species = raw.sorted_species
        sct.weights = raw.weights
        sct.inferences = raw.inferences
        return sct
    from .structures import _species_from_dict

    entries: Dict[str, SCTEntry] = {}
    for k, ed in (raw.get("entries") or {}).items():
        if isinstance(ed, SCTEntry):
            entries[str(k)] = ed
        else:
            entries[str(k)] = SCTEntry(
                structure=_species_from_dict(ed.get("structure")),
                components=list(ed.get("components") or []),
                sbml_id=str(ed.get("sbml_id", k)),
                is_elemental=bool(ed.get("is_elemental", True)),
                modifications={
                    str(mk): str(mv)
                    for mk, mv in (ed.get("modifications") or {}).items()
                },
                weight=int(ed.get("weight", 0)),
                bonds=[tuple(b) for b in (ed.get("bonds") or [])],
                inference=_inference_from_dict(ed.get("inference")),
            )
    sct.entries = entries
    sct.dependencies = {
        str(k): set(v) for k, v in (raw.get("dependencies") or {}).items()
    }
    sct.reverse_dependencies = {
        str(k): set(v) for k, v in (raw.get("reverse_dependencies") or {}).items()
    }
    sct.sorted_species = list(raw.get("sorted_species") or [])
    sct.weights = [(str(p[0]), int(p[1])) for p in (raw.get("weights") or [])]
    sct.inferences = {
        str(k): inf
        for k, v in (raw.get("inferences") or {}).items()
        if (inf := _inference_from_dict(v)) is not None
    }
    return sct


def is_ghost_empty_set(
    species_id: Optional[str], model: Optional[SBMLModel] = None
) -> bool:
    """Return True only for an empty or undeclared synthetic ``EmptySet`` placeholder.

    A real SBML ``<species id="EmptySet">`` declared in ``model.species`` is a
    valid species and must never be dropped from reactions or stoichiometry.
    """

    if not species_id:
        return True
    if species_id != "EmptySet":
        return False
    if model is not None and species_id in model.species:
        return False
    return True


def get_kinetic_math(kinetic_law: Any) -> str:
    if kinetic_law is None:
        return ""
    if isinstance(kinetic_law, Mapping):
        return str(kinetic_law.get("math", ""))
    return str(getattr(kinetic_law, "math", ""))


__all__ = [
    "AnnotationInfo",
    "AtomizerResult",
    "BNGL_LEXER_KEYWORDS",
    "NamingConventions",
    "ReactionPattern",
    "SBMLEvent",
    "SBMLEventAssignment",
    "SBMLCompartment",
    "SBMLFunctionDefinition",
    "SBMLInitialAssignment",
    "SBMLImportWarning",
    "SBMLKineticLaw",
    "SBMLModel",
    "SBMLModifierSpeciesReference",
    "SBMLMultiComponentMap",
    "SBMLParameter",
    "SBMLReaction",
    "SBMLRule",
    "SBMLSpecies",
    "SBMLSpeciesReference",
    "SCTEntry",
    "SeedSpeciesEntry",
    "SpeciesCompositionTable",
    "StructuralInference",
    "DEFAULT_NAMING_CONVENTIONS",
    "DEFAULT_NAMING_PATTERNS",
    "get_kinetic_math",
    "is_ghost_empty_set",
    "standardize_name",
]
