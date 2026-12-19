"""MIRIAM biological annotation suggestions, RDF/XML rendering, and UniProt resolution.

Ported from RuleWorld/bngplayground's ``services/bngl/MIRIAMAnnotation.ts`` so
BNG3 serves as the sole engine and MCP source of truth for offline biological
annotation lookup, GO modification-site inference, Reactome pathway tagging,
and optional online UniProt REST enrichment.
"""

from __future__ import annotations

import json
import re
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence
from urllib.parse import quote
from urllib.request import Request, urlopen
from xml.sax import saxutils

MIRIAMAnnotation = Dict[str, Any]
IdentifierResolver = Callable[[str, Optional[str]], Optional[List[MIRIAMAnnotation]]]

_VALID_QUALIFIER_TYPES = {"bqbiol", "bqmodel"}
_VALID_QUALIFIER_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")

# Built-in offline dictionary covering canonical signaling molecules across
# EGF/ERBB, RAS-MAPK, PI3K-AKT, JAK-STAT, NF-kB, Apoptosis, p53/Cell Cycle,
# Wnt, TGF-beta/SMAD, Notch, Calcium/CaM, adaptors, and small molecules (CHEBI).
UNIPROT_DB: Dict[str, List[str]] = {
    # EGF/ERBB signaling
    "EGF": ["P01133"],
    "EGFR": ["P00533"],
    "ERBB2": ["P04626"],
    "HER2": ["P04626"],
    "ERBB3": ["P21860"],
    "HER3": ["P21860"],
    "ERBB4": ["Q15303"],
    "HER4": ["Q15303"],
    # RAS-MAPK cascade
    "GRB2": ["P62993"],
    "SOS": ["Q07889"],
    "SOS1": ["Q07889"],
    "SOS2": ["Q9BXP5"],
    "SHC": ["P29353"],
    "SHC1": ["P29353"],
    "GAB1": ["Q13480"],
    "HRAS": ["P01112"],
    "KRAS": ["P01116"],
    "NRAS": ["P01111"],
    "RAS": ["P01112"],
    "RAF": ["P04049"],
    "BRAF": ["P15056"],
    "CRAF": ["P04049"],
    "RAF1": ["P04049"],
    "MEK": ["Q02750"],
    "MEK1": ["Q02750"],
    "MEK2": ["P36507"],
    "MAP2K1": ["Q02750"],
    "MAP2K2": ["P36507"],
    "ERK": ["P27361"],
    "ERK1": ["P27361"],
    "ERK2": ["P28482"],
    "MAPK1": ["P28482"],
    "MAPK3": ["P27361"],
    "RSK": ["Q15418"],
    "RSK1": ["Q15418"],
    "RSK2": ["P51812"],
    # PI3K-AKT pathway
    "PI3K": ["P42336"],
    "PIK3CA": ["P42336"],
    "PIP2": ["CHEBI:18348"],
    "PIP3": ["CHEBI:59517"],
    "AKT": ["P31749"],
    "AKT1": ["P31749"],
    "AKT2": ["P31751"],
    "PTEN": ["P60484"],
    "PDK1": ["O15530"],
    "MTOR": ["P42345"],
    "mTOR": ["P42345"],
    "TSC1": ["Q92574"],
    "TSC2": ["P49815"],
    "S6K": ["P23443"],
    "RPS6KB1": ["P23443"],
    # JAK-STAT pathway
    "JAK": ["P23458"],
    "JAK1": ["P23458"],
    "JAK2": ["O60674"],
    "TYK2": ["P29597"],
    "STAT1": ["P42224"],
    "STAT2": ["P52630"],
    "STAT3": ["P40763"],
    "STAT4": ["Q14765"],
    "STAT5": ["P42229"],
    "STAT5A": ["P42229"],
    "STAT5B": ["P51692"],
    "STAT6": ["P42226"],
    "SOCS1": ["O15524"],
    "SOCS3": ["O14543"],
    # NF-kB signaling
    "NFkB": ["Q04206"],
    "RELA": ["Q04206"],
    "NFKB1": ["P19838"],
    "IkB": ["P25963"],
    "NFKBIA": ["P25963"],
    "IKK": ["O15111"],
    "IKBKB": ["O14920"],
    "IKBKG": ["Q9Y6K9"],
    "TNF": ["P01375"],
    "TNFR1": ["P19438"],
    # Apoptosis
    "BCL2": ["P10415"],
    "BCLXL": ["Q07817"],
    "BCL2L1": ["Q07817"],
    "BAX": ["Q07812"],
    "BAK": ["Q16611"],
    "BID": ["P55957"],
    "tBID": ["P55957"],
    "BAD": ["Q92934"],
    "BIM": ["O43521"],
    "BCL2L11": ["O43521"],
    "NOXA": ["Q13794"],
    "PMAIP1": ["Q13794"],
    "PUMA": ["Q9BXH1"],
    "BBC3": ["Q9BXH1"],
    "Casp3": ["P42574"],
    "CASP3": ["P42574"],
    "Casp6": ["P55212"],
    "CASP6": ["P55212"],
    "Casp7": ["P55210"],
    "CASP7": ["P55210"],
    "Casp8": ["Q14790"],
    "CASP8": ["Q14790"],
    "Casp9": ["P55211"],
    "CASP9": ["P55211"],
    "CytC": ["P99999"],
    "CYCS": ["P99999"],
    "Apaf1": ["O14727"],
    "APAF1": ["O14727"],
    "XIAP": ["P98170"],
    "Smac": ["Q9NR28"],
    "DIABLO": ["Q9NR28"],
    "FADD": ["Q13158"],
    "TRADD": ["Q15628"],
    "FLIP": ["O15519"],
    "CFLAR": ["O15519"],
    # Tumor suppressors / Cell cycle
    "p53": ["P04637"],
    "TP53": ["P04637"],
    "MDM2": ["Q00987"],
    "p21": ["P38936"],
    "CDKN1A": ["P38936"],
    "RB": ["P06400"],
    "RB1": ["P06400"],
    "CDK2": ["P24941"],
    "CDK4": ["P11802"],
    "CDK6": ["Q00534"],
    "CycD": ["P24385"],
    "CCND1": ["P24385"],
    "CycE": ["P24864"],
    "CCNE1": ["P24864"],
    "CycA": ["P20248"],
    "CCNA2": ["P20248"],
    # Wnt signaling
    "WNT": ["P04628"],
    "WNT3A": ["P56704"],
    "FZD": ["Q9UP38"],
    "DVL": ["O14640"],
    "DVL1": ["O14640"],
    "AXIN": ["O15169"],
    "AXIN1": ["O15169"],
    "APC": ["P25054"],
    "GSK3": ["P49841"],
    "GSK3B": ["P49841"],
    "CTNNB1": ["P35222"],
    "BetaCatenin": ["P35222"],
    # TGF-beta / SMAD
    "TGFB": ["P01137"],
    "TGFB1": ["P01137"],
    "TGFBR1": ["P36897"],
    "TGFBR2": ["P37173"],
    "SMAD2": ["Q15796"],
    "SMAD3": ["P84022"],
    "SMAD4": ["Q13315"],
    "SMAD7": ["O15105"],
    # Notch signaling
    "NOTCH1": ["P46531"],
    "NOTCH2": ["Q04721"],
    "DLL1": ["O00548"],
    "JAG1": ["P78504"],
    "NICD": ["P46531"],
    "RBPJ": ["Q06330"],
    "HES1": ["Q14469"],
    # Calcium / CaM pathway
    "CaM": ["P62158"],
    "CALM1": ["P62158"],
    "CaMKII": ["Q9UQM7"],
    "CAMK2A": ["Q9UQM7"],
    "CaN": ["Q08209"],
    "PPP3CA": ["Q08209"],
    "NFAT": ["O95644"],
    "NFATC1": ["O95644"],
    # Common scaffolds / adaptors
    "SHP2": ["Q06124"],
    "PTPN11": ["Q06124"],
    "CBL": ["P22681"],
    "CRK": ["P46108"],
    "NCK": ["P16333"],
    "NCK1": ["P16333"],
    "PLCg": ["P19174"],
    "PLCG1": ["P19174"],
    "PKC": ["P17252"],
    "PRKCA": ["P17252"],
    # Small molecules (CHEBI)
    "ATP": ["CHEBI:15422"],
    "ADP": ["CHEBI:16761"],
    "GTP": ["CHEBI:15996"],
    "GDP": ["CHEBI:17552"],
    "cAMP": ["CHEBI:17489"],
    "Ca": ["CHEBI:29108"],
    "IP3": ["CHEBI:16595"],
    "DAG": ["CHEBI:18035"],
}

PROCESS_GO: Dict[str, str] = {
    "phosphorylation": "GO:0006468",
    "dephosphorylation": "GO:0006470",
    "ubiquitination": "GO:0016567",
    "apoptosis": "GO:0006915",
    "transcription": "GO:0006351",
    "translation": "GO:0006412",
    "endocytosis": "GO:0006897",
    "exocytosis": "GO:0006887",
}

REACTOME_PATHWAYS: Dict[str, str] = {
    "EGFR": "R-HSA-177929",
    "RAS": "R-HSA-5683057",
    "PI3K": "R-HSA-109704",
    "AKT": "R-HSA-109704",
    "MAPK": "R-HSA-5684996",
    "WNT": "R-HSA-195721",
    "NOTCH1": "R-HSA-157118",
    "TGFB": "R-HSA-170834",
    "TNF": "R-HSA-75893",
    "p53": "R-HSA-3700989",
    "BCL2": "R-HSA-109606",
}

_UNIPROT_UPPER_INDEX: Dict[str, List[str]] = {
    k.upper(): v for k, v in UNIPROT_DB.items()
}
_REACTOME_UPPER_INDEX: Dict[str, str] = {
    k.upper(): v for k, v in REACTOME_PATHWAYS.items()
}


def _escape_xml_attr(value: str) -> str:
    return saxutils.escape(value, {'"': "&quot;", "'": "&apos;"})


def _lookup_identifiers(name: str) -> List[str]:
    if name in UNIPROT_DB:
        return list(UNIPROT_DB[name])
    return list(_UNIPROT_UPPER_INDEX.get(name.upper(), []))


def _lookup_pathway(name: str) -> Optional[str]:
    if name in REACTOME_PATHWAYS:
        return REACTOME_PATHWAYS[name]
    return _REACTOME_UPPER_INDEX.get(name.upper())


def _normalize_component_strings(components: Optional[Iterable[Any]]) -> List[str]:
    """Normalize BNGL component descriptors (strings, dicts, or C++ ComponentType) into strings."""
    if not components:
        return []
    out: List[str] = []
    for comp in components:
        if isinstance(comp, str):
            out.append(comp)
        elif isinstance(comp, Mapping):
            name = str(comp.get("name") or "")
            states = comp.get("allowed_states") or comp.get("states") or []
            out.append("~".join([name, *(str(s) for s in states)]) if states else name)
        elif hasattr(comp, "name"):
            name = str(comp.name)
            states = list(getattr(comp, "allowed_states", []) or [])
            out.append("~".join([name, *(str(s) for s in states)]) if states else name)
    return out


def infer_go_annotations(components: Optional[Iterable[Any]]) -> List[str]:
    """Infer GO biological process IDs from BNGL modification site patterns."""
    go_terms: List[str] = []
    for comp in _normalize_component_strings(components):
        if re.search(r"[YST]", comp) and (
            "~U~P" in comp or "~u~p" in comp or "~0~P" in comp
        ):
            term = PROCESS_GO["phosphorylation"]
            if term not in go_terms:
                go_terms.append(term)
        if re.search(r"ub", comp, re.IGNORECASE) and (
            "~0~1" in comp or "~0~Ub" in comp
        ):
            term = PROCESS_GO["ubiquitination"]
            if term not in go_terms:
                go_terms.append(term)
    return go_terms


def generate_miriam_block(
    element_id: str,
    annotations: Sequence[Mapping[str, Any]],
) -> str:
    """Generate a MIRIAM-compliant RDF/XML ``<annotation>`` block for an SBML element."""
    if not annotations:
        return ""

    blocks: List[str] = []
    for ann in annotations:
        qtype = str(ann.get("qualifierType") or "bqbiol")
        qualifier = str(ann.get("qualifier") or "is")
        if qtype not in _VALID_QUALIFIER_TYPES:
            raise ValueError(f"Unsupported MIRIAM qualifierType '{qtype}'")
        if not _VALID_QUALIFIER_RE.match(qualifier):
            raise ValueError(f"Invalid MIRIAM qualifier '{qualifier}'")
        resources = [str(r) for r in (ann.get("resources") or []) if str(r)]
        if not resources:
            continue
        res_xml = "\n".join(
            f'              <rdf:li rdf:resource="{_escape_xml_attr(r)}"/>'
            for r in resources
        )
        blocks.append(
            f"        <{qtype}:{qualifier}>\n"
            f"          <rdf:Bag>\n"
            f"{res_xml}\n"
            f"          </rdf:Bag>\n"
            f"        </{qtype}:{qualifier}>"
        )

    if not blocks:
        return ""

    joined = "\n".join(blocks)
    return (
        "    <annotation>\n"
        '      <rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"\n'
        '               xmlns:bqbiol="http://biomodels.net/biology-qualifiers/"\n'
        '               xmlns:bqmodel="http://biomodels.net/model-qualifiers/">\n'
        f'        <rdf:Description rdf:about="#{_escape_xml_attr(element_id)}">\n'
        f"{joined}\n"
        "        </rdf:Description>\n"
        "      </rdf:RDF>\n"
        "    </annotation>"
    )


def suggest_miriam_annotations(
    molecule_name: str,
    components: Optional[Iterable[Any]] = None,
) -> List[MIRIAMAnnotation]:
    """Suggest MIRIAM annotations from the built-in offline signaling dictionary."""
    annotations: List[MIRIAMAnnotation] = []
    base_name = str(molecule_name).split("(", 1)[0].strip()
    if not base_name:
        return annotations

    # 1. UniProt / CHEBI lookup
    accessions = _lookup_identifiers(base_name)
    if accessions:
        uniprot_res = [
            f"https://identifiers.org/uniprot:{a}"
            for a in accessions
            if not a.startswith("CHEBI:")
        ]
        chebi_res = [
            f"https://identifiers.org/chebi/{a}"
            for a in accessions
            if a.startswith("CHEBI:")
        ]
        if uniprot_res:
            annotations.append(
                {
                    "qualifierType": "bqbiol",
                    "qualifier": "is",
                    "resources": uniprot_res,
                }
            )
        if chebi_res:
            annotations.append(
                {
                    "qualifierType": "bqbiol",
                    "qualifier": "is",
                    "resources": chebi_res,
                }
            )

    # 2. Reactome pathway
    pathway = _lookup_pathway(base_name)
    if pathway:
        annotations.append(
            {
                "qualifierType": "bqbiol",
                "qualifier": "isPartOf",
                "resources": [f"https://identifiers.org/reactome:{pathway}"],
            }
        )

    # 3. GO term inference from modification site patterns
    if components is not None:
        go_terms = infer_go_annotations(components)
        if go_terms:
            annotations.append(
                {
                    "qualifierType": "bqbiol",
                    "qualifier": "isVersionOf",
                    "resources": [f"https://identifiers.org/go/{g}" for g in go_terms],
                }
            )

    return annotations


def _default_uniprot_http_get(url: str, timeout: float = 10.0) -> str:
    req = Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "bionetgen-mcp/3.0",
        },
    )
    with urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def create_uniprot_resolver(
    http_get_fn: Optional[Callable[[str, float], str]] = None,
    timeout: float = 10.0,
) -> IdentifierResolver:
    """Create a UniProt REST API resolver (rest.uniprot.org/uniprotkb/search)."""
    getter = http_get_fn or _default_uniprot_http_get

    def _resolve(
        name: str, organism: Optional[str] = None
    ) -> Optional[List[MIRIAMAnnotation]]:
        base_name = str(name).split("(", 1)[0].strip()
        if not base_name:
            return None
        org_filter = (
            f"+AND+organism_name:{quote(organism, safe='')}"
            if organism
            else "+AND+organism_id:9606"
        )
        url = (
            "https://rest.uniprot.org/uniprotkb/search"
            f"?query=gene_exact:{quote(base_name, safe='')}{org_filter}"
            "&format=json&fields=accession,gene_names,organism_name&size=3"
        )
        raw_text = getter(url, timeout)
        data = json.loads(raw_text)
        if not isinstance(data, dict):
            return None
        results = data.get("results")
        if not isinstance(results, list) or not results:
            return None
        accessions: List[str] = []
        for item in results:
            if not isinstance(item, dict):
                return None
            acc = item.get("primaryAccession")
            if not isinstance(acc, str) or not acc:
                return None
            accessions.append(acc)
        return [
            {
                "qualifierType": "bqbiol",
                "qualifier": "is",
                "resources": [
                    f"https://identifiers.org/uniprot:{acc}" for acc in accessions
                ],
            }
        ]

    return _resolve


def resolve_annotations(
    molecule_names: Sequence[str],
    resolver: Optional[IdentifierResolver] = None,
    organism: Optional[str] = None,
    molecule_components: Optional[Mapping[str, Iterable[Any]]] = None,
) -> Dict[str, List[MIRIAMAnnotation]]:
    """Resolve MIRIAM annotations via optional external resolver with offline dictionary fallback."""
    out: Dict[str, List[MIRIAMAnnotation]] = {}
    for name in molecule_names:
        comps = molecule_components.get(name) if molecule_components else None
        if resolver is not None:
            try:
                external = resolver(name, organism)
                if external:
                    merged = list(external)
                    if comps is not None:
                        go_terms = infer_go_annotations(comps)
                        if go_terms:
                            merged.append(
                                {
                                    "qualifierType": "bqbiol",
                                    "qualifier": "isVersionOf",
                                    "resources": [
                                        f"https://identifiers.org/go/{g}"
                                        for g in go_terms
                                    ],
                                }
                            )
                    out[name] = merged
                    continue
            except Exception:
                # Fall back to offline static dictionary cleanly.
                pass
        out[name] = suggest_miriam_annotations(name, components=comps)
    return out


def annotate_sbml_xml(
    sbml_xml: str,
    annotations_by_molecule: Mapping[str, Sequence[Mapping[str, Any]]],
) -> str:
    """Enrich self-closing SBML ``<species .../>`` elements with MIRIAM ``<annotation>`` blocks.

    Matches species ``name`` (or ``id``) molecule base names against
    ``annotations_by_molecule`` and skips species that already contain child
    annotations.
    """
    if not annotations_by_molecule:
        return sbml_xml

    species_re = re.compile(r"<species\b([^>]*?)/>")
    attr_re = re.compile(r'(\w+)\s*=\s*"([^"]*)"')

    def _replace(match: re.Match[str]) -> str:
        attrs_raw = match.group(1)
        attrs = dict(attr_re.findall(attrs_raw))
        metaid = attrs.get("metaid") or attrs.get("id") or ""
        label = attrs.get("name") or attrs.get("id") or ""
        if not metaid or not label:
            return match.group(0)

        # Extract candidate molecule names from BNGL species pattern (e.g. "EGFR(L!1).EGF(r!1)")
        cleaned = re.sub(r"^@[^:]+::?", "", label).lstrip("$")
        mol_tokens = re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s*\(", cleaned)
        if not mol_tokens:
            mol_tokens = [cleaned.split("(", 1)[0].strip()]

        collected: List[MIRIAMAnnotation] = []
        seen_resources: set[str] = set()
        for mol in mol_tokens:
            anns = annotations_by_molecule.get(mol)
            if not anns:
                continue
            for ann in anns:
                new_res = [
                    r for r in ann.get("resources", []) if r not in seen_resources
                ]
                if not new_res:
                    continue
                seen_resources.update(new_res)
                collected.append(
                    {
                        "qualifierType": ann.get("qualifierType", "bqbiol"),
                        "qualifier": ann.get("qualifier", "is"),
                        "resources": new_res,
                    }
                )

        if not collected:
            return match.group(0)

        block = generate_miriam_block(metaid, collected)
        if not block:
            return match.group(0)
        if "metaid=" not in attrs_raw:
            attrs_raw = f'{attrs_raw} metaid="{_escape_xml_attr(metaid)}"'
        return f"<species{attrs_raw}>\n{block}\n    </species>"

    return species_re.sub(_replace, sbml_xml)
