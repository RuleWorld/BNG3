"""RuleHub catalog search and ``rulehub://model/{id}`` MCP resource provider."""

from __future__ import annotations

from datetime import datetime, timezone
from functools import lru_cache
import gzip
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional
from urllib.parse import quote, unquote
from urllib.request import Request, urlopen

RULEHUB_MODEL_URI_TEMPLATE = "rulehub://model/{id}"
RULEHUB_MODEL_URI_PREFIX = "rulehub://model/"
RULEHUB_MODEL_MIME_TYPE = "text/x-bngl"
DEFAULT_RULEHUB_REPO = "ruleworld/rulehub"
DEFAULT_RULEHUB_REF = "main"

_CATALOG_PATH = Path(__file__).resolve().parent / "assets" / "rulehub-catalog.json.gz"


@lru_cache(maxsize=1)
def _load_bundled_catalog() -> Dict[str, Any]:
    if not _CATALOG_PATH.is_file():
        return {"models": [], "totalModels": 0}
    with gzip.open(_CATALOG_PATH, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def _get_catalog_models() -> List[Dict[str, Any]]:
    data = _load_bundled_catalog()
    models = data.get("models") or []
    return [m for m in models if not (m.get("compatibility") or {}).get("excluded")]


def is_rulehub_uri(uri: str) -> bool:
    """Return True if ``uri`` targets a ``rulehub://model/{id}`` resource."""
    return isinstance(uri, str) and uri.startswith(RULEHUB_MODEL_URI_PREFIX)


def list_rulehub_resource_templates() -> List[Dict[str, Any]]:
    """Return MCP resource template metadata for RuleHub BNGL models."""
    return [
        {
            "uriTemplate": RULEHUB_MODEL_URI_TEMPLATE,
            "name": "rulehub-model",
            "title": "RuleHub BNGL model",
            "description": "Exact read-only BNGL source and provenance from RuleWorld/RuleHub.",
            "mimeType": RULEHUB_MODEL_MIME_TYPE,
        }
    ]


def list_rulehub_resources() -> List[Dict[str, Any]]:
    """Return MCP resource descriptors for all non-excluded RuleHub catalog models."""
    resources: List[Dict[str, Any]] = []
    for entry in _get_catalog_models():
        model_id = str(entry.get("id") or "")
        if not model_id:
            continue
        resources.append(
            {
                "uri": f"{RULEHUB_MODEL_URI_PREFIX}{quote(model_id, safe='')}",
                "name": model_id,
                "title": str(entry.get("name") or model_id),
                "description": str(entry.get("description") or "RuleHub BNGL model"),
                "mimeType": RULEHUB_MODEL_MIME_TYPE,
            }
        )
    return resources


def _find_entry_by_id(model_id: str) -> Optional[Dict[str, Any]]:
    target = model_id.strip()
    for entry in _get_catalog_models():
        if entry.get("id") == target:
            return entry
    lowered = target.lower()
    for entry in _get_catalog_models():
        if str(entry.get("id") or "").lower() == lowered:
            return entry
    return None


def _fetch_model_source(rel_path: str) -> str:
    local_root = os.environ.get("RULEHUB_ROOT")
    if local_root:
        root_path = Path(local_root).resolve()
        candidate = (root_path / rel_path).resolve()
        if root_path == candidate or root_path in candidate.parents:
            if candidate.is_file():
                return candidate.read_text(encoding="utf-8")

    repo = os.environ.get("RULEHUB_REPO", DEFAULT_RULEHUB_REPO).strip("/")
    ref = os.environ.get("RULEHUB_REF", DEFAULT_RULEHUB_REF).strip("/")
    url = f"https://raw.githubusercontent.com/{repo}/{ref}/{rel_path.lstrip('/')}"
    req = Request(url, headers={"User-Agent": "bionetgen-mcp/3.0"})
    with urlopen(req, timeout=15) as resp:
        return resp.read().decode("utf-8")


def read_rulehub_resource(uri: str) -> Dict[str, Any]:
    """Read exact BNGL text and provenance for ``rulehub://model/{id}``."""
    if not is_rulehub_uri(uri):
        raise ValueError(f"Unsupported RuleHub resource URI: {uri}")
    raw_id = uri[len(RULEHUB_MODEL_URI_PREFIX) :]
    model_id = unquote(raw_id)
    if not model_id:
        raise ValueError("RuleHub resource requires one catalog model ID.")
    entry = _find_entry_by_id(model_id)
    if entry is None:
        raise KeyError(f"Unknown RuleHub model ID: '{model_id}'")

    rel_path = str(entry.get("path") or "")
    if not rel_path:
        raise ValueError(f"RuleHub entry '{model_id}' is missing a model file path.")
    bngl_text = _fetch_model_source(rel_path)

    repo = os.environ.get("RULEHUB_REPO", DEFAULT_RULEHUB_REPO)
    ref = os.environ.get("RULEHUB_REF", DEFAULT_RULEHUB_REF)
    provenance: Dict[str, Any] = {
        "repository": repo,
        "ref": ref,
        "path": rel_path,
        "model_id": entry["id"],
        "retrieved_at": datetime.now(timezone.utc).isoformat(),
    }
    if entry.get("citation"):
        provenance["citation"] = entry["citation"]

    return {
        "contents": [
            {
                "uri": uri,
                "mimeType": RULEHUB_MODEL_MIME_TYPE,
                "text": bngl_text,
                "_meta": {
                    "rulehub": provenance,
                    "metadata": entry,
                },
            }
        ]
    }


def search_rulehub_models(args: Dict[str, Any]) -> Dict[str, Any]:
    """Search bundled RuleHub metadata catalog and return ranked matches + URIs."""
    query = str(args.get("query") or "").strip().lower()
    category = str(args.get("category") or "").strip().lower()
    origin = str(args.get("origin") or "").strip().lower()
    req_tags = [
        str(t).strip().lower() for t in (args.get("tags") or []) if str(t).strip()
    ]
    bng2_compat = args.get("bng2_compatible")
    nfsim_compat = args.get("nfsim_compatible")
    limit = max(1, min(int(args.get("limit") or 10), 50))

    tokens = [tok for tok in query.split() if tok]
    scored: List[tuple[float, Dict[str, Any]]] = []

    for entry in _get_catalog_models():
        if category and str(entry.get("category") or "").lower() != category:
            continue
        if origin and str(entry.get("origin") or "").lower() != origin:
            continue
        entry_tags = [str(t).lower() for t in (entry.get("tags") or [])]
        if req_tags and not all(t in entry_tags for t in req_tags):
            continue
        compat = entry.get("compatibility") or {}
        if bng2_compat is not None and bool(compat.get("bng2")) != bool(bng2_compat):
            continue
        if nfsim_compat is not None and bool(compat.get("nfsim")) != bool(nfsim_compat):
            continue

        score = 1.0
        if tokens:
            name_l = str(entry.get("name") or "").lower()
            id_l = str(entry.get("id") or "").lower()
            desc_l = str(entry.get("description") or "").lower()
            tags_l = " ".join(entry_tags)
            path_l = str(entry.get("path") or "").lower()
            haystack = f"{id_l} {name_l} {desc_l} {tags_l} {path_l}"
            matched_tokens = 0
            token_score = 0.0
            for tok in tokens:
                if tok in id_l or tok in name_l:
                    matched_tokens += 1
                    token_score += 3.0
                elif tok in tags_l:
                    matched_tokens += 1
                    token_score += 2.0
                elif tok in haystack:
                    matched_tokens += 1
                    token_score += 1.0
            if matched_tokens == 0:
                continue
            score = token_score + (2.0 if query in name_l or query in id_l else 0.0)
        scored.append((score, entry))

    scored.sort(key=lambda pair: (-pair[0], str(pair[1].get("id") or "")))
    top = scored[:limit]

    results: List[Dict[str, Any]] = []
    for score, entry in top:
        model_id = str(entry["id"])
        uri = f"{RULEHUB_MODEL_URI_PREFIX}{quote(model_id, safe='')}"
        results.append(
            {
                "id": model_id,
                "name": str(entry.get("name") or model_id),
                "description": str(entry.get("description") or ""),
                "category": str(entry.get("category") or ""),
                "origin": str(entry.get("origin") or ""),
                "tags": list(entry.get("tags") or []),
                "path": str(entry.get("path") or ""),
                "compatibility": entry.get("compatibility") or {},
                "resource_uri": uri,
                "score": round(score, 3),
            }
        )

    return {
        "query": str(args.get("query") or ""),
        "total_matches": len(scored),
        "returned": len(results),
        "results": results,
    }
