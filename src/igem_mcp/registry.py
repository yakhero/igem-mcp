"""Client for the iGEM Registry REST API (api.registry.igem.org/v1).

The Registry was rebuilt in August 2025 and exposes a public REST API. Read
access needs no authentication. Endpoint shapes were verified live in
September 2026.

Two API limitations were measured directly (September 2026) and are worked
around here rather than hidden:

1. `orderBy` is ignored. Every listing comes back newest-first, with or without
   a search term, so the Registry's classic parts sit tens of pages deep.
   search_parts() scans a bounded number of pages and re-ranks locally, and
   always reports how much of the result set that scan actually covered.
2. Search does not privilege part names. Searching "E0040" returns 481
   description matches without BBa_E0040 among them. search_parts() therefore
   detects a part identifier in the query and resolves it directly first.

Credit: endpoint structure cross-checked against igem_registry_api by iGEM
Munich 2025 (MIT licence).
"""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import httpx

BASE = "https://api.registry.igem.org/v1"
USER_AGENT = "igem-mcp/0.1 (+https://github.com/; MCP server for the iGEM Registry)"
TIMEOUT = 30.0

_VOCAB_PATH = Path(__file__).with_name("vocab.json")
try:
    _VOCAB: dict[str, Any] = json.loads(_VOCAB_PATH.read_text())
except FileNotFoundError:  # pragma: no cover
    _VOCAB = {"types": {}, "licenses": {}, "categories": {}}

LICENSES: dict[str, dict] = _VOCAB.get("licenses", {})


class RegistryError(RuntimeError):
    """Raised when the Registry API cannot satisfy a request."""


def _client() -> httpx.Client:
    return httpx.Client(
        base_url=BASE,
        timeout=TIMEOUT,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
        follow_redirects=True,
    )


def _get(path: str, params: dict | None = None, retries: int = 3) -> Any:
    last: Exception | None = None
    for attempt in range(retries):
        try:
            with _client() as c:
                r = c.get(path, params=params)
            if r.status_code == 404:
                raise RegistryError(f"Not found: {path}")
            if r.status_code == 429:
                wait = float(r.headers.get("retry-after", 2 ** attempt))
                time.sleep(min(wait, 10))
                continue
            r.raise_for_status()
            return r.json()
        except RegistryError:
            raise
        except Exception as e:  # network, decode, HTTP error
            last = e
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
    raise RegistryError(f"Registry request failed for {path}: {last}")


def _slug(part: str) -> str:
    """BBa_B0034 -> bba-b0034; pass through anything already slug-shaped."""
    return part.strip().lower().replace("_", "-")


def _license_name(uuid: str | None) -> str | None:
    if not uuid:
        return None
    entry = LICENSES.get(uuid)
    return entry["name"] if entry else uuid


def _trim_part(p: dict) -> dict:
    """Normalise a part record from the API into a compact, readable dict."""
    role = p.get("role") or {}
    out = {
        "name": p.get("name"),
        "uuid": p.get("uuid"),
        "title": p.get("title"),
        "description": p.get("description"),
        "role": role.get("label"),
        "role_so_term": role.get("accession"),
        "status": p.get("status"),
        "usage_count": p.get("usageCount"),
        "length_bp": p.get("sequenceLength")
        or (len(p["sequence"]) if p.get("sequence") else None),
        "registry_url": f"https://registry.igem.org/parts/{p['slug']}"
        if p.get("slug")
        else None,
    }
    if p.get("sequence"):
        out["sequence"] = p["sequence"]
    if p.get("licenseUUID"):
        out["license"] = _license_name(p["licenseUUID"])
    if p.get("source"):
        out["source"] = p["source"]
    audit = p.get("audit") or {}
    if audit.get("created"):
        out["created"] = audit["created"][:10]
    return {k: v for k, v in out.items() if v not in (None, "", [])}


def get_part(part: str) -> dict:
    """Fetch one part by BioBrick name (BBa_B0034), slug, or UUID."""
    ident = part.strip()
    if len(ident) == 36 and ident.count("-") == 4:
        data = _get(f"/parts/{ident}")
    else:
        data = _get(f"/parts/slugs/{_slug(ident)}")
    return _trim_part(data)


_PART_NAME_RE = re.compile(r"\bBBa[_-]?([A-Za-z0-9]{2,10})\b", re.I)

PAGE_SIZE = 100


def _exact_lookup(query: str) -> dict | None:
    """If the query names a part, resolve it directly. Search can't find these."""
    m = _PART_NAME_RE.search(query.strip())
    if not m:
        return None
    try:
        return get_part(f"BBa_{m.group(1)}")
    except RegistryError:
        return None


def search_parts(
    query: str,
    limit: int = 10,
    sort_by: str = "usage",
    role: str | None = None,
    max_pages: int = 5,
) -> dict:
    """Search the Registry, re-ranking a bounded scan by usage count.

    Because the API ignores orderBy and always returns newest-first, ranking
    must happen client-side over whatever was fetched. The result always states
    how many of the matching parts were actually scanned, so a partial ranking
    is never mistaken for a Registry-wide one.
    """
    if not query.strip():
        raise ValueError("Query is empty.")
    limit = max(1, min(limit, 50))
    max_pages = max(1, min(max_pages, 20))

    exact = _exact_lookup(query)

    pool: list[dict] = []
    total = 0
    pages_fetched = 0
    pages = max_pages if sort_by == "usage" else 1
    for page in range(1, pages + 1):
        data = _get("/parts", {"search": query, "page": page, "pageSize": PAGE_SIZE})
        total = data.get("total", 0)
        items = data.get("data", [])
        pool.extend(items)
        pages_fetched += 1
        if len(items) < PAGE_SIZE:
            break

    if role:
        want = role.strip().lower()
        pool = [p for p in pool if (p.get("role") or {}).get("label", "").lower() == want]

    if sort_by == "usage":
        pool.sort(key=lambda p: p.get("usageCount") or 0, reverse=True)

    results = [_trim_part(p) for p in pool]
    if exact:
        results = [exact] + [r for r in results if r.get("uuid") != exact.get("uuid")]
    results = results[:limit]

    scanned = min(total, pages_fetched * PAGE_SIZE)
    complete = scanned >= total

    notes: list[str] = []
    if exact:
        notes.append(
            f"{exact['name']} was resolved directly and placed first; the Registry's "
            "search endpoint does not reliably match part names."
        )
    if sort_by == "usage":
        if complete:
            notes.append(f"Ranked by usage count across all {total} matches.")
        else:
            notes.append(
                f"PARTIAL RANKING: ranked by usage across the {scanned} most recently "
                f"created of {total} matches. The API ignores sort parameters and "
                "returns newest-first, so older well-used parts may lie beyond this "
                "scan. Narrow the query or raise max_pages for better coverage."
            )
    else:
        notes.append("Newest-first, as the API returns them.")

    return {
        "query": query,
        "total_matches_in_registry": total,
        "scanned": scanned,
        "ranking_covers_all_matches": complete,
        "returned": len(results),
        "sorted_by": sort_by,
        "results": results,
        "notes": notes,
    }


def get_composition(part: str) -> dict:
    """Components of a composite part, in order along the sequence."""
    p = get_part(part)
    data = _get(f"/parts/{p['uuid']}/composition")
    comps = [
        {
            "component": c.get("componentName"),
            "role": (c.get("role") or {}).get("label"),
            "start": c.get("start"),
            "end": c.get("end"),
            "strand": c.get("strand"),
            "length_bp": (c.get("end") or 0) - (c.get("start") or 0) + 1,
        }
        for c in data.get("data", [])
    ]
    return {
        "part": p["name"],
        "title": p.get("title"),
        "length_bp": p.get("length_bp"),
        "is_composite": bool(comps),
        "component_count": len(comps),
        "components": comps,
    }


def get_authors(part: str) -> dict:
    p = get_part(part)
    data = _get(f"/parts/{p['uuid']}/authors")
    authors = [
        {
            "name": " ".join(
                x for x in (a.get("firstName"), a.get("lastName")) if x
            ),
            "roles": a.get("roles") or [],
            "orcid": a.get("orcidID"),
        }
        for a in data.get("data", [])
    ]
    return {"part": p["name"], "author_count": len(authors), "authors": authors}


def get_twins(part: str) -> dict:
    """Parts with a sequence identical to this one - check before submitting."""
    p = get_part(part)
    data = _get(f"/parts/{p['uuid']}/twins")
    items = data if isinstance(data, list) else data.get("data", [])
    twins = [_trim_part(t) for t in items if t.get("uuid") != p["uuid"]]
    twins.sort(key=lambda t: t.get("usage_count") or 0, reverse=True)
    return {
        "part": p["name"],
        "twin_count": len(twins),
        "twins": twins,
        "note": "Twins share an identical sequence. Prefer the best-characterised "
        "one rather than submitting another duplicate.",
    }
