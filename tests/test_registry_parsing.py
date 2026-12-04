"""Parsing tests against real API payloads captured from api.registry.igem.org
in September 2026. These run without network access.
"""

import igem_mcp.registry as reg

# Verbatim response from GET /v1/parts/slugs/bba-b0034
B0034_RAW = {
    "uuid": "3c51179f-e370-4738-84b7-91773f750175",
    "name": "BBa_B0034",
    "slug": "bba-b0034",
    "status": "published",
    "title": "RBS (Elowitz 1999) -- defines RBS efficiency",
    "description": "RBS based on Elowitz repressilator.",
    "role": {
        "uuid": "9c7c4d6d-ac06-4c93-8515-e95ba3bea3bb",
        "accession": "SO:0000139",
        "label": "Ribosome Entry Site",
        "deprecated": False,
        "glyph": "http://sbols.org/visual/v2#RibosomeEntrySiteGlyph",
    },
    "licenseUUID": "d6c69ca7-8be4-4bc0-b4a8-d3ae1d428aa6",
    "source": "",
    "sequence": "AAAGAGGAGAAA",
    "audit": {"created": "2003-01-31T00:00:00.000Z", "updated": "2021-09-08T20:22:43.000Z"},
    "usageCount": 9739,
}

# Verbatim items from GET /v1/parts?search=GFP (newest-first, as the API returns)
SEARCH_RAW = [
    {
        "uuid": "1e7401ac-1727-402c-9ae8-1e811f3e4937",
        "name": "BBa_26JJYUZB",
        "slug": "bba-26jjyuzb",
        "status": "published",
        "title": "PET28a-GFP-LEA5",
        "role": {"accession": "SO:0000155", "label": "Plasmid"},
        "sequenceLength": 6159,
        "audit": {"created": "2026-09-24T02:51:43.762Z"},
        "usageCount": 0,
    },
    {
        "uuid": "839dbacc-1089-4119-be94-b6d3767dc373",
        "name": "BBa_E0040",
        "slug": "bba-e0040",
        "status": "published",
        "title": "green fluorescent protein derived from jellyfish Aequeora victoria",
        "role": {"accession": "SO:0000316", "label": "CDS"},
        "sequenceLength": 720,
        "audit": {"created": "2004-01-01T00:00:00.000Z"},
        "usageCount": 2541,
    },
]

COMPOSITION_RAW = {
    "data": [
        {
            "componentName": "BBa_B0010",
            "role": {"label": "Terminator"},
            "start": 1,
            "end": 80,
            "strand": "forward",
        },
        {
            "componentName": "BBa_B0012",
            "role": {"label": "Terminator"},
            "start": 89,
            "end": 129,
            "strand": "forward",
        },
    ],
    "page": 1,
    "total": 2,
}


def test_trim_part_extracts_key_fields():
    p = reg._trim_part(B0034_RAW)
    assert p["name"] == "BBa_B0034"
    assert p["role"] == "Ribosome Entry Site"
    assert p["role_so_term"] == "SO:0000139"
    assert p["usage_count"] == 9739
    assert p["sequence"] == "AAAGAGGAGAAA"
    assert p["length_bp"] == 12  # derived from the sequence when no sequenceLength
    assert p["created"] == "2003-01-31"
    assert p["registry_url"] == "https://registry.igem.org/parts/bba-b0034"
    # licenseUUID must resolve to a human-readable name, not leak the UUID
    assert p["license"] == "Creative Commons Attribution 4.0 International"
    # empty strings are dropped
    assert "source" not in p


def test_trim_part_uses_sequence_length_when_no_sequence():
    p = reg._trim_part(SEARCH_RAW[0])
    assert p["length_bp"] == 6159
    assert "sequence" not in p


def test_slug_normalisation():
    assert reg._slug("BBa_B0034") == "bba-b0034"
    assert reg._slug(" bba-b0034 ") == "bba-b0034"


def test_usage_ranking_beats_api_recency_order(monkeypatch):
    """The whole point of the re-rank: BBa_E0040 must outrank a 2026 plasmid."""

    def fake_get(path, params=None, retries=3):
        assert path == "/parts"
        if params["page"] == 1:
            return {"data": list(SEARCH_RAW), "page": 1, "total": 2}
        return {"data": [], "page": params["page"], "total": 2}

    monkeypatch.setattr(reg, "_get", fake_get)
    out = reg.search_parts("GFP", limit=5)
    assert [r["name"] for r in out["results"]] == ["BBa_E0040", "BBa_26JJYUZB"]
    assert out["total_matches_in_registry"] == 2
    assert out["ranking_covers_all_matches"] is True


def test_partial_ranking_is_declared_not_hidden(monkeypatch):
    """A scan that covers 200 of 8404 matches must say so loudly."""

    def fake_get(path, params=None, retries=3):
        return {"data": [dict(SEARCH_RAW[0]) for _ in range(100)], "total": 8404}

    monkeypatch.setattr(reg, "_get", fake_get)
    out = reg.search_parts("GFP", max_pages=2)
    assert out["ranking_covers_all_matches"] is False
    assert out["scanned"] == 200
    assert out["total_matches_in_registry"] == 8404
    assert any("PARTIAL RANKING" in n for n in out["notes"])


def test_exact_part_name_is_resolved_and_placed_first(monkeypatch):
    """Search can't find BBa_E0040 by name, so it must be looked up directly."""
    e0040 = {
        "uuid": "839dbacc-1089-4119-be94-b6d3767dc373",
        "name": "BBa_E0040",
        "slug": "bba-e0040",
        "sequence": "ATGCGTAAAGGAGAAGAACTTTTCACTGG",
        "usageCount": 2541,
    }

    def fake_get(path, params=None, retries=3):
        if path.startswith("/parts/slugs/"):
            assert path == "/parts/slugs/bba-e0040"
            return e0040
        # The search endpoint genuinely does not return it.
        return {"data": [dict(SEARCH_RAW[0])], "total": 481}

    monkeypatch.setattr(reg, "_get", fake_get)
    out = reg.search_parts("BBa_E0040")
    assert out["results"][0]["name"] == "BBa_E0040"
    assert any("resolved directly" in n for n in out["notes"])


def test_exact_lookup_tolerates_missing_part(monkeypatch):
    def fake_get(path, params=None, retries=3):
        if path.startswith("/parts/slugs/"):
            raise reg.RegistryError("Not found")
        return {"data": list(SEARCH_RAW), "total": 2}

    monkeypatch.setattr(reg, "_get", fake_get)
    out = reg.search_parts("BBa_NOTREAL")  # must not raise
    assert out["results"]


def test_newest_sort_preserves_api_order(monkeypatch):
    monkeypatch.setattr(
        reg, "_get", lambda p, params=None, retries=3: {"data": list(SEARCH_RAW), "total": 2}
    )
    out = reg.search_parts("GFP", sort_by="newest")
    assert [r["name"] for r in out["results"]] == ["BBa_26JJYUZB", "BBa_E0040"]
    assert any("Newest-first" in n for n in out["notes"])


def test_role_filter(monkeypatch):
    monkeypatch.setattr(
        reg, "_get", lambda p, params=None, retries=3: {"data": list(SEARCH_RAW), "total": 2}
    )
    out = reg.search_parts("GFP", role="CDS")
    assert [r["name"] for r in out["results"]] == ["BBa_E0040"]


def test_composition_parsing(monkeypatch):
    calls = {}

    def fake_get(path, params=None, retries=3):
        calls[path] = True
        if path.startswith("/parts/slugs/"):
            return dict(B0034_RAW, name="BBa_B0015", slug="bba-b0015", sequenceLength=129)
        return COMPOSITION_RAW

    monkeypatch.setattr(reg, "_get", fake_get)
    out = reg.get_composition("BBa_B0015")
    assert out["is_composite"]
    assert out["component_count"] == 2
    assert [c["component"] for c in out["components"]] == ["BBa_B0010", "BBa_B0012"]
    assert out["components"][0]["length_bp"] == 80


def test_get_part_routes_uuid_vs_slug(monkeypatch):
    seen = {}

    def fake_get(path, params=None, retries=3):
        seen["path"] = path
        return B0034_RAW

    monkeypatch.setattr(reg, "_get", fake_get)
    reg.get_part("BBa_B0034")
    assert seen["path"] == "/parts/slugs/bba-b0034"
    reg.get_part("3c51179f-e370-4738-84b7-91773f750175")
    assert seen["path"] == "/parts/3c51179f-e370-4738-84b7-91773f750175"


def test_twins_excludes_self_and_ranks(monkeypatch):
    self_uuid = B0034_RAW["uuid"]
    twins = [
        dict(B0034_RAW),
        {"uuid": "x", "name": "BBa_K3296007", "slug": "bba-k3296007", "usageCount": 7},
        {"uuid": "y", "name": "BBa_OTHER", "slug": "bba-other", "usageCount": 50},
    ]

    def fake_get(path, params=None, retries=3):
        if path.startswith("/parts/slugs/"):
            return B0034_RAW
        return twins

    monkeypatch.setattr(reg, "_get", fake_get)
    out = reg.get_twins("BBa_B0034")
    names = [t["name"] for t in out["twins"]]
    assert self_uuid not in [t["uuid"] for t in out["twins"]]
    assert names == ["BBa_OTHER", "BBa_K3296007"]
    assert out["twin_count"] == 2
