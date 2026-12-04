#!/usr/bin/env python3
"""Probe the live iGEM Registry API and report what works.

Run this first after installing:

    python examples/check_live_api.py

It exercises every network path in the server and checks the results against
known-stable facts about real parts. Exits non-zero if anything fails, so it
doubles as the weekly CI canary against upstream API changes.
"""

from __future__ import annotations

import sys
import traceback

from igem_mcp.registry import (
    get_authors,
    get_composition,
    get_part,
    get_twins,
    search_parts,
)

passed: list[str] = []
failed: list[str] = []


def check(name: str, fn) -> None:
    try:
        detail = fn()
    except Exception:
        failed.append(name)
        print(f"  FAIL  {name}")
        traceback.print_exc(limit=2)
        return
    passed.append(name)
    print(f"  ok    {name}{' - ' + detail if detail else ''}")


def part_lookup() -> str:
    p = get_part("BBa_B0034")
    assert p["name"] == "BBa_B0034", p
    assert p["sequence"] == "AAAGAGGAGAAA", p["sequence"]
    assert p["role"] == "Ribosome Entry Site", p["role"]
    assert (p.get("usage_count") or 0) > 5000, p.get("usage_count")
    return f"{p['name']}, {p['length_bp']} bp, {p['usage_count']} uses"


def uuid_lookup() -> str:
    p = get_part("3c51179f-e370-4738-84b7-91773f750175")
    assert p["name"] == "BBa_B0034", p
    return "UUID route works"


def search() -> str:
    r = search_parts("GFP", limit=5)
    assert r["results"], "no results"
    assert r["total_matches_in_registry"] > 1000, r["total_matches_in_registry"]
    return f"{r['total_matches_in_registry']} matches, scanned {r['scanned']}"


def partial_ranking_is_declared() -> str:
    """A broad query must admit its ranking is partial."""
    r = search_parts("GFP", limit=5, max_pages=2)
    assert r["ranking_covers_all_matches"] is False, r
    assert any("PARTIAL RANKING" in n for n in r["notes"]), r["notes"]
    return "partial ranking declared, not hidden"


def name_resolution() -> str:
    """The Registry's search does not match names; the server works around it."""
    r = search_parts("BBa_E0040")
    assert r["results"], "no results"
    first = r["results"][0]["name"]
    assert first == "BBa_E0040", f"expected BBa_E0040 first, got {first}"
    return "exact part name resolved first"


def composition() -> str:
    c = get_composition("BBa_B0015")
    names = [x["component"] for x in c["components"]]
    assert c["is_composite"], c
    assert names == ["BBa_B0010", "BBa_B0012"], names
    return " + ".join(names)


def authors() -> str:
    a = get_authors("BBa_B0015")
    assert a["author_count"] >= 1, a
    return a["authors"][0]["name"]


def twins() -> str:
    t = get_twins("BBa_B0034")  # may legitimately be empty; must not error
    return f"{t['twin_count']} twin(s)"


def main() -> int:
    print("Probing the live iGEM Registry API (api.registry.igem.org/v1)\n")
    check("part lookup by name", part_lookup)
    check("part lookup by UUID", uuid_lookup)
    check("search", search)
    check("partial ranking honesty", partial_ranking_is_declared)
    check("exact name resolution", name_resolution)
    check("composition", composition)
    check("authors", authors)
    check("twins", twins)

    print(f"\n{len(passed)} passed, {len(failed)} failed")
    if failed:
        print("failed: " + ", ".join(failed))
        print(
            "\nIf these fail while the Registry website works, the API shape has "
            "probably changed. Please open an issue with this output."
        )
        return 1
    print("\nAll network paths work.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
