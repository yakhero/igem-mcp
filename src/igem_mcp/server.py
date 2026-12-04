"""MCP server exposing the iGEM Registry and BioBrick design tools."""

from __future__ import annotations

from typing import Annotated, Literal

from mcp.server.fastmcp import FastMCP
from pydantic import Field

from . import registry
from .assembly import PartSeq, assemble_rfc10, design_biobrick_primers
from .screening import screen_sequence
from .standards import STANDARDS, check_standards

mcp = FastMCP("igem")


# --------------------------------------------------------------------------
# Registry tools (network)
# --------------------------------------------------------------------------


@mcp.tool()
def igem_get_part(
    part: Annotated[str, Field(description="BioBrick name, slug or UUID, e.g. BBa_B0034")],
) -> dict:
    """Look up one part in the iGEM Registry: sequence, role, usage count, licence.

    Use this whenever a specific BBa_ part number is mentioned.
    """
    return registry.get_part(part)


@mcp.tool()
def igem_search_parts(
    query: Annotated[str, Field(description="Free-text query, e.g. 'GFP' or 'arabinose promoter'")],
    limit: Annotated[int, Field(description="Results to return (1-50)", ge=1, le=50)] = 10,
    sort_by: Annotated[
        Literal["usage", "newest"],
        Field(description="'usage' ranks by how often a part is reused (default); 'newest' keeps the API order"),
    ] = "usage",
    role: Annotated[
        str | None,
        Field(description="Optional role filter, e.g. Promoter, CDS, Terminator, Ribosome Entry Site"),
    ] = None,
    max_pages: Annotated[
        int,
        Field(description="Pages of 100 to scan before ranking (1-20). Raise for broad queries.", ge=1, le=20),
    ] = 5,
) -> dict:
    """Search the iGEM Registry, ranked by how widely each part is actually used.

    The Registry API ignores sort parameters and always returns newest-first, so
    ranking happens client-side over a bounded scan. Check
    `ranking_covers_all_matches` in the result: when false, the ranking covers
    only the most recent `scanned` of `total_matches_in_registry` parts, and an
    older well-used part may lie beyond it. Report that caveat to the user
    rather than presenting a partial ranking as definitive.

    A query naming a specific part (e.g. BBa_E0040) is resolved directly and
    returned first, because the search endpoint does not reliably match names.
    """
    return registry.search_parts(
        query, limit=limit, sort_by=sort_by, role=role, max_pages=max_pages
    )


@mcp.tool()
def igem_get_composition(
    part: Annotated[str, Field(description="BioBrick name, slug or UUID")],
) -> dict:
    """List the sub-parts of a composite part, in order along its sequence."""
    return registry.get_composition(part)


@mcp.tool()
def igem_get_authors(
    part: Annotated[str, Field(description="BioBrick name, slug or UUID")],
) -> dict:
    """List the authors credited on a part, for citation or attribution."""
    return registry.get_authors(part)


@mcp.tool()
def igem_find_twins(
    part: Annotated[str, Field(description="BioBrick name, slug or UUID")],
) -> dict:
    """Find Registry parts whose sequence is identical to this one.

    Useful before submitting a new part, and for picking the best-characterised
    version of a duplicated part.
    """
    return registry.get_twins(part)


# --------------------------------------------------------------------------
# Sequence tools (offline)
# --------------------------------------------------------------------------


@mcp.tool()
def igem_check_standards(
    sequence: Annotated[str, Field(description="DNA sequence; FASTA headers and whitespace are tolerated")],
    standards: Annotated[
        list[str] | None,
        Field(description=f"Standards to check. Options: {', '.join(STANDARDS)}. Default: all."),
    ] = None,
    circular: Annotated[
        bool,
        Field(description="Set true for a whole plasmid, so sites spanning the start/end junction are found"),
    ] = False,
) -> dict:
    """Check a sequence for restriction sites illegal under iGEM assembly standards.

    Covers RFC10 (BioBrick), RFC12, RFC21 (BglBrick), RFC23, RFC25 (Freiburg),
    RFC1000 (Type IIS), plus MoClo and BsmBI Golden Gate. Both strands are
    searched, so non-palindromic Type IIS sites are caught in either orientation.

    Set circular=True whenever the input is a whole plasmid rather than a linear
    part: a site straddling the sequence's arbitrary start point is otherwise
    missed, which would report a plasmid as compatible when it is not.
    """
    return check_standards(sequence, standards, circular=circular)


@mcp.tool()
def igem_screen_sequence(
    sequence: Annotated[str, Field(description="Candidate part sequence")],
    is_cds: Annotated[bool, Field(description="Set true to also run coding-sequence checks")] = False,
    circular: Annotated[
        bool, Field(description="Set true for a whole plasmid rather than a linear part")
    ] = False,
) -> dict:
    """Screen a candidate part before ordering synthesis or submitting it.

    Checks assembly-standard compatibility, GC content overall and in windows,
    homopolymer runs, long direct repeats, ambiguous bases, and - for a CDS -
    reading frame, start codon, stop codon and internal stops.
    """
    return screen_sequence(sequence, is_cds=is_cds, circular=circular)


@mcp.tool()
def igem_assemble_rfc10(
    parts: Annotated[
        list[dict],
        Field(
            description=(
                "Parts in assembly order. Each item: {'name': str, 'sequence': str, "
                "'is_cds': bool}. is_cds inserts the short 6 bp scar so RBS-ATG "
                "spacing is preserved."
            )
        ),
    ],
    add_prefix_suffix: Annotated[
        bool, Field(description="Flank the composite with the RFC10 prefix and suffix")
    ] = True,
) -> dict:
    """Simulate a BioBrick (RFC10) standard assembly and return the composite sequence.

    Inserts the correct scars between parts and warns if any part carries an
    illegal site that would break the assembly.
    """
    objs = [
        PartSeq(
            name=p.get("name") or f"part_{i + 1}",
            sequence=p["sequence"],
            is_cds=bool(p.get("is_cds")),
        )
        for i, p in enumerate(parts)
    ]
    return assemble_rfc10(objs, add_prefix_suffix=add_prefix_suffix)


@mcp.tool()
def igem_design_biobrick_primers(
    sequence: Annotated[str, Field(description="Sequence to amplify into BioBrick format")],
    is_cds: Annotated[bool, Field(description="True if this is a coding sequence")] = False,
    target_tm: Annotated[float, Field(description="Target annealing Tm in C", ge=45, le=72)] = 60.0,
    padding: Annotated[str, Field(description="Extra 5' bases so terminal sites cut efficiently, e.g. GTTT")] = "",
) -> dict:
    """Design primers that amplify a sequence and append the RFC10 prefix and suffix.

    Returns full primer sequences, annealing regions with Tm and GC, expected
    product length, and warnings about clamps, Tm mismatch and illegal sites.
    """
    return design_biobrick_primers(
        sequence, is_cds=is_cds, target_tm=target_tm, padding=padding
    )


def main() -> None:
    mcp.run()


if __name__ == "__main__":
    main()
