"""Regression tests pinning behaviour validated against independent ground truth:
Biopython's REBASE restriction database, the published pUC19 restriction map,
and real iGEM Registry parts.

Each test here corresponds to something that was actually checked against an
external source, or to a bug found during that checking.
"""

import pytest
from Bio import Restriction as R
from Bio.Seq import Seq

from igem_mcp.assembly import PartSeq, assemble_rfc10, design_biobrick_primers
from igem_mcp.screening import screen_sequence
from igem_mcp.standards import ENZYMES, check_standards, find_sites

REBASE = {
    "EcoRI": "EcoRI", "XbaI": "XbaI", "SpeI": "SpeI", "PstI": "PstI",
    "NotI": "NotI", "NheI": "NheI", "NgoMIV": "NgoMIV", "AgeI": "AgeI",
    "BglII": "BglII", "BamHI": "BamHI", "XhoI": "XhoI", "BsaI": "BsaI",
    "SapI": "SapI", "BbsI/BpiI": "BbsI", "BsmBI/Esp3I": "BsmBI",
}

# Real iGEM Registry parts (fetched from api.registry.igem.org, Sept 2026).
J23100 = "TTGACGGCTAGCTCAGTCCTAGGTACAGTGCTAGC"
B0034 = "AAAGAGGAGAAA"
B0015 = (
    "CCAGGCATCAAATAAAACGAAAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGGTGAACGCTCTC"
    "TACTAGAGTCACACTGGCTCACCTTCGGGTGGGCCTTTCTGCGTTTATA"
)
E0040 = (
    "ATGCGTAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATT"
    "TTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGCACTACTGGAAAACTAC"
    "CTGTTCCATGGCCAACACTTGTCACTACTTTCGGTTATGGTGTTCAATGCTTTGCGAGATACCCAGATCATATGAAACAG"
    "CATGACTTTTTCAAGAGTGCCATGCCCGAAGGTTATGTACAGGAAAGAACTATATTTTTCAAAGATGACGGGAACTACAA"
    "GACACGTGCTGAAGTCAAGTTTGAAGGTGATACCCTTGTTAATAGAATCGAGTTAAAAGGTATTGATTTTAAAGAAGATG"
    "GAAACATTCTTGGACACAAATTGGAATACAACTATAACTCACACAATGTATACATCATGGCAGACAAACAAAAGAATGGA"
    "ATCAAAGTTAACTTCAAAATTAGACACAACATTGAAGATGGAAGCGTTCAACTAGCAGACCATTATCAACAAAATACTCC"
    "AATTGGCGATGGCCCTGTCCTTTTACCAGACAACCATTACCTGTCCACACAATCTGCCCTTTCGAAAGATCCCAACGAAA"
    "AGAGAGACCACATGGTCCTTCTTGAGTTTGTAACAGCTGCTGGGATTACACATGGCATGGATGAACTATACAAATAATAA"
)


# --------------------------------------------------------------------------
# Enzyme table vs REBASE
# --------------------------------------------------------------------------


@pytest.mark.parametrize("label", list(ENZYMES))
def test_recognition_site_matches_rebase(label):
    """Every hand-entered site must match Biopython's REBASE entry."""
    assert ENZYMES[label].upper() == str(getattr(R, REBASE[label]).site).upper()


# --------------------------------------------------------------------------
# pUC19: published restriction map
# --------------------------------------------------------------------------


@pytest.fixture(scope="module")
def puc19():
    from pathlib import Path

    p = Path(__file__).with_name("data") / "puc19.txt"
    if not p.exists():
        pytest.skip("pUC19 fixture not present")
    return p.read_text().strip()


def test_puc19_length(puc19):
    assert len(puc19) == 2686


@pytest.mark.parametrize("enzyme", ["EcoRI", "BamHI", "XbaI", "PstI"])
def test_puc19_unique_cutters(puc19, enzyme):
    """Published map: these are single cutters in the pUC19 MCS."""
    assert len(find_sites(puc19, ENZYMES[enzyme])) == 1


def test_puc19_mcs_order(puc19):
    """Sites must appear in the published polylinker order."""
    pos = {e: find_sites(puc19, ENZYMES[e])[0]["start"] for e in ("EcoRI", "BamHI", "XbaI", "PstI")}
    assert pos["EcoRI"] < pos["BamHI"] < pos["XbaI"] < pos["PstI"]


@pytest.mark.parametrize("label", list(ENZYMES))
def test_puc19_agrees_with_biopython(puc19, label):
    """Site counts on a real plasmid must match Biopython's own search."""
    mine = len(find_sites(puc19, ENZYMES[label]))
    bio = len(getattr(R, REBASE[label]).search(Seq(puc19), linear=True))
    assert mine == bio


# --------------------------------------------------------------------------
# Bug found in validation: circular sequences
# --------------------------------------------------------------------------


def test_site_spanning_origin_is_found_when_circular(puc19):
    """A site straddling the start/end of a plasmid must not be missed.

    Regression: linear-only scanning reported a rotated pUC19 as having no
    EcoRI site, which would wrongly pass a plasmid as standard-compatible.
    """
    i = puc19.find("GAATTC")
    rotated = puc19[i + 3 :] + puc19[: i + 3]  # split the site across the ends
    assert len(find_sites(rotated, "GAATTC", circular=False)) == 0
    hits = find_sites(rotated, "GAATTC", circular=True)
    assert len(hits) == 1
    assert hits[0]["wraps"] is True
    assert len(R.EcoRI.search(Seq(rotated), linear=False)) == 1


def test_circular_mode_does_not_double_count(puc19):
    """Circular scanning must not report the same site twice."""
    for e in ("EcoRI", "BamHI", "XbaI", "PstI", "BsaI", "SapI"):
        assert len(find_sites(puc19, ENZYMES[e])) == len(
            find_sites(puc19, ENZYMES[e], circular=True)
        )


def test_check_standards_reports_topology(puc19):
    assert check_standards(puc19, ["RFC10"])["topology"] == "linear"
    assert check_standards(puc19, ["RFC10"], circular=True)["topology"] == "circular"


# --------------------------------------------------------------------------
# Real iGEM parts: known properties
# --------------------------------------------------------------------------


def test_j23100_has_two_nhei_sites_failing_rfc12():
    """Anderson promoters carry NheI sites: legal in RFC10, illegal in RFC12."""
    out = check_standards(J23100)["standards"]
    assert out["RFC10"]["compatible"]
    assert not out["RFC12"]["compatible"]
    nhei = [h for h in out["RFC12"]["illegal_sites"] if h["enzyme"] == "NheI"]
    assert len(nhei) == 2


def test_classic_parts_are_rfc10_compatible():
    """These are distributed BioBricks, so they must pass RFC10."""
    for seq in (J23100, B0034, B0015, E0040):
        assert check_standards(seq, ["RFC10"])["standards"]["RFC10"]["compatible"]


def test_e0040_has_minus_strand_bsai_site():
    """GFP mut3b carries GAGACC (BsaI, minus strand) and needs domestication
    before Type IIS assembly. Catching this requires both-strand scanning."""
    rep = check_standards(E0040, ["RFC1000"])["standards"]["RFC1000"]
    assert not rep["compatible"]
    bsai = [h for h in rep["illegal_sites"] if h["enzyme"] == "BsaI"]
    assert len(bsai) == 1
    assert bsai[0]["strand"] == "-"
    assert E0040[bsai[0]["start"] - 1 : bsai[0]["end"]] == "GAGACC"


# --------------------------------------------------------------------------
# Bug found in validation: tandem stop codons
# --------------------------------------------------------------------------


def test_tandem_stop_is_not_reported_as_internal_stop():
    """Regression: E0040 ends in TAA TAA, deliberate read-through insurance.
    Reporting that as an internal stop was a false alarm."""
    cds = screen_sequence(E0040, is_cds=True)["cds_check"]
    assert cds["internal_stop_codons"] == []
    assert cds["tandem_stop_codons"] == 2
    assert cds["issues"] == []


def test_genuine_internal_stop_still_flagged():
    """The tandem-stop fix must not mask a real truncating stop."""
    cds = screen_sequence("ATG" + "AAA" * 3 + "TGA" + "AAA" * 3 + "TAATAA", is_cds=True)[
        "cds_check"
    ]
    assert len(cds["internal_stop_codons"]) == 1
    assert cds["tandem_stop_codons"] == 2
    assert cds["issues"]


# --------------------------------------------------------------------------
# End-to-end assembly against a hand-computed length
# --------------------------------------------------------------------------


def test_full_expression_construct_assembly():
    out = assemble_rfc10(
        [
            PartSeq("BBa_J23100", J23100),
            PartSeq("BBa_B0034", B0034),
            PartSeq("BBa_E0040", E0040, is_cds=True),
            PartSeq("BBa_B0015", B0015),
        ]
    )
    expected = 22 + len(J23100) + 8 + len(B0034) + 6 + len(E0040) + 8 + len(B0015) + 21
    assert out["length_bp"] == expected == 961
    assert out["warnings"] == []

    comp = out["composite_sequence"]
    j = comp.find(B0034) + len(B0034)
    assert comp[j : j + 9] == "TACTAG" + "ATG"  # 6 bp scar keeps RBS-ATG spacing

    assert out["layout"][0]["start"] == 1
    assert out["layout"][-1]["end"] == out["length_bp"]
    for a, b in zip(out["layout"], out["layout"][1:]):
        assert b["start"] == a["end"] + 1


# --------------------------------------------------------------------------
# Bug found in validation: unreachable target Tm
# --------------------------------------------------------------------------


def test_warns_when_target_tm_unreachable():
    """GFP's AT-rich 3' end cannot reach 60 C within the length cap; the tool
    must say so rather than silently returning a colder primer."""
    res = design_biobrick_primers(E0040, is_cds=True, target_tm=60.0, padding="GTTT")
    assert res["reverse_primer"]["annealing_tm_c"] < 60.0
    assert any("reaches only" in n for n in res["notes"])


def test_primer_tails_are_correct_for_real_cds():
    res = design_biobrick_primers(E0040, is_cds=True, padding="GTTT")
    fwd = res["forward_primer"]["sequence"]
    assert fwd.startswith("GTTTGAATTCGCGGCCGCTTCTAG")
    assert "TTCTAG" + "ATG" in fwd  # CDS prefix runs straight into the start codon
    assert res["reverse_primer"]["sequence"].startswith("GTTTCTGCAGCGGCCGCTACTAGTA")
