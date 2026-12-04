"""Offline tests. Ground truth comes from published iGEM/BBF RFC definitions."""

import pytest

from igem_mcp.assembly import PartSeq, assemble_rfc10, design_biobrick_primers
from igem_mcp.screening import screen_sequence
from igem_mcp.standards import check_standards, clean_dna, find_sites, revcomp

# Real Registry sequences (verified against api.registry.igem.org, Sept 2026).
B0034 = "AAAGAGGAGAAA"  # RBS, Elowitz
B0015 = (
    "CCAGGCATCAAATAAAACGAAAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGGTGAACGCTCTC"
    "TACTAGAGTCACACTGGCTCACCTTCGGGTGGGCCTTTCTGCGTTTATA"
)  # double terminator, 129 bp


def test_clean_dna_handles_fasta_and_noise():
    assert clean_dna(">my part\nAAAG AGG\nAGAAA\n") == B0034
    assert clean_dna("aaagaggagaaa") == B0034
    with pytest.raises(ValueError):
        clean_dna("ATGXYZ")
    with pytest.raises(ValueError):
        clean_dna("   ")


def test_revcomp():
    assert revcomp("GAATTC") == "GAATTC"  # palindrome
    assert revcomp("GGTCTC") == "GAGACC"  # BsaI, non-palindromic


def test_finds_sites_on_both_strands():
    # BsaI site present only as its reverse complement.
    hits = find_sites("AAAA" + "GAGACC" + "AAAA", "GGTCTC")
    assert len(hits) == 1
    assert hits[0]["strand"] == "-"
    assert hits[0]["start"] == 5


def test_known_clean_parts_are_rfc10_compatible():
    for seq in (B0034, B0015):
        rep = check_standards(seq, ["RFC10"])["standards"]["RFC10"]
        assert rep["compatible"], rep["illegal_sites"]


def test_detects_each_rfc10_enzyme():
    for site, enzyme in [
        ("GAATTC", "EcoRI"),
        ("TCTAGA", "XbaI"),
        ("ACTAGT", "SpeI"),
        ("CTGCAG", "PstI"),
        ("GCGGCCGC", "NotI"),
    ]:
        seq = "AAAAAAAA" + site + "AAAAAAAA"
        rep = check_standards(seq, ["RFC10"])["standards"]["RFC10"]
        assert not rep["compatible"]
        assert any(h["enzyme"] == enzyme for h in rep["illegal_sites"])


def test_standard_scoping_is_independent():
    # BglII is illegal in RFC21 but not in RFC10.
    seq = "AAAAAAAA" + "AGATCT" + "AAAAAAAA"
    out = check_standards(seq, ["RFC10", "RFC21"])["standards"]
    assert out["RFC10"]["compatible"]
    assert not out["RFC21"]["compatible"]


def test_unknown_standard_rejected():
    with pytest.raises(ValueError):
        check_standards(B0034, ["RFC999"])


def test_rfc10_assembly_scars_and_layout():
    out = assemble_rfc10(
        [PartSeq("B0034", B0034), PartSeq("gene", "ATG" + "AAA" * 10 + "TAA", is_cds=True)]
    )
    seq = out["composite_sequence"]
    assert seq.startswith("GAATTCGCGGCCGCTTCTAGAG")  # non-CDS prefix, first part is RBS
    assert seq.endswith("TACTAGTAGCGGCCGCTGCAG")
    assert "TACTAG" + "ATG" in seq  # short scar before the CDS
    assert out["warnings"] == []
    # Layout must tile the sequence exactly, with no gaps.
    assert out["layout"][0]["start"] == 1
    assert out["layout"][-1]["end"] == out["length_bp"] == len(seq)
    for a, b in zip(out["layout"], out["layout"][1:]):
        assert b["start"] == a["end"] + 1


def test_assembly_warns_on_illegal_site_in_part():
    out = assemble_rfc10([PartSeq("bad", "AAAA" + "GAATTC" + "AAAA")])
    assert out["warnings"]
    assert "EcoRI" in out["warnings"][0]


def test_primer_design_adds_tails_and_anneals():
    insert = "ATG" + "GCTAGCAAAGGCGAAGAACTGTTTACCGGCGTGGTG" * 3 + "TAA"
    res = design_biobrick_primers(insert, is_cds=True, padding="GTTT")
    fwd = res["forward_primer"]["sequence"]
    rev = res["reverse_primer"]["sequence"]
    assert fwd.startswith("GTTT" + "GAATTCGCGGCCGCTTCTAG")
    assert fwd.endswith(res["forward_primer"]["annealing_region"])
    assert res["forward_primer"]["annealing_region"] == insert[: len(res["forward_primer"]["annealing_region"])]
    # Reverse annealing region must match the reverse complement of the 3' end.
    rc = revcomp(insert)
    assert rc.startswith(res["reverse_primer"]["annealing_region"])
    assert rev.startswith("GTTT" + revcomp("TACTAGTAGCGGCCGCTGCAG"))
    assert 55 <= res["forward_primer"]["annealing_tm_c"] <= 70
    # NheI site in the insert is legal in RFC10 but must not crash anything.
    assert isinstance(res["notes"], list)


def test_primer_design_rejects_short_input():
    with pytest.raises(ValueError):
        design_biobrick_primers(B0034)


def test_screen_flags_cds_problems():
    rep = screen_sequence("ATG" + "AAA" * 5 + "TGA" + "AAA" * 5 + "TAA", is_cds=True)
    cds = rep["cds_check"]
    assert cds["is_multiple_of_3"]
    assert cds["starts_with_atg"]
    assert cds["ends_with_stop"]
    assert len(cds["internal_stop_codons"]) == 1
    assert cds["internal_stop_codons"][0]["codon_number"] == 7


def test_screen_flags_frame_and_homopolymer():
    rep = screen_sequence("ATGAAAA" + "A" * 12, is_cds=True)
    assert not rep["cds_check"]["is_multiple_of_3"]
    assert rep["homopolymer_runs"]
    assert rep["flags"]


def test_screen_clean_sequence_has_no_flags():
    balanced = "ATGCATGCAGTCAGTTGACCAGTCAGATCGGACTGACTGATCGTAGCTGAC"
    rep = screen_sequence(balanced)
    assert rep["verdict"] == "clean", rep["flags"]


def test_screen_detects_direct_repeats():
    unit = "ACGTTGCATGCAAGCTTGCA"  # 20 bp
    rep = screen_sequence(unit + "TTTTCCCCAAAAGGGG" + unit)
    assert rep["direct_repeats_20bp"]
