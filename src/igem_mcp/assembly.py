"""RFC10 assembly simulation and BioBrick primer design (offline)."""

from __future__ import annotations

from dataclasses import dataclass

from Bio.SeqUtils import MeltingTemp as mt

from .standards import (
    RFC10_PREFIX,
    RFC10_PREFIX_CDS,
    RFC10_SCAR,
    RFC10_SCAR_BEFORE_CDS,
    RFC10_SUFFIX,
    check_standards,
    clean_dna,
    revcomp,
)


@dataclass
class PartSeq:
    name: str
    sequence: str
    is_cds: bool = False


def assemble_rfc10(parts: list[PartSeq], add_prefix_suffix: bool = True) -> dict:
    """Simulate RFC10 standard assembly of parts in order, with correct scars.

    A part flagged is_cds gets the short 6 bp scar (TACTAG) in front of it so
    RBS-to-ATG spacing is preserved; other junctions get the 8 bp TACTAGAG.
    """
    if not parts:
        raise ValueError("Provide at least one part.")

    pieces: list[str] = []
    layout: list[dict] = []
    pos = 0

    def add(seg: str, label: str, kind: str) -> None:
        nonlocal pos
        pieces.append(seg)
        layout.append(
            {"label": label, "kind": kind, "start": pos + 1, "end": pos + len(seg)}
        )
        pos += len(seg)

    if add_prefix_suffix:
        head = RFC10_PREFIX_CDS if parts[0].is_cds else RFC10_PREFIX
        add(head, "RFC10 prefix", "prefix")

    for i, p in enumerate(parts):
        if i > 0:
            scar = RFC10_SCAR_BEFORE_CDS if p.is_cds else RFC10_SCAR
            add(scar, f"scar ({len(scar)} bp)", "scar")
        add(clean_dna(p.sequence), p.name, "part")

    if add_prefix_suffix:
        add(RFC10_SUFFIX, "RFC10 suffix", "suffix")

    # Illegal sites inside the parts are what break the assembly; the
    # prefix, suffix and scars legitimately contain or flank such sites.
    warnings: list[str] = []
    for p in parts:
        rep = check_standards(p.sequence, ["RFC10"])["standards"]["RFC10"]
        if not rep["compatible"]:
            sites = ", ".join(
                f"{h['enzyme']}@{h['start']}" for h in rep["illegal_sites"]
            )
            warnings.append(
                f"{p.name} is NOT RFC10-compatible ({sites}); this assembly would fail."
            )

    return {
        "composite_sequence": "".join(pieces),
        "length_bp": pos,
        "layout": layout,
        "warnings": warnings,
    }


def _tm(seq: str) -> float:
    return round(mt.Tm_NN(seq, Na=50, dnac1=250, dnac2=0), 1)


def _gc(seq: str) -> float:
    return round(100 * (seq.count("G") + seq.count("C")) / max(len(seq), 1), 1)


def _anneal(seq: str, target_tm: float, min_len: int, max_len: int) -> str:
    """Shortest 5'-anchored prefix of seq reaching target_tm."""
    for n in range(min_len, min(max_len, len(seq)) + 1):
        if _tm(seq[:n]) >= target_tm:
            return seq[:n]
    return seq[: min(max_len, len(seq))]


def design_biobrick_primers(
    sequence: str,
    is_cds: bool = False,
    target_tm: float = 60.0,
    padding: str = "",
) -> dict:
    """Primers that amplify a sequence and add RFC10 prefix/suffix tails.

    Annealing regions are sized to reach target_tm (Biopython Tm_NN, 50 mM Na+,
    250 nM primer). `padding` adds 5' bases so EcoRI/PstI can cut efficiently
    near the end of the PCR product.
    """
    seq = clean_dna(sequence)
    if len(seq) < 40:
        raise ValueError(
            "Sequence is under 40 bp; order it as an annealed oligo pair rather "
            "than amplifying it."
        )
    pad = clean_dna(padding) if padding else ""

    fwd_anneal = _anneal(seq, target_tm, 18, 35)
    rev_anneal = _anneal(revcomp(seq), target_tm, 18, 35)
    head = RFC10_PREFIX_CDS if is_cds else RFC10_PREFIX

    fwd = pad + head + fwd_anneal
    rev = pad + revcomp(RFC10_SUFFIX) + rev_anneal

    notes: list[str] = []
    for label, a in (("Forward", fwd_anneal), ("Reverse", rev_anneal)):
        if _tm(a) < target_tm - 0.5:
            notes.append(
                f"{label} annealing region reaches only {_tm(a)} C against a "
                f"{target_tm} C target, even at the {len(a)} nt cap - this region "
                "is too AT-rich. Lower the annealing temperature of the PCR "
                "accordingly, or extend it manually."
            )
        if not a.endswith(("G", "C")):
            notes.append(f"{label} annealing region lacks a 3' G/C clamp.")
        g = _gc(a)
        if g < 40 or g > 60:
            notes.append(f"{label} annealing GC is {g}% (40-60% is preferred).")
    if abs(_tm(fwd_anneal) - _tm(rev_anneal)) > 3:
        notes.append("Annealing Tms differ by more than 3 C; adjust lengths.")
    if not pad:
        notes.append(
            "No 5' padding. EcoRI and PstI cut poorly at the very end of a PCR "
            "product - add 4-6 bases via the padding argument if you will digest it."
        )
    rfc = check_standards(seq, ["RFC10"])["standards"]["RFC10"]
    if not rfc["compatible"]:
        sites = ", ".join(f"{h['enzyme']}@{h['start']}" for h in rfc["illegal_sites"])
        notes.append(
            f"Insert contains RFC10-illegal sites ({sites}). Remove them by silent "
            "mutation before BioBrick assembly, or use a Type IIS standard instead."
        )

    return {
        "forward_primer": {
            "sequence": fwd,
            "length": len(fwd),
            "annealing_region": fwd_anneal,
            "annealing_tm_c": _tm(fwd_anneal),
            "annealing_gc_percent": _gc(fwd_anneal),
        },
        "reverse_primer": {
            "sequence": rev,
            "length": len(rev),
            "annealing_region": rev_anneal,
            "annealing_tm_c": _tm(rev_anneal),
            "annealing_gc_percent": _gc(rev_anneal),
        },
        "product_length_bp": len(pad) * 2 + len(head) + len(seq) + len(RFC10_SUFFIX),
        "notes": notes,
    }
