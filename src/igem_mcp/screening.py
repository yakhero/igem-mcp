"""Quick synthesis-readiness screen for a candidate part sequence.

This flags the things that most often get an iGEM part rejected by a synthesis
vendor or that make a construct behave badly. It is a first-pass screen, not a
substitute for a vendor's own complexity check.
"""

from __future__ import annotations

from .standards import check_standards, clean_dna

STOPS = {"TAA", "TAG", "TGA"}


def _gc(seq: str) -> float:
    return round(100 * (seq.count("G") + seq.count("C")) / max(len(seq), 1), 1)


def _gc_windows(seq: str, window: int = 50, low: float = 25.0, high: float = 75.0) -> list[dict]:
    """Windows with extreme GC, merged into runs."""
    if len(seq) < window:
        return []
    flagged: list[dict] = []
    for i in range(0, len(seq) - window + 1):
        g = _gc(seq[i : i + window])
        if g < low or g > high:
            kind = "low" if g < low else "high"
            if flagged and flagged[-1]["kind"] == kind and i + 1 <= flagged[-1]["end"]:
                flagged[-1]["end"] = i + window
                flagged[-1]["extreme_gc_percent"] = (
                    min(flagged[-1]["extreme_gc_percent"], g)
                    if kind == "low"
                    else max(flagged[-1]["extreme_gc_percent"], g)
                )
            else:
                flagged.append(
                    {"kind": kind, "start": i + 1, "end": i + window, "extreme_gc_percent": g}
                )
    return flagged


def _homopolymers(seq: str, min_len: int = 8) -> list[dict]:
    runs: list[dict] = []
    i = 0
    while i < len(seq):
        j = i
        while j + 1 < len(seq) and seq[j + 1] == seq[i]:
            j += 1
        if j - i + 1 >= min_len:
            runs.append(
                {"base": seq[i], "length": j - i + 1, "start": i + 1, "end": j + 1}
            )
        i = j + 1
    return runs


def _repeats(seq: str, k: int = 20) -> list[dict]:
    """Exact direct repeats of length k that occur more than once."""
    seen: dict[str, int] = {}
    out: list[dict] = []
    reported: set[str] = set()
    for i in range(len(seq) - k + 1):
        kmer = seq[i : i + k]
        if kmer in seen:
            if kmer not in reported:
                out.append(
                    {"length": k, "first_start": seen[kmer] + 1, "repeat_start": i + 1}
                )
                reported.add(kmer)
        else:
            seen[kmer] = i
    return out[:10]


def _cds_report(seq: str) -> dict:
    rep: dict = {"is_multiple_of_3": len(seq) % 3 == 0, "issues": []}
    if not rep["is_multiple_of_3"]:
        rep["issues"].append(f"Length {len(seq)} bp is not a multiple of 3.")
        return rep
    codons = [seq[i : i + 3] for i in range(0, len(seq), 3)]
    rep["starts_with_atg"] = codons[0] == "ATG"
    if not rep["starts_with_atg"]:
        rep["issues"].append(f"First codon is {codons[0]}, not ATG.")
    rep["ends_with_stop"] = codons[-1] in STOPS
    if not rep["ends_with_stop"]:
        rep["issues"].append(f"Last codon is {codons[-1]}, not a stop codon.")
    # A trailing run of stop codons (e.g. ...TAA TAA) is a deliberate tandem
    # stop, standard practice in iGEM parts - not an internal stop.
    tail = len(codons)
    while tail > 0 and codons[tail - 1] in STOPS:
        tail -= 1
    trailing_stops = len(codons) - tail
    rep["tandem_stop_codons"] = trailing_stops
    if trailing_stops > 1:
        rep["notes"] = [
            f"Ends in {trailing_stops} consecutive stop codons (tandem stop) - "
            "deliberate read-through insurance, not a defect."
        ]

    internal = [
        {"codon": c, "codon_number": n + 1, "position": n * 3 + 1}
        for n, c in enumerate(codons[:tail])
        if c in STOPS
    ]
    rep["internal_stop_codons"] = internal
    if internal:
        rep["issues"].append(
            f"{len(internal)} internal stop codon(s) truncating the protein; "
            f"first at codon {internal[0]['codon_number']}."
        )
    return rep


def screen_sequence(
    sequence: str, is_cds: bool = False, circular: bool = False
) -> dict:
    """Screen a sequence for synthesis and assembly problems."""
    seq = clean_dna(sequence)
    std = check_standards(seq, ["RFC10", "RFC1000"], circular=circular)

    gc_windows = _gc_windows(seq)
    homo = _homopolymers(seq)
    reps = _repeats(seq)

    report: dict = {
        "length_bp": len(seq),
        "topology": "circular" if circular else "linear",
        "gc_percent": _gc(seq),
        "ambiguous_n_count": seq.count("N"),
        "assembly_standards": std["summary"],
        "illegal_sites": {
            k: v["illegal_sites"] for k, v in std["standards"].items() if v["illegal_sites"]
        },
        "extreme_gc_windows": gc_windows,
        "homopolymer_runs": homo,
        "direct_repeats_20bp": reps,
    }
    if is_cds:
        report["cds_check"] = _cds_report(seq)

    flags: list[str] = []
    g = report["gc_percent"]
    if g < 30 or g > 70:
        flags.append(f"Overall GC is {g}% - vendors often struggle outside 30-70%.")
    if seq.count("N"):
        flags.append(f"{seq.count('N')} ambiguous N base(s) - resolve before ordering.")
    if gc_windows:
        flags.append(f"{len(gc_windows)} local GC-extreme region(s) may be hard to synthesise.")
    if homo:
        worst = max(homo, key=lambda h: h["length"])
        flags.append(
            f"Homopolymer run of {worst['length']}x{worst['base']} at {worst['start']} "
            "- a common synthesis and sequencing failure point."
        )
    if reps:
        flags.append(f"{len(reps)} direct repeat(s) of 20 bp or more - these can cause recombination.")
    for name, rep in std["standards"].items():
        if not rep["compatible"]:
            flags.append(f"Not {name}-compatible: {len(rep['illegal_sites'])} illegal site(s).")
    if is_cds:
        flags.extend(report["cds_check"]["issues"])

    report["flags"] = flags
    report["verdict"] = "clean" if not flags else f"{len(flags)} issue(s) to review"
    return report
