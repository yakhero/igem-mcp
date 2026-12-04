"""Assembly-standard definitions and compatibility checking.

Site lists for RFC10/12/21/23/25/1000 follow the iGEM Registry's own
compatibility definitions. MoClo and BsmBI entries are extras for Golden Gate
users. Every site is searched on both strands, so non-palindromic Type IIS
sites are caught in either orientation.
"""

from __future__ import annotations

import re

from Bio.Seq import Seq

ENZYMES: dict[str, str] = {
    "EcoRI": "GAATTC",
    "XbaI": "TCTAGA",
    "SpeI": "ACTAGT",
    "PstI": "CTGCAG",
    "NotI": "GCGGCCGC",
    "NheI": "GCTAGC",
    "NgoMIV": "GCCGGC",
    "AgeI": "ACCGGT",
    "BglII": "AGATCT",
    "BamHI": "GGATCC",
    "XhoI": "CTCGAG",
    "BsaI": "GGTCTC",
    "SapI": "GCTCTTC",
    "BbsI/BpiI": "GAAGAC",
    "BsmBI/Esp3I": "CGTCTC",
}

STANDARDS: dict[str, dict] = {
    "RFC10": {
        "label": "BioBrick (RFC10) - the classic iGEM standard",
        "enzymes": ["EcoRI", "XbaI", "SpeI", "PstI", "NotI"],
    },
    "RFC12": {
        "label": "BioBrick 2 (RFC12)",
        "enzymes": ["EcoRI", "XbaI", "SpeI", "PstI", "NotI", "NheI", "NgoMIV", "AgeI"],
    },
    "RFC21": {
        "label": "BglBrick (RFC21)",
        "enzymes": ["EcoRI", "BglII", "BamHI", "XhoI"],
    },
    "RFC23": {
        "label": "Silver / Biofusion (RFC23)",
        "enzymes": ["EcoRI", "XbaI", "SpeI", "PstI"],
    },
    "RFC25": {
        "label": "Freiburg (RFC25)",
        "enzymes": ["EcoRI", "XbaI", "SpeI", "PstI", "NgoMIV", "AgeI"],
    },
    "RFC1000": {
        "label": "iGEM Type IIS (RFC1000) - BsaI + SapI",
        "enzymes": ["BsaI", "SapI"],
    },
    "MoClo": {
        "label": "MoClo / Golden Gate (BsaI + BbsI) - not an iGEM RFC",
        "enzymes": ["BsaI", "BbsI/BpiI"],
    },
    "BsmBI": {
        "label": "Golden Gate with BsmBI/Esp3I - not an iGEM RFC",
        "enzymes": ["BsmBI/Esp3I"],
    },
}

# RFC10 prefix/suffix and scars (Knight, BBF RFC 10).
RFC10_PREFIX = "GAATTCGCGGCCGCTTCTAGAG"
RFC10_PREFIX_CDS = "GAATTCGCGGCCGCTTCTAG"  # shortened so RBS-ATG spacing is kept
RFC10_SUFFIX = "TACTAGTAGCGGCCGCTGCAG"
RFC10_SCAR = "TACTAGAG"
RFC10_SCAR_BEFORE_CDS = "TACTAG"

_DNA_RE = re.compile(r"^[ACGTN]*$")


def clean_dna(seq: str) -> str:
    """Strip whitespace, digits and FASTA headers; uppercase; validate."""
    lines = [ln for ln in seq.strip().splitlines() if not ln.startswith(">")]
    s = re.sub(r"[\s\d]", "", "".join(lines)).upper().replace("U", "T")
    if not _DNA_RE.match(s):
        bad = sorted(set(re.sub(r"[ACGTN]", "", s)))
        raise ValueError(f"Sequence contains non-DNA characters: {''.join(bad)}")
    if not s:
        raise ValueError("Sequence is empty.")
    return s


def revcomp(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def find_sites(seq: str, site: str, circular: bool = False) -> list[dict]:
    """All occurrences of a recognition site on both strands (1-based coords).

    With circular=True the sequence is treated as a closed plasmid, so sites
    spanning the arbitrary start/end junction are found too. Those are reported
    with wraps=True and an end coordinate past the sequence length.
    """
    n = len(seq)
    # Extend by (len(site) - 1) so a site straddling the junction is visible.
    haystack = seq + seq[: len(site) - 1] if circular and n >= len(site) else seq

    hits = []
    rc = revcomp(site)
    for strand, motif in (("+", site), ("-", rc)):
        if strand == "-" and rc == site:
            continue  # palindrome: already counted on the + strand
        start = 0
        while True:
            i = haystack.find(motif, start)
            if i < 0 or i >= n:  # a match starting past the original end is a duplicate
                break
            hit = {"start": i + 1, "end": i + len(motif), "strand": strand}
            if hit["end"] > n:
                hit["wraps"] = True
            hits.append(hit)
            start = i + 1
    return sorted(hits, key=lambda h: h["start"])


def check_standards(
    seq: str, standards: list[str] | None = None, circular: bool = False
) -> dict:
    """Check a sequence against assembly standards; per-standard verdicts.

    Set circular=True for a whole plasmid, so sites spanning the sequence's
    arbitrary start/end junction are not missed.
    """
    seq = clean_dna(seq)
    wanted = standards or list(STANDARDS)
    unknown = [s for s in wanted if s not in STANDARDS]
    if unknown:
        raise ValueError(f"Unknown standard(s): {unknown}. Known: {list(STANDARDS)}")
    out: dict = {"length_bp": len(seq), "topology": "circular" if circular else "linear", "standards": {}}
    for name in wanted:
        std = STANDARDS[name]
        found = []
        for enz in std["enzymes"]:
            for hit in find_sites(seq, ENZYMES[enz], circular=circular):
                found.append({"enzyme": enz, "site": ENZYMES[enz], **hit})
        found.sort(key=lambda h: h["start"])
        out["standards"][name] = {
            "label": std["label"],
            "compatible": not found,
            "illegal_sites": found,
        }
    out["summary"] = {
        k: ("compatible" if v["compatible"] else f"{len(v['illegal_sites'])} illegal site(s)")
        for k, v in out["standards"].items()
    }
    return out
