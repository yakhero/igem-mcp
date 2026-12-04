#!/usr/bin/env python3
"""Why both-strand scanning matters: BBa_E0040 (GFP) carries a BsaI site on the
minus strand. A checker that scans only the plus strand reports this part as
Type IIS compatible, and the Golden Gate assembly then fails at the bench.

    python examples/demo_bsai_catch.py

Runs entirely offline.
"""

from igem_mcp.standards import ENZYMES, check_standards, find_sites, revcomp

# BBa_E0040 - GFP mut3b, one of the most-used coding sequences in the Registry.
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

BSAI = ENZYMES["BsaI"]

print("BBa_E0040 (GFP mut3b), 720 bp")
print(f"BsaI recognition site: {BSAI}   reverse complement: {revcomp(BSAI)}\n")

naive = E0040.count(BSAI)
print(f"Plus strand only (naive check):  {naive} BsaI site(s)  -> looks compatible")

hits = find_sites(E0040, BSAI)
print(f"Both strands (this server):      {len(hits)} BsaI site(s)")
for h in hits:
    context = E0040[max(0, h["start"] - 9) : h["end"] + 8]
    found = E0040[h["start"] - 1 : h["end"]]
    print(
        f"   position {h['start']}-{h['end']} on the {h['strand']} strand: "
        f"{found}  (in context ...{context}...)"
    )

rep = check_standards(E0040, ["RFC10", "RFC1000"])["standards"]
print()
for name, r in rep.items():
    verdict = "compatible" if r["compatible"] else "NOT compatible"
    print(f"{name:8} {verdict}")

print(
    "\nSo E0040 is a perfectly good BioBrick (RFC10) but needs domestication\n"
    "before any BsaI-based Type IIS or Golden Gate assembly. Miss this and the\n"
    "construct is cut mid-GFP during assembly."
)
