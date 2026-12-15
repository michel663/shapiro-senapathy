#!/usr/bin/env python3
"""
shapiro_senapathy.py — Shapiro & Senapathy (S&S) splice-site scores.

Implements, verbatim, the scoring scheme of:
  Shapiro MB, Senapathy P. RNA splice junctions of different classes of
  eukaryotes: sequence statistics and functional implications in gene
  expression. Nucleic Acids Research 1987;15(17):7155-7174.
  doi:10.1093/nar/15.17.7155

DONOR (5' splice site), 8 positions, -2..+6:
    score = 100 * (t - mint) / (maxt - mint)
Validation against the worked example given by the authors (p. 7158):
    primate subsequence AAGTGAGT -> t = 509, mint = 47, maxt = 595, score 84.3
    reproduced exactly by donor_score("AAGTGAGT", PRIMATE_DONOR).

ACCEPTOR (3' splice site), 15 positions, -14..+1:
    score = 100 * ((t1-l1)/(h1-l1) + (t2-l2)/(h2-l2)) / 2
    t1 = sum of the best 8 of the 10 percentages at the pyrimidine
         positions -13..-4
    t2 = sum of the 4 percentages at the CAGG positions -3, -2, -1, +1
    l1,h1,l2,h2 = corresponding lowest/highest possible sums
The authors additionally discard any 3' site carrying an AG within the ten
pyrimidine positions; has_ag_in_tract() implements that restriction.

Nucleotide percentage tables are transcribed from the paper:
  IMMUNOGLOBULIN  - Table 2 (n = 235 donor, 224 acceptor sites)
  PRIMATE         - Table 1 (n = 542 donor, 542 acceptor sites)
  TOTAL           - Table 1, total of the seven GENBANK categories
                    (n = 1446 donor, 1432 acceptor sites)
The authors score each gene with the subtable matching its class; for
immunoglobulin genes that is the IMMUNOGLOBULIN subtable.

Note (from the paper, p. 7172): across their mutant series the authors found
"no cutoff score that would separate active and inactive 5' splice sites".
S&S ranks sites; it does not predict their use.
"""
from __future__ import annotations

def _m(rows): return [dict(zip("ACGT", r)) for r in rows]

# ---- donor tables, positions -2,-1,+1,+2,+3,+4,+5,+6 ------------------------
IMMUNOGLOBULIN_DONOR = _m([(76,9,3,12),(6,12,79,3),(0,0,100,0),(0,0,0,100),
                           (62,5,30,3),(83,2,12,2),(11,4,77,8),(25,14,21,40)])
PRIMATE_DONOR        = _m([(58,13,15,15),(10,4,78,8),(0,0,100,0),(0,0,0,100),
                           (57,2,39,2),(71,8,12,9),(5,6,84,5),(16,15,22,47)])
TOTAL_DONOR          = _m([(56,13,14,17),(11,3,78,8),(0,0,100,0),(0,0,0,100),
                           (60,3,35,3),(69,9,12,11),(7,6,82,5),(14,14,19,53)])

# ---- acceptor tables, positions -14..-1 then +1 -----------------------------
IMMUNOGLOBULIN_ACCEPTOR = _m([(9,29,19,43),(8,35,5,52),(7,29,7,57),(1,30,3,66),
                              (10,49,3,38),(7,40,7,46),(15,41,13,31),(18,30,6,46),
                              (2,49,3,46),(5,46,1,48),(24,20,28,28),(0,90,0,9),
                              (100,0,0,0),(0,0,100,0),(16,14,64,7)])
PRIMATE_ACCEPTOR        = _m([(9,31,15,45),(9,33,13,45),(7,31,11,51),(7,35,7,51),
                              (10,35,7,47),(10,35,11,44),(7,43,7,42),(9,41,8,42),
                              (6,39,6,48),(6,40,8,46),(23,29,23,24),(3,74,1,22),
                              (100,0,0,0),(0,0,100,0),(28,13,49,10)])
TOTAL_ACCEPTOR          = _m([(11,30,13,46),(12,32,12,44),(9,27,11,53),(8,29,11,51),
                              (11,30,10,49),(11,32,11,46),(10,38,9,44),(10,38,8,44),
                              (8,38,7,47),(8,35,7,49),(25,27,24,24),(4,72,1,23),
                              (100,0,0,0),(0,0,100,0),(26,14,50,9)])

_PY = range(1, 11)      # -13..-4
_CG = (11, 12, 13, 14)  # -3,-2,-1,+1

def donor_score(seq8: str, table=IMMUNOGLOBULIN_DONOR) -> float:
    """seq8: 8 nt spanning exon -2..-1 and intron +1..+6 (e.g. 'AGGTAAGC')."""
    s = seq8.upper()
    if len(s) != 8 or set(s) - set("ACGT"):
        raise ValueError("donor_score needs 8 unambiguous nucleotides, -2..+6")
    t = sum(table[i][s[i]] for i in range(8))
    lo = sum(min(d.values()) for d in table)
    hi = sum(max(d.values()) for d in table)
    return 100.0 * (t - lo) / (hi - lo)

def acceptor_score(seq15: str, table=IMMUNOGLOBULIN_ACCEPTOR) -> float:
    """seq15: 15 nt spanning intron -14..-1 and exon +1 (e.g. 'TGCCTTGCCTACAGG')."""
    s = seq15.upper()
    if len(s) != 15 or set(s) - set("ACGT"):
        raise ValueError("acceptor_score needs 15 unambiguous nucleotides, -14..+1")
    t1 = sum(sorted((table[i][s[i]] for i in _PY), reverse=True)[:8])
    l1 = sum(sorted(min(table[i].values()) for i in _PY)[:8])
    h1 = sum(sorted((max(table[i].values()) for i in _PY), reverse=True)[:8])
    t2 = sum(table[i][s[i]] for i in _CG)
    l2 = sum(min(table[i].values()) for i in _CG)
    h2 = sum(max(table[i].values()) for i in _CG)
    return 100.0 * ((t1 - l1) / (h1 - l1) + (t2 - l2) / (h2 - l2)) / 2.0

def has_ag_in_tract(seq15: str) -> bool:
    """Authors' restriction: an AG within the ten pyrimidine positions -13..-4."""
    return "AG" in seq15.upper()[1:11]

def _self_test() -> None:
    lo = sum(min(d.values()) for d in PRIMATE_DONOR)
    hi = sum(max(d.values()) for d in PRIMATE_DONOR)
    assert (lo, hi) == (47, 595), (lo, hi)
    assert abs(donor_score("AAGTGAGT", PRIMATE_DONOR) - 84.3) < 0.05
    print("self-test OK: primate mint=47 maxt=595, AAGTGAGT = %.1f"
          % donor_score("AAGTGAGT", PRIMATE_DONOR))

if __name__ == "__main__":
    import sys
    if len(sys.argv) == 1:
        _self_test()
    else:
        for s in sys.argv[1:]:
            if len(s) == 8:
                print("%s\tdonor\t%.1f" % (s, donor_score(s)))
            elif len(s) == 15:
                print("%s\tacceptor\t%.1f%s" % (s, acceptor_score(s),
                      "\tAG in tract - site discarded by the authors' rule"
                      if has_ag_in_tract(s) else ""))
            else:
                print("%s\tskipped (need 8 nt donor or 15 nt acceptor)" % s)
