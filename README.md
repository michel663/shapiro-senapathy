# shapiro_senapathy.py

A dependency-free Python implementation of the Shapiro-Senapathy (S&S) splice-site
score, written for the analysis of the human IGHG1-IGHG4 and IGHGP constant-region
exons.

## Algorithm

Implemented exactly as published in:

> Shapiro MB, Senapathy P. RNA splice junctions of different classes of eukaryotes:
> sequence statistics and functional implications in gene expression.
> *Nucleic Acids Research* 1987;15(17):7155-7174.
> doi:[10.1093/nar/15.17.7155](https://doi.org/10.1093/nar/15.17.7155)

- **Donor sites**: 8 positions, -2 to +6, `score = 100 (t - t_min)/(t_max - t_min)`.
- **Acceptor sites**: 15 positions, -14 to +1,
  `score = 100 [(t1-l1)/(h1-l1) + (t2-l2)/(h2-l2)] / 2`, where `t1` is the sum of the
  best 8 of the 10 percentages at positions -13 to -4 and `t2` the sum at -3, -2, -1, +1.
- The authors' restriction discarding any 3' site carrying an AG within the ten
  pyrimidine positions is provided as `has_ag_in_tract()`.

Note the donor window is **8 positions, not 9**. Several widely used implementations
score position -3 as well; their values are not comparable with those produced here.

## Nucleotide percentage tables

Transcribed from the original publication:

| Constant | Source | n (donor / acceptor) |
|---|---|---|
| `IMMUNOGLOBULIN_*` | Table 2, immunoglobulin subtable | 235 / 224 |
| `PRIMATE_*` | Table 1, primate subtable | 542 / 542 |
| `TOTAL_*` | Table 1, total of the seven GENBANK categories | 1446 / 1432 |

The authors score each gene with the subtable matching its class; for immunoglobulin
genes that is the immunoglobulin subtable.

## Validation

`python shapiro_senapathy.py` runs a self-test that reproduces the worked example
given by the original authors (primate donor `AAGTGAGT`: t = 509, t_min = 47,
t_max = 595, score 84.3).

## Usage

```python
from shapiro_senapathy import donor_score, acceptor_score, has_ag_in_tract
donor_score("AGGTAAGC")                      # 95.6, immunoglobulin table
acceptor_score("TGCCTTGCCTACAGG")            # 84.4
```

From the command line, 8-nt arguments are scored as donors and 15-nt as acceptors:

```
python shapiro_senapathy.py AGGTAAGC TGCCTTGCCTACAGG
```

## Interpretation

S&S scores rank splice sites; they do not predict whether a site is used. The original
authors reported no cutoff separating active from inactive donors, and in a reference
set of annotated human introns roughly 9% of authentic donor sites score below 70.
Scores are therefore best compared between homologous sites rather than against a
threshold.

## License

MIT. The percentage tables are factual data transcribed from the publication cited
above, which should be cited in any work using this code.
