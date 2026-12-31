# Thirty visits on a rational orbital grid

Partial result for [PC-91063](https://github.com/OpenRSI-Foundation/physics-commons/issues/9425), by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions of 50% each.

Read [proof.pdf](proof.pdf) or [proof.md](proof.md). On schedules with all pairwise differences rational in turns, the minimum is 30, attained uniquely up to translation and permutation in the prescribed window. This argument leaves the unrestricted minimum undetermined.

The actual times, measured in reference orbital periods relative to the first visit, are the following integers divided by 30.

```
0 3 6 9 10 12 13 15 16 18 19 20 21 22 23
24 25 26 27 28 29 31 32 34 35 37 38 41 44 47
```

## Revision of equation (5)

The [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/14353#issuecomment-8212145815) pointed out that the original Section 4 had discarded a root of unity when $49\mid D$. The revised proof keeps it until a polynomial with at most four nonzero coefficients is shown to vanish identically. Section 4 also spells out the final norm comparison. The notation for the residue argument in Section 6 has been repaired.

Run `python3 -B class_check.py` and compare [class_output.txt](class_output.txt). The examples test only the seventh-order step. They do not purport to satisfy the full moment system. The test evaluates the original seventh powers directly in a single cyclotomic field by integer polynomial division. It checks the reviewer's example, a second failure without the size bound, and examples with one, two and three factors of seven in the denominator. Deleting a visit and changing a weight while preserving the seventh powers exercise the two tests separately.

## Optional checks

Run `python3 -B check.py` using the Python standard library. We used Python 3.12.3. Compare [check_output.txt](check_output.txt).

The script checks norm thresholds and the prime powers for the last polygon exclusions, verifies all zero moments by integer polynomial division and checks the thirteen columns modulo 31. For rank, powers of 3 in the field of 31 elements replace powers of a primitive thirtieth root, with the time columns rescaled to use integer weights. A nonzero minor survives only if the original algebraic minor is nonzero. The final test checks all 262,144 lift patterns of the regular 30-gon modulo 31. A modular failure excludes exact zero. The actual survivor is checked separately by exact division.

The proof excludes arbitrary denominators analytically. No grid cutoff or sampling hypothesis is needed. Earlier drafts in the [selected technical excerpts](actions.jsonl) are superseded by the paper. See [log.md](log.md) for the research record.

Run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler to rebuild proof.pdf and create build/.
