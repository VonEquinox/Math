# Certifying the 6-cube at 11-fold coverage after exempting a pair-vertex

For 28 real affine hyperplanes avoiding the origin, all other cube vertices except an arbitrary projective two-label cut q can be covered eleven times. Even when q may be hit without restriction, **27 do not suffice**. This strengthens the unpunctured count, not just the strict problem forbidding q.

## From a fresh checkout

Use Python 3.10+ (standard library) and GNU g++ with C++17; no optimizer and no network. Run:

    python3 reproduce.py --jobs 4

Keep compiler assertions enabled (do not use -DNDEBUG). An empty checkout contains only the sources, documentation and small reference summaries in expected/. The program regenerates its maximal-real-plane catalogue, all input cases and all individual certificates. It rejects pre-existing case records by default; use an explicitly fresh directory for independent reproduction. To resume a previously generated checkout use --resume.

The proof first checks the five-cycle constructive upper bound directly at all 64 vertices. It separately enumerates all genuine maximal real traces from elementary determinant bounds; this part was originally developed for the sibling Clifton–Huang investigation. The high search and low search use exact integer arithmetic. A reverse-order outer census cross-checks all 13 multiplicities against the raw three-layer counts of the seven unit column types. Eighteen deliberately feasible signed/marked instances test witness recovery at actual cube vertices. The human-readable proof is in PROOF_ZH.md. The expected end-of-audit totals are written in expected/original-audit.txt to help identify accidental changes or truncation.

No statement about every cube dimension, or about unrestricted hyperplane-cover conjectures, follows from this fixed-dimensional result.

The reference for the original almost-cover problem and the maximum-weight hyperplane classification is S. Das, V. Djaljapayan, Y.-c. R. Lin and W.-H. Yu, [Stability for Hyperplane Covers](https://doi.org/10.37236/12528), Electronic Journal of Combinatorics 33(4), P4.37 (2026), especially §4.1 for the six-dimensional gap. The free pair puncture analyzed here is a robustness strengthening, not the wording of their question. No prior-publication or peer-review claim is made for these results. For this fixed dimension, proof/check_real_catalogue.py also verifies the published maximum-weight characterization directly against the freshly generated exact real catalogue.

For the exact question that appears in the paper, an additional [one-page hand proof of f(6,11)=28](ORIGINAL_11_ONE_PAGE_ZH.md) is included. Four cyclic seven-label seeds give its unpunctured upper bound. The larger program is necessary here for the stronger claim that exempting a pair-vertex still does not save a plane; it is not presented as necessary to settle the simpler unpunctured problem.
