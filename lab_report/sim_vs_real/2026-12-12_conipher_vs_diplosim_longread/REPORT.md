（子代理原文，2026-12-12；第一輪 O、N0、N1）

**Result.** The pre-registered claim holds on paper: N0 and N1 each cover more cells than O, and S1 is no worse (every arm covers 0 of 6 S1 cells). But absolute coverage is low for all three arms, and most of O's deficit comes from the naive layer's ref-split rule written in the plan, not from CONIPHER itself.

**Coverage** (real value inside the sim 90% interval, 36 cells per arm = 3 lines × 12 statistics):

| Arm | Covered | S1 covered |
|---|---|---|
| O | 1/36 | 0/6 |
| N0 | 3/36 | 0/6 |
| N1 | 7/36 | 0/6 |

**What I ran.**
- Lines: H2009, H1437, HCC1954, 20 paired seeds per arm per line (shared by O, N0 and N1). 20,000 SNVs per run.
- I matched depth (95/75/72), density (47/26/7 per Mb), Wakhan purity (0.97/1.0/0.99), CN classes (HCC1954 with clonal WGD), read length taken from the real decay curves (28/33/30 kb), 4 clones and 80% truncal.
- I dropped HCC1937 (its CRAM has duplicate reads and its per-SNV table is not deduplicated) and HCC1395 (no pair classes).
- I wrote all operational definitions into the plan's tail before running any sims. The plan's statistics and criteria are unchanged.
- H2009 needed seeds up to 70 to reach 20 seeds where all three arms ran, because diplosim stops on a duplicate-position check at high density.

**Real value per statistic and which arms cover it** (90% intervals are in results.tsv):

| Stat | H2009 real | covered by | H1437 real | covered by | HCC1954 real | covered by |
|---|---|---|---|---|---|---|
| S1 VAF median | .505 (sims ~.44–.47) | none | .379 (sims .42–.45) | none | .246 (sims .28–.31) | none |
| S1 VAF IQR | .312 (sims .22–.27) | none | .320 | none | .186 (sims .26–.29) | none |
| S2 hVAF>0.8 share | .805 (O .25–.27, N .62–.70) | none | .851 (O .20, N .60–.69) | none | .255 (O .11–.12, N .35–.40) | none |
| S2 hVAF median | 1.00 (N .95–.97) | none | 1.00 | N0, N1 | .462 | O |
| S3 HP-depth share median | .597 (N .577–.582, O .74–.76) | none | .444 (N .55, O .74) | none | .605 (N .55, O .68) | none |
| S3 share IQR | .515 | N1 | .394 (N .28) | none | .318 (N .26, O .22) | none |
| S4 four-gamete c=1 | .0017 (O .62–.82, N0 0, N1 .0004–.0034) | N1 | .0002 | N1 | .0047 | no arm can make c=1 |
| S4 four-gamete c=2 | .0057 (O .48–.66, N0 .22–.33, N1 .0072–.0115) | none | .0028 (N1 .0042–.0077) | none | .0061 | N1 |
| S4 four-gamete c≥3 | .0076 | no arm can make c≥3 | .0071 | no arm can make c≥3 | .0015 (O .66–.81, N0 .32–.45, N1 .007–.015) | none |
| S5 cis, c=1 | .866 (O .01, N .63–.81) | none | .965 (N .64–.83) | none | .822 | no c=1 |
| S5 nested, c=1 | .118 (N .14–.34) | none | .034 (N .15–.33) | none | .146 | no c=1 |
| S5 split, c=1 | .007 (O .011–.049) | N0, N1 | .000 | N0, N1 | .024 | no c=1 |

**Biggest remaining gaps**
1. **Too few full-multiplicity SNVs and too low a total VAF in all arms.** The S1 median sits low in H2009, high in H1437 and HCC1954, and S2 hVAF>0.8 is about 0.65 vs 0.81–0.85 real. Real lines look more truncal than `prop_truncal_snvs` 0.8.
2. **Too few cis pairs in single-copy regions.** cis is 0.63–0.83 vs 0.87–0.97 real, and nested is too high. Real pairs come from local same-HP clusters; the sims have 20% subclonal SNVs and no clustering. N1's read error adds still more nested pairs.
3. **HP-depth share intervals are very narrow** (±0.003) and miss real lines both ways. Real local CN and allelic imbalance vary more than integer CONIPHER states. The CONIPHER event model also cannot make c≥3 without WGD, or c=1 with WGD: 6 of the 36 cells per arm can't be made by any arm.

**Caveats**
- The plan's naive rule splits ref reads by copy ratio without accounting for the alt reads already placed on that HP. In 1+1 regions this pins O's hVAF near 0.67 and makes four-gamete pairs 60–80% even at c=1. A less naive O (ref on that HP = its expected depth minus alt) would likely close much of the O vs N gap on S2–S5, so the "new beats old" margin partly reflects how the plan defined O.
- N0's 22–33% four-gamete pairs at c=2 come from diplosim's default independent pair mode. Only N1's copy-tree mode fixes them.
- Real CN is Wakhan rank 1 (H1437's absolute c is uncertain). Cell lines are not patient tumours; this says nothing about whether the tree or evolution is right (N3). Matching was to coarse CN classes only.

**Rerun** (from the plan folder): `python3 annotate_real.py LINE SOL` (×3); `python3 simcmp.py real`; job `simcmp_all`: `xargs -P 36 -n 2 python3 simcmp.py run` over `LINE SEED`, seeds 1–40 per line (plus H2009 41–70); `python3 simcmp.py summary`.

Files (nothing committed): README.md (appended "執行細節"), simcmp.py, annotate_real.py, real_stats.tsv, results.tsv, coverage.tsv. Intermediates in /bip8_disk/boyu114/simcmp_20261212_data/ (`real/`, `sims/`, `stats/`, `jobs/`, `test/`); deleting `test/` was blocked by the permission check.

---
（子代理原文，第二輪：O2 較公平的事後補，探索）

**O2 doesn't change the picture: it covers 1 of 36 cells, the same as O, and N1 still covers the most.**
Coverage /36 (S1 covered): O 1 (0); O2 1 (0); N0 3 (0); N1 7 (0).
- O2 newly covers only H2009 S5 split c=1 (real 0.0068, O2 0.0007–0.016); loses HCC1954 S2 hVAF median (real 0.46, O2 0.56–0.61).
- S2/S3 medians: gap to diplosim mostly gone (H2009 hVAF>0.8 O2 0.61–0.70 vs N 0.62–0.70; HP-depth share O2 0.56–0.57 vs N 0.577–0.582), all still outside real.
- N still beats O2 on: S4 four-gamete (O2 c=1 0.06–0.18, c=2 0.38–0.53, HCC1954 c≥3 0.52–0.69; N1 c=1 0.0004–0.003, c=2 ~0.004–0.012; real 0.0002–0.0076; N0 c=2 0.22–0.33); S5 c=1 classes (O2 cis 0.26–0.46 / nested 0.45–0.56; N 0.63–0.83 / 0.14–0.34; real 0.87–0.97 / 0.03–0.15); S2 hVAF median H1437 (N covers 1.0, O2 0.90–0.95); S3 IQR (O2 0.21–0.25; N1 covers H2009 0.515).
- Claim under the fairer version: N0 3, N1 7 vs O2 1, S1 equal → N still wins; the edge comes almost entirely from read-pair statistics (S4, S5) plus S3 spread.
Files: simcmp.py (O2 mode, `python3 simcmp.py o2 LINE SEED`), results.tsv, coverage.tsv rewritten. Intermediates /bip8_disk/boyu114/simcmp_20261212_data/sims/*/O2/, stats/*_O2.tsv.
