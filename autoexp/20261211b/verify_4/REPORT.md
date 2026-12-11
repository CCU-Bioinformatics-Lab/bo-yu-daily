# 子代理原文（verify_4：主幹加倍 mclust8 結果的獨立驗證，2026-12-11 20:07–20:15）

## Verdict: the counts are right, but the claim that HP is necessary for this result does not hold

All numbers reproduce exactly. Seg-state leakage does not explain the gain. The problem is the no-HP control F0m8, which is a strawman. Give the same clusterer total reads and cap multiplicity at the **major** copy number, which any allele-specific CN caller (ASCAT/Battenberg) provides, and it matches or beats F1m8 at 200×. On E5 200× it gets **47/60 one-to-one vs F1m8's 44/60**. HP keeps only a small edge at 100× and on the random trees.

Scratch files (my code, cluster outputs, logs) are in `/bip8_disk/boyu114/main_work/autoexp/20261211b/verify_4/work/`. Started 20:07, finished 20:15, 16 cores.

### 1. Recount from clusters + truth: confirmed
I re-implemented `strict.py`'s one-to-one rule and a cluster-level version of eval_grid's "pure". My cluster-level pure equals `score.tsv` for every config. I also re-ran `mclust8.py` on E5 c200 p0.9 (all 20 seeds) and c200 p0.7: the output is identical to the stored clusters (19/20 and 20/20 one-to-one).

| | F0b | F1 | F0m8 | F1m8 |
|---|---|---|---|---|
| E5 c200, one-to-one (p0.5 / p0.7 / p0.9) | 0 | 0 | 0 | 5 / 19 / 20 = **44/60** |
| E5 c200, pure subclones | 0 | 0 | 7/180 | **135/180** |
| E5 c100, one-to-one | 0 | 0 | 0 | 2 / 2 / 1 = **5/60** (pure 37/180) |
| cnwgd 200× (p0.7 / p0.9) | 1 / 0 | 0 / 0 | 1 / 1 | 6 / 7 = **13/40** |
| cnwgdL 200× (p0.7 / p0.9) | 1 / 0 | 1 / 3 | 0 / 0 | 6 / 7 = **13/40** |

On the random trees, pure is 41/120 and 42/120 for F1m8, against 21–23 (F0b), 0–24 (F1) and 36 (F0m8).

Caveat: the 44/60 is driven by purity. It is 39/40 at p0.7–0.9 and only 5/20 at p0.5.

### 2. Truth leakage in the seg_* columns: a real leak, but it does not drive the result
- **E5:** exactly 2 states per tree: (2,2 | 2,2, φ=0) and (2,2 | 1,2, φ=0.2).
  - φ=0.2 equals C4's CCF, which is fair.
  - Each tree has exactly 100 SNVs in the φ=0.2 state, all from C2/C3/C4 and never the trunk (0 of 10,000 trunk SNVs across 20 trees). This comes from diplosim's constant-multiplicity rule (`prevent_subclonal_cnas`, `diplosim/DECISIONS.md` 2026-12-11): subclonal events only land on positions of non-ancestral subclonal SNVs. A real caller's segment would also contain trunk SNVs, so "φ>0 ⇒ not trunk" is a leak a real caller would not give.
- **cnwgd / cnwgdL:** 15 and 21–22 states per tree, but all have φ=0 (clonal CN only). No state labels a clone.
- **Clustering by seg state alone:** 0/20 one-to-one and 0/60 pure in every one of the 10 configs. States alone cannot cluster the SNVs.
- **Removing the leak, E5 c200 p0.9 / p0.7:**
  - Dropping the 100 φ>0 SNVs gives 20/20 and 19/20 (base 20, 19).
  - Flattening those states to the clonal state (a caller that misses the event) gives 20/20 and 20/20, with pure 60 and 57 (base 58, 52).

### 3. Tree level: correct clusters, mostly wrong topology
- F1m8 does recover the clones on E5: cluster CCFs ≈ [1.0, 0.69, 0.36, 0.22] against truth [1, 0.7, 0.35, 0.2], and `trunk_split` is low (3/20 at p0.9).
- But haploclone's MAP trees from these clusters are mostly wrong. `tree_exact` is 2+3+2 = **7/60** at E5 c200 (other features 0). At p0.9, 12/20 MAP trees are the linear chain ((((3)2)1)0); the true tree (((2)1,3)0) appears only once in the nwk files.
- This is the expected single-sample ambiguity: C4 at 0.2 fits under C1, C2 or C3 by the sum rule. `compat_ok` is 20/20.
- On random trees, F0m8 has *more* exact trees than F1m8: 24/80 vs 16/80 (cnwgd + cnwgdL, `score.tsv`).
- So "recovers the clone structure" holds for clusters, not for tree history.

### 4. Fairness of the HP use
**Imperfect phasing does not hurt much.** E5 c200, one-to-one (pure):

| Input | p0.9 | p0.7 |
|---|---|---|
| Perfect HP (base) | 20/20 (58/60) | 19/20 (52/60) |
| 30% of SNVs set to snv_hp=NA, rep 1 | 19/20 (58) | 17/20 (50) |
| Same, rep 2 | 16/20 (57) | 17/20 (50) |
| 10% HP label swaps (switch errors) | 20/20 (58) | 19/20 (53) |

On the random trees, 30% NA gives cnwgd p0.9 8/20 (base 7) and cnwgdL p0.9 6/20 (base 7).

**The F0m8 control is the real problem.** With HP off, `mclust8.py` sets multiplicity bounds from *total* CN (a = seg_a1 + seg_a2 = 4 after WGD). The top cluster may then use m up to 4 and settles at φ≈0.5, swallowing trunk and C2: on seeds 201–203 it finds K=3 with φ [0.5, 0.22, 0.13]. A standard no-HP model caps m at the major CN.

I made a one-change copy, `verify_4/work/mclust8_majorcap.py`: on NA SNVs, m ≤ max(seg_a1, seg_a2), with the denominator still from total CN. Its HP path is byte-identical to mclust8 (checked on seed 201). Run on the `nohp.py` input:

| | No-HP, major-CN cap | F1m8 (HP) |
|---|---|---|
| E5 c200, one-to-one (p0.5 / p0.7 / p0.9) | 8 / 19 / 20 = **47/60** | 44/60 |
| E5 c200, pure | 138/180 | 135/180 |
| E5 c100, one-to-one | 0 / 1 / 0 = **1/60** | 5/60 |
| E5 c100, pure | 19/180 | 37/180 |
| Random clonal WGD 200× (cnwgd p0.7/p0.9, cnwgdL p0.7/p0.9) | 5 / 6 / 6 / 5 = **22/80** | 26/80 |
| Random clonal WGD 200×, pure | 74/240 | 83/240 |

What helps is mainly the multiplicity cap: subclones capped at m=1, plus m ≤ per-allele CN. HP supplies the per-allele CN automatically, but allele-specific total-read CN gives the same bound.

### 5. Verdict per claim part
| Claim part | Verdict |
|---|---|
| (a) mclust8 recovers the clones at 200×: 44/60, pure 135/180 | Numbers confirmed. True at the cluster level only: tree topology exact in 7/60, and the result depends on purity (5/20 at p0.5). |
| (b) No-HP 0/60, F0b 0/60, F1 0/60 | Numbers confirmed. But the 0/60 no-HP figure comes from a flawed control (m ≤ total CN). A fair no-HP version gets 47/60, so the reading "HP is necessary" (LOG 20:07) is **refuted** at 200×. HP keeps a modest edge at 100× (5 vs 1 of 60 one-to-one; 37 vs 19 of 180 pure) and on random trees (26 vs 22 of 80). |
| (c) Random clonal WGD: 13/40 vs F0b 1, F1 0–4, F0m8 0–2 | Numbers confirmed, but the gap to a fair no-HP control is small (13+13 vs 11+11). |
| (d) 100×: 5/60 | Confirmed (pure 37/180). |
| (e) Rule chosen after looking at E5 seeds 101–120 | Consistent with LOG 19:25–19:46. Seeds 201–220 are unseen and reproduce the result, so there is no overfitting to the seeds. |
| Truth leakage | seg-only clustering gives 0 everywhere. In E5 the φ>0 state marks "not trunk" (a diplosim artefact), but removing or flattening it leaves results unchanged or better. |
| Robustness to imperfect phasing | 30% NA costs at most 4 of 20 trees; 10% swaps cost nothing. |

Code I wrote, all in `/bip8_disk/boyu114/main_work/autoexp/20261211b/verify_4/work/`: `recount.py`, `recount_lib.py`, `segonly.py`, `stclone.py`, `mkvar.py`, `job.sh`, `job2.sh`, `mclust8_majorcap.py`, `scorevar.py`. Outputs are under `var/<cfg>/<variant>/`.
