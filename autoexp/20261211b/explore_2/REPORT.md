# 子代理原文（explore_2：HCC1937 重複讀數去重後重算，2026-12-11）

## explore_2: what the HCC1937 duplicate records change (finished 19:26 on 2026-12-11)

**Bottom line**
- The duplication is real and affects HCC1937 tumour only. Once records are deduplicated, about 1.366 records per unique read; 37.4% of read names appear twice. The normal CRAM and the other 3 lines have none.
- Every **depth** number for HCC1937 drops by about 1.37×. Coverage used for HCC1937 sims was too high: 142 should be about 102, and explore_1's 152 should be about 111.
- The **alt-on-both-HP** rate (≥ 2 alt reads on each HP) falls 4–20× by CN state, because one mistagged read counted twice reaches "≥ 2" on its own. The 20261211 explore_1 claim that this rises to "2–5% at total CN ≥ 5 … HCC1937" does not hold for HCC1937.
- **These stay the same:** ρ ≈ 0.01–0.015 (it comes from the normal CRAM), the carried-HP ref share, leak concentration, the B1′ fit of the ONT profile, cis-HP shares, the hVAF / multiplicity peaks, and the depth-dispersion k. The changes are small and within noise.

**1. Duplication check**

On chr1:20–21 Mb, counting records with flags 0x900 removed:

| sample | records | unique (name, flag, pos, CIGAR) | names seen twice |
|---|---|---|---|
| HCC1937 tumour | 4,751 | 3,457 | 37.4% |
| HCC1937 normal | 1,153 | 1,153 | 0 |
| H2009, H1437, HCC1954 (tumour and normal) | – | – | 0 |

- chr10:50–51 Mb gives a ratio of 1.372 and chr17:40–41 Mb gives 1.363. The duplicate pairs also have identical SEQ.
- The duplicates are not flagged 0x400, so `--ff 0xF04` did not drop them. The header shows multiple minimap2 shards merged, so the same input was probably merged twice.
- Genome-wide, the pileup records at all sites give tumour 371,103,000 / 271,684,709 = **1.3659**, and normal 1.0000.

**2. Recompute: same pipeline, one pileup, two modes**
- I copied the 20261210 `worker.py`, adding `--output-extra QNAME,FLAG,POS` so each pileup column can drop repeated (QNAME, FLAG, POS).
- Raw mode reproduces the old table exactly: diff = 0 on chr21 for the snv and germline tables, and every raw number below equals the old reports.

| quantity (denominator) | old (raw) | new (dedup) |
|---|---|---|
| SNV depth, mean / median (15,843 SNVs) | 167.1 / **152** | 122.4 / **111** |
| SNV depth q10–q90 | 96–264 | 71–193 |
| per-SNV depth ratio raw/dedup | – | median 1.365 (q10 1.30, q90 1.43); ref 1.3656, alt 1.3666, so no allele bias |
| balanced-proxy SNVs: n / trunk n (hVAF > 0.6) / mean 1 − hVAF / share with hVAF = 1 / HP depth median | 1,290 / 711 / 0.032 / 0.68 / **71** | 1,218 / 670 / 0.029 / 0.70 / **51** |
| sim coverage, 2 × HP depth median (20261210/10b) | 142 | **102** |
| explore_1 sim COV | 152 | 111 |
| alt on carried HP, i.e. mistag rate (SNVs with ≥ 5 phased alt) | 0.99825 (0.00175) | 0.99877 (0.00123) |
| alt on both HPs ≥ 2 each (all SNVs) | 0.0218 | **0.0049** |
| fraction of reads phased | 0.908 | 0.874 |
| germline ρ, normal (`germ_rho.py`, n = 73,978) | 0.0148 | 0.0148 (unchanged) |
| germline ρ, tumour (`germ_rho.py`, about 35k) | 0.097 | 0.094 (still CN-dominated, unusable) |
| carried-HP ref share, pooled (`context.py`; 1,245 → 1,176 sites) | 0.0188 (sites with ref ≥ 1: 0.34) | **0.0176** (0.32) |
| carried-HP ref share, homopolymer ≥ 4 | 0.0241 | 0.0252 |
| leak concentration, observed/expected ref ≥ 2 (`leak_shape.py`) | 0.81 | 0.85 |
| leak per-read rate | 0.0130 | 0.0123 |
| tumour balanced depth mean / CV / k (`depth_disp.py`) | 194.6 / 0.353 / 8.4 | 143.4 / 0.351 / 8.6 |
| same-HP share in the same PS, < 1 kb / 1–10 kb / 10–100 kb (`cis_hp.py`) | 0.911 / 0.770 / 0.764 | 0.913 / 0.771 / 0.763 |
| pairs ≤ 10 kb: mean reads at both SNVs (`n_both`, all 1,377 pairs) | 141.9 | 103.7 |
| KS between raw and dedup trunk hVAF | – | 0.039 (> 0.6), 0.032 (> 0.8) |

**B1′** (KS on balanced trunk hVAF > 0.8, mean of 3 seeds, same seeds as `sim_lines.sh`; the cov-142 profile sims are bit-identical to the old ones):

| sims | vs raw real | vs dedup real | sim leak concentration |
|---|---|---|---|
| no noise, cov 142 / 102 | 0.268 / 0.264 | 0.253 / 0.249 | – |
| profile e05f02, cov 142 (old) | **0.053** | 0.057 | 0.70 |
| profile e05f02, cov 102 (matched) | 0.049 | **0.046** | 0.97 |

Concentration, real vs sim: old 0.81 vs 0.70, now 0.85 vs 0.97. The gap stays under 0.15 and is now in the other direction.

**Alt on both HPs (≥ 2 each), by Wakhan state** (rank-1 solution, ploidy 4.29). The old values match the last column of the 20261211 explore_1 table.

| state | old | new |
|---|---|---|
| 4+0 | 0.009 | 0.002 |
| 3+0 | 0.009 | 0.001 |
| 3+2 | 0.040 | 0.010 |
| 6+0 | 0.007 | 0.002 |
| 5+0 | 0.022 | 0.001 |
| 2+2 | 0.032 | 0.004 |
| 4+2 | 0.036 | 0.006 |
| 2+0 | 0.015 | 0.005 |

Own-HP hVAF medians move by ≤ 0.01 in every state (for example 4+0 0.351 → 0.360, 2+2 0.971 → 0.975), so multiplicity mass and peak positions hold.

**3. Which earlier conclusions change**
- **Changed:**
  - "HCC1937 depth 152", tumour balanced depth 194.6, and HP depth 71 become 111, 143 and 51.
  - The coverage for HCC1937 sims should be 102 (20261210/10b), not 142, and 111 (explore_1), not 152.
  - The explore_1 claim that sim pair depth is 1.37× too high applies to HCC1937 only. Its real pair counts were already deduplicated by read name.
  - **HCC1937 drops out of "alt on both HPs 2–5% at high CN"** (20261211 explore_1, smaller observations). That pattern now rests on H2009 and HCC1395 only.
  - The HCC1937 mistag proxy (1 − alt purity) is 0.0012, not 0.0018. In the cross-line ranking HCC1937 moves from middle to cleanest, tied with H2009 (0.9987), still well inside the 0.002 used in the profile.
- **Mechanism worth knowing:** duplicates also double a read's het evidence. A read with one informative het reaches MIN_INF = 2 and gets an HP tag, which is why phased reads drop from 0.908 to 0.874. explore_1's `extract.py` does the same, because its n1/n2 are summed per QNAME. So its HCC1937 HP tags include some single-het reads, which are slightly less reliable.
- **Unchanged:**
  - ρ ≈ 0.01–0.015 (normal-sample estimator, no duplicates; HCC1937 0.0148 both ways).
  - The carried-HP ref share stays highest of the 7 lines (0.0176 vs next HCC1954 0.0147). Context effects are unchanged.
  - Leak concentration stays near 1 and is still the lowest of the lines.
  - The profile choice (e 0.05, f 0.2) and HCC1937 B1′ (0.053 → 0.046 at matched depth).
  - Depth k ≈ 8.5.
  - The cis-HP shares.
  - hVAF-based multiplicity, timing and four-gamete results. Alleles are duplicated without bias (ref 1.3656 vs alt 1.3666), so expected hVAF is unchanged.
- **Theory note:** a 36.6% duplication rate inflates count variance by (1 + 3d)/(1 + d) ≈ 1.54. Any within-HP ρ estimated from HCC1937 tumour counts with duplicates would read about +0.005 too high at depth 150 (0.010 → about 0.015). No earlier ρ was taken from the tumour, so nothing reported is affected.
- **Not recomputed:** the gain-timing share (0.75) and explore_1's pair-class tables. Both depend on hVAF or read-name-deduplicated pairs, so I expect no change beyond the single-het tagging effect.

**Files**
- Scripts and small tables are in `/bip8_disk/boyu114/main_work/autoexp/20261211b/explore_2/work/`:
  - scripts: `prep.py`, `worker_dedup.py`, `merge_modes.py`, `compare.py`, `b1prime.py`, `by_state.py`, `sim_hcc1937.sh`
  - outputs: `compare_HCC1937.txt`, `b1prime_HCC1937.tsv`, `by_state_HCC1937.tsv`
- Bulky outputs are in `/bip8_disk/boyu114/autoexp_20261211b_data/explore_2/`:
  - `HCC1937.{raw,dedup}.{snv,germline_normal,pairs}.tsv.gz` (same schema as the 20261210 tables; the dedup ones can replace the old HCC1937 tables)
  - `simbulk/HCC1937_{none,e05f02}_c{102,142}_s{1,2,3}`
  - `work/HCC1937/` holds the per-chromosome intermediates, about 0.5 GB. They can be deleted.

**Rerun** (from `explore_2/work`):
1. `python3 prep.py HCC1937`
2. `AUTOEXP_JOBS=.../20261211b/jobs .claude/skills/autoexp/scripts/job run expl2_dedup -- bash -c '... xargs -P 8 ... python3 worker_dedup.py HCC1937 chrN'` (about 21 min on 8 cores)
3. `python3 merge_modes.py HCC1937`
4. `python3 compare.py`
5. `./sim_hcc1937.sh e05f02_c102 102 0.51 "--hp-ref-leak 0.05 --hp-leak-site-frac 0.2 --hp-rho 0.01 --hp-mistag 0.002"` (and the matching `none` / `c142` runs)
6. `python3 b1prime.py`
7. `python3 by_state.py`

Note: `merge_modes.py` reads DUPSTAT from the per-chromosome logs. chr21 was run interactively, so I wrote its log line by hand.
