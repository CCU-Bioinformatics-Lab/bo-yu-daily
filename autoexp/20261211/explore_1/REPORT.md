> 子代理原文（工具不讓子代理寫報告檔），主代理 2026-12-11 照原文存檔。

## explore_1 report: how real ONT non-1+1 regions differ from diplosim (cnpairs binary)

**Bottom line:** the simulator gets two things right: the HP depth ratio (it tracks the copy ratio in both) and where the hVAF peaks sit for a given multiplicity. Five real-vs-sim differences are large. Three of them come from how diplosim builds copy number (one CN history per SNV position, read pairs drawn independently, WGD losses never hitting the mutated allele). The other two are biological (multiplicities are "all or one", and gain timing differs per segment).

**Where things are.** Scripts are in `/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/`. Tables are in its `work/` folder:
- `real_state_summary.tsv`, `sim_state_summary.tsv`, `pairs_by_state.tsv`
- per-SNV annotated tables `real_<line>.tsv.gz` and `sim_<line>_wgd{false,true}.tsv.gz`

Simulations are in `/bip8_disk/boyu114/autoexp_20261211_data/explore_1/sims/`. Each of the 5 lines got 5 clones, 5000 SNVs, its own median depth, purity 1.0, gained 0.5 / lost 0.2 / second-CNA 0.3, with and without clonal WGD, read length 20 kb, 25 SNVs/Mb, about 5 seeds each (1–2 seeds per configuration failed on a duplicate-position assert). For a fair comparison, sim reads were randomly unphased at each line's real phased fraction.

**Definitions:**
- **Own HP:** the HP with more alt reads.
- **Major/minor:** decided from the local germline-het tumour depth (`loc_hp1`/`loc_hp2`), not from Wakhan's HP labels. Sanity check: on the major HP this local fraction matches Wakhan's allele ratio in every line, e.g. 2+1 0.665–0.667 (expected 0.667), H2009 5+2 0.723 (0.714), 4+1 0.79–0.80 (0.80).
- **Sanity checks passed:** 1+1 hVAF q10 = 0.93–0.96, median 1.00 in H1437, H2009 and HCC1395. HP depth ratio own/other ≈ copy ratio (2+1: 2.0, 3+1: 2.8–2.96, 4+1: 3.9–4.3). hVAF peaks sit at m/c within −0.01 to −0.03 in the clean lines; HCC1937's m=1 peak is clearly low (subclonal), see difference 5. Script: `mode_pos.py`.

### Table per line × CN state (real; top states by SNV count; `run_real_summ.py`)

How to read the columns:
- **Major-HP mass** is split into windows per multiplicity, ((m−0.5)/c, (m+0.5)/c], for m=1..c; "sub" is the mass with hVAF < 0.5/c.
- **Depth/1+1** has the expected value from the CN in brackets.
- **Share on major** has the copy share in brackets. The copy share is not the expected SNV share; it is only a reference.

| line | state | n | depth/1+1 (exp) | share on major (copy) | major HP: c; hVAF q10/q50/q90; mass m=1..c; sub | minor HP: q10/q50; mass | noPhasedAlt | unphased reads | alt on both HPs |
|---|---|---|---|---|---|---|---|---|---|
| H1437 | 2+1 | 25227 | 1.05 (1.5) | 0.42 (0.67) | 2; .38/1/1; .16/.78; .07 | .95/1; .97 | .014 | .13 | .005 |
| H1437 | 1+1 | 21918 | 1 | – | 1; .96/1/1; .99; .01 | | .009 | .14 | .009 |
| H1437 | 2+0 | 13795 | 0.73 (1.0) | 0.95 | 2; .17/1/1; .15/.73; .12 | | .018 | .12 | .004 |
| H1437 | 2+2 | 6687 | 1.36 (2.0) | – | 2; .41/1/1; .17/.78; .05 | | .032 | .14 | .004 |
| H1437 | 3+1 | 3007 | 1.37 (2.0) | 0.54 (0.75) | 3; .24/1/1; .17/.07/.71; .06 | .94/1; .97 | .022 | .13 | .006 |
| H1437 | 3+2 | 2428 | 1.75 (2.5) | 0.53 (0.60) | 3; .27/.99/1; .25/.05/.66; .04 | .42/1; .23/.74 | .023 | .16 | .009 |
| H1437 | 3+0 | 1957 | 1.11 (1.5) | 0.95 | 3; .21/.51/1; .43/.28/.22; .07 | | .024 | .15 | .003 |
| H2009 | 1+1 | 42602 | 1 | – | 1; .94/1/1; .98; .02 | | .026 | .19 | .005 |
| H2009 | 2+1 | 37976 | 1.44 (1.5) | 0.55 (0.67) | 2; .43/.99/1; .35/.64; .01 | .94/1; .99 | .020 | .19 | .007 |
| H2009 | 2+0 | 32179 | 0.98 (1.0) | 0.97 | 2; .43/.99/1; .33/.66; .01 | | .023 | .18 | .005 |
| H2009 | 1+0 | 6345 | 0.56 (0.5) | 0.92 | 1; .54/1/1; .90; .10 | | .023 | .17 | .003 |
| H2009 | 5+2 | 5076 | 3.15 (3.5) | 0.52 (0.71) | 5; .20/.99/1; .17/.00/.04/.06/.72; .00 | .47/1; .24/.76 | .009 | .18 | .022 |
| H2009 | 2+2 | 4962 | 1.83 (2.0) | – | 2; .42/.98/1; .40/.58; .02 | | .015 | .17 | .010 |
| H2009 | 0+0 | 2387 | 1.16 (0!) | – | – | | .011 | .19 | .013 |
| HCC1395 | 2+1 | 23596 | 1.22 (1.5) | 0.84 (0.67) | 2; .51/1/1; .13/.85; .02 | .30/1; .88 | .311 | .60 | .008 |
| HCC1395 | 2+2 | 17791 | 1.54 (2.0) | – | 2; .43/1/1; .20/.77; .03 | | .294 | .59 | .014 |
| HCC1395 | 1+1 | 12603 | 1 | – | 1; .93/1/1; .96; .03 | | .192 | .50 | .005 |
| HCC1395 | 2+0 | 9806 | 0.74 (1.0) | 0.99 | 2; .16/.59/1; .42/.45; .12 | | .202 | .34 | .002 |
| HCC1395 | 3+0 | 4884 | 1.10 (1.5) | 0.99 | 3; .18/.41/1; .46/.12/.33; .09 | | .193 | .37 | .004 |
| HCC1395 | 3+2 | 3197 | 1.70 (2.5) | 0.50 (0.60) | 3; .37/1/1; .13/.03/.82; .02 | .69/1; .10/.89 | .126 | .37 | .030 |
| HCC1937 | 4+0 | 3513 | n/a (no 1+1) | 1.00 | 4; .07/.34/1; .29/.29/.03/.16; .23 | | .009 | .09 | .009 |
| HCC1937 | 3+0 | 2282 | n/a | 1.00 | 3; .08/.33/1; .34/.15/.22; .28 | | .011 | .08 | .009 |
| HCC1937 | 3+2 | 1372 | n/a | 0.57 (0.60) | 3; .14/.41/1; .41/.18/.27; .14 | .20/.97; .22/.64 | .008 | .10 | .040 |
| HCC1937 | 6+0 | 1155 | n/a | 1.00 | 6; .07/.22/.83; .39/.19/.09/.04/.02/.10; .16 | | .012 | .10 | .007 |
| HCC1937 | 2+2 | 821 | n/a | – | 2; .14/.97/1; .22/.57; .21 | | .010 | .09 | .032 |
| HCC1954 | 3+1 | 4233 | 1.89 (2.0) | 0.70 (0.75) | 3; .21/.34/.70; .72/.19/.05; .04 | .76/1; .98 | .029 | .14 | .004 |
| HCC1954 | 3+2 | 3240 | 2.31 (2.5) | 0.63 (0.60) | 3; .21/.37/1; .64/.16/.15; .04 | .33/.55; .65/.32 | .032 | .19 | .009 |
| HCC1954 | 2+2 | 2933 | 1.83 (2.0) | – | 2; .32/.50/1; .72/.24; .03 | | .031 | .14 | .003 |
| HCC1954 | 2+1 | 2903 | 1.46 (1.5) | 0.61 (0.67) | 2; .31/.50/1; .76/.19; .04 | .59/1; .92 | .031 | .15 | .003 |
| HCC1954 | 4+1 | 1276 | 2.34 (2.5) | 0.74 (0.80) | 4; .16/.29/.63; .59/.26/.07/.03; .04 | .73/1; .95 | .024 | .14 | .004 |

HCC1954's depth column uses 1+1 as reference, which has only 85 SNVs.

**Sim reference** (clonal SNVs only, TRUE_CCF = 1; `sim_clonal.py`):
- 1+1: hVAF q10 = 1.00 (no noise in sim).
- 2+1 major: m=1/m=2 = 0.48/0.52; share on major 0.525.
- c=3: masses about 1/3 each (non-WGD 3+1 0.31/0.29/0.40; WGD 3+2 0.34–0.35/0.35–0.36/0.30).
- WGD 2+1 and 3+1: share on major 1.00.
- No phasing errors: alt on both HPs = 0.
- Unphased fraction: uniform, as imposed.
- All sim SNVs: about 50% subclonal (q10 ≈ 0.25 in 1+1), whereas the real lines (except HCC1937 and partly HCC1954) are almost fully clonal.

### The 5 most surprising differences

**1. CN in sim is per SNV, not per segment.** Script: `sim_clonal.py`.
- Expected: neighbouring SNVs share a CN state, as on a real chromosome.
- Seen: the share of neighbouring SNV pairs that change CN state is 0.85–0.87 in sim, against 0.0013–0.0019 in real H1437/H2009 and 0.033 in HCC1954.
- So each sim SNV gets its own copy history.
- Consequence: anything that pools SNVs, germline-het BAF or read pairs within a segment (segment-level multiplicity mixture, haploclone `--segments`, timing per segment) cannot be tested realistically in the current sim.
- Candidate simulator change: draw CN events on segments (for example lengths from Wakhan, a median of hundreds of SNVs per segment) and apply them to every SNV inside.
- Candidate feature: a per-segment multiplicity/timing prior pooled across all SNVs and germline hets in the segment.

**2. Read pairs in gained regions: sim gives impossible four-gamete patterns; real gives "split" pairs instead.** Script: `pairs_cmp.py` → `work/pairs_by_state.tsv`. Pairs are on the same HP, need ≥8 spanning reads, and a pattern counts if it has ≥2 reads.

| 2+2 pairs | four-gamete (11, 10 and 01 all present) | split (10 and 01, no 11) |
|---|---|---|
| sim, clonal pairs only | 0.25–0.29 | 0.00–0.01 |
| sim, all pairs | 0.24–0.34 | 0.09 |
| real, all states | ≤ 0.05 | – |
| real H1437 / H2009 / HCC1395 / HCC1954 | 0.006 / 0.021 / 0.004 / 0.006 | – |
| real HCC1954 2+2 / 3+1 / 2+1 / 4+1 | – | 0.12 / 0.31 / 0.20 / 0.30 |
| real HCC1937 4+0 / 3+0 | – | 0.31 / 0.27 |

- Expected: with two copies of one HP, two clonal SNVs can only give 11+00 (same copy), 11+10 (nested) or 10+01 (different copies). Four gametes are impossible.
- Cause: `diplosim/src/pairs.rs` (2026-12-11) draws alt "independently at the two positions" with probability mutated/HP copies, because positions have independent CN histories. Example sim pair: both 2+2, both clonal, MUT_CN 1, same allele B, counts N11/N10/N01/N00 = 7/11/21/17.
- Also in real data: "nested" pairs rise with CN (H2009: 1+1 0.17 → 2+0 0.42, 2+2 0.42, 5+2 0.44). Two clonal SNVs with different multiplicities (one before the gain, one after) look like ancestor/descendant.
- Consequences:
  - The current sim makes co-occurrence look noisy or contradictory in CN regions.
  - In real data, co-occurrence in gained regions encodes copy-of-origin and gain timing, not clone ancestry. A co-occurrence tree term would read split pairs as sibling clones and nested pairs as ancestry, even when both SNVs are clonal.
- Candidate simulator change: give each HP copy an explicit identity (copy-tree per segment) and draw both SNVs of a read from the same copy.
- Candidate feature: classify pairs in gained regions as same-copy, different-copy, or before/after-gain. Use them to give each SNV a copy assignment and multiplicity (a phasing within the HP), and discount them as ancestry evidence.

**3. Multiplicities are "all or one"; sim spreads them evenly.** Script: `run_real_summ.py`, mass columns.
- Expected (sim, clonal c=3): about 1/3 of the non-subclonal mass at the middle multiplicity, 0.29–0.40.
- Seen (real, c=3): middle share 0.03–0.21. HCC1395 3+2 0.03; H1437 3+2 0.05, 3+1 0.07; H2009 3+1 0.07; HCC1954 3+1 0.20; HCC1937 3+2 0.21. H1437 3+0 is the exception at 0.30.
- At higher CN, real mass sits at m=c or m=1: H2009 5+2 0.17/0.00/0.04/0.06/0.72; HCC1395 6+0 0.68/0.23/0.02/0/0/0.04.
- Reading: amplifications happen as one burst (or the line has a few such bursts), with few mutations between the steps.
- Candidate simulator change: an option to apply a gain of +k copies as one event, rather than step by step with SNVs interleaved.
- Candidate feature: a multiplicity prior concentrated on {1, c} (plus 2 under WGD-like states) for c ≥ 3.

**4. Timing differs by segment and by line, and the "share on gained HP vs multiplicity" clock check flags the doubtful Wakhan lines.** Script: `share_check.py`.
- Major-HP m=2 share in 2+1: H1437 0.83, HCC1395 0.87, HCC1937 0.71, H2009 0.64, HCC1954 0.20 (sim about 0.52). Within one line it also differs by state: HCC1395 2+1 0.85 vs 2+0 0.45 vs 4+0 m4 0.07; HCC1954 2+1 0.20 vs 3+1 m3 0.05. So one before-gain parameter per tumour (the existing `--prop-snv-before-gain`) is too coarse.
- Under a constant-rate clock, the multiplicity fixes the expected share of SNVs on the gained HP.

| line (2+1) | predicted share on major | observed |
|---|---|---|
| H2009 | 0.549 | 0.554 |
| HCC1937 | 0.539 | 0.539 |
| HCC1954 | 0.626 | 0.605 |
| H1437 | 0.522 | 0.424 |
| HCC1395 | 0.517 | 0.84 (0.76 when restricted to well-phased SNVs) |

- The check passes in the three lines with trustworthy Wakhan and fails exactly in the two flagged as unreliable.
- Candidate feature / QC: this clock check, run per segment, tests whether the CN call and phasing are consistent. It is cheap and uses HP only.
- Candidate simulator change: draw the before-gain probability per segment (for example Beta across segments), not once per tumour.

**5. WGD in sim never puts SNVs on the minor HP of an unbalanced state; real lines do.** Scripts: `run_sim_summ.py`, `sim_clonal.py`.
- Sim with `--clonal-wgd true`: share on major = 1.00 for 2+1 and 3+1.
- Likely cause (not confirmed by reading the code): CONIPHER's losses hit only the unmutated allele (`--prop-mutloss-positions` 0).
- Real WGD-like lines:
  - HCC1954 3+1: 30% of SNVs on the 1-copy HP (hVAF median 1.00); 2+1: 39%; 4+1: 26%.
  - HCC1937 3+1: 38%; 4+2: 35%.
- Candidate simulator change: allow post-WGD losses on the mutated allele, keeping the remaining copies' SNVs (by turning on mutation loss, or by drawing the lost copy independently of which copy carries the mutation).
- Candidate feature: none new. This mainly affects whether haploclone is ever tested on minor-HP SNVs under WGD.

### Smaller observations

- **Subclonal tails in LOH/WGD states (HCC1937).** Mass below 0.5/c is 0.16–0.30, and the m=1 peaks sit well under 1/c (2+2: 0.29 vs 0.50; 4+0: 0.18 vs 0.25; 5+0: 0.10 vs 0.20). Clean lines are off by only −0.01 to −0.03 (`mode_pos.py`). After-gain SNVs in HCC1937 are mostly subclonal; the line keeps mutating. The sim has a subclonal fraction but discrete clusters. A neutral-tail test was not decisive (`subclonal_tail.py`, R² 0.46–0.91 in real, 0.74–0.89 in sim).
- **Phasing depends on region, which the sim ignores.**
  - HCC1395: 31% of 2+1 SNVs have no phased alt read, against 19–20% in its 1+1 and 2+0. Unphased read fraction: 2+1 0.60, 1+1 0.50, 2+0 0.34. These SNVs lie in fully unphased stretches (median unphased 1.0, VAF about 0.72).
  - H2009 3+1: 0.58 unphased, against about 0.18 elsewhere.
  - Sim: uniform.
  - Candidate: unphased stretches at segment scale in the sim.
- **Alt on both HPs (≥2 reads each).** 0.3–0.9% in 1+1, rising to 2–5% at total CN ≥ 5 in H2009, HCC1395 and HCC1937 (`altboth.py`). Median share of alt on the other HP is 5–13%, so this is mostly read mistagging that scales with other-HP depth. Sim: 0.
- **Nested pairs in clonal 1+1.** 7–17% of pairs, against 0 in sim clonal pairs. This is per-read ref leak or mistag in pairs. The sim pair output has no noise.

### Caveats

- **Wakhan reliability.**
  - H1437 and HCC1395 depth ratios do not fit the CN: 2+1/1+1 = 1.05 and 1.22 (expected 1.5); 2+0/1+1 = 0.73 and 0.74 (expected 1.0). H2009 and HCC1954 fit within 0.1.
  - Every line has 0+0 segments containing truth SNVs at normal depth (H1437 1034, H2009 2387, HCC1395 733, HCC1954 366), so Wakhan's 0+0 calls are wrong. Exclude them.
  - Wakhan's allele ratios (major/minor) do match our local het depth in all lines, so it is the ploidy/absolute CN that is doubtful, not the HP split.
  - Results that rest on absolute c (multiplicity windows) are trustworthy for H2009, HCC1954 and HCC1937, and doubtful for H1437 and HCC1395. CASTLE's other ploidy solutions were not tried.
- **Label mapping.** I never used Wakhan's HP labels. Own HP comes from alt reads; major/minor from local het depth in the same phase block. In LOH states, 1–5% of SNVs land on the 0-copy HP (mistag or incomplete LOH).
- **Not matched.** The real truth sets are near-pure and mostly clonal, and seem filtered for detectability (alt_count = 0 in ≤ 0.5% of SNVs, ≤ 5% in HCC1395 2+0; sim 2–7%). Compare real against sim **clonal** rows, not all sim rows.
- **Sim settings.** Purity 1.0 and coverage matched to median total depth; sim reads have no noise (hp-rho 0). The WGD sims each use one configuration (gained 0.5, lost 0.2, second CNA 0.3).
- **Pairs.** The real pairs have no per-HP read split, so I kept SNV pairs whose own HPs agree. The sim emits only same-allele pairs.
