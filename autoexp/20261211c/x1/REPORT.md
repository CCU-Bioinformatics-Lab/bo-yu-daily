（子代理原文，X1：CASTLE 5 株 short read 與 long read 拷貝數比較；主代理未改寫。資料與腳本在 /bip8_disk/boyu114/autoexp_20261211c_data/x1/）

# X1: short-read vs long-read copy-number calls on the 5 CASTLE cell lines

I've compared the CASTLE copy-number calls for the 5 cell lines across Illumina, ONT and HiFi. For a fixed tool, short vs long reads barely matters. What matters is which tool you use and which ploidy solution it picks.

**A correction to the brief first.** The `benchmarking/profiles_{ilmn,ont,hifi}/*.nocen.bed` files you pointed me to are not CN profiles. Each line is one het SNP (`chrom pos HP1_reads HP2_reads`), made by `scripts/get_reference_coverage.py`. All three platforms use the same ~2.1–2.3 M SNPs and the same phased VCF. That makes them the right input for a read-count noise model. The real CN profiles are in the 6.7 GB `castle_benchmarks.tar.gz` (`profiles_<cell>/*.bed`, 9 per cell line), which I extracted selectively. The `castle_benchmarks/profiles_*` folder already on disk only had `wakhan_ont.bed`.

Everything is under `/bip8_disk/boyu114/autoexp_20261211c_data/x1/`: extracted data in `src/`, scripts in `scripts/`, results in `out/`. Nothing in the source folders or in main_work was touched.

## 1. What each file is

| File | Tool | Platform | What CN1 / CN2 mean | Subclonal or phased? |
|---|---|---|---|---|
| `battenberg.bed` | Battenberg 2.2.9, solution A | **Assumed Illumina** (not stated anywhere; the settings are the standard short-read ones) | major / minor, rounded mixture: `round(nMaj1·frac1 + nMaj2·frac2)` | Raw `_subclones.txt` has two states plus their fractions. Not phased. |
| `hatchet.bed` | HATCHet `best.seg.ucn` | Illumina (the config points to the Illumina BAMs) | A\|B of the most abundant tumour clone; segments <1 kb dropped | Raw output has several clones. Not phased (`phase_snps=False`). |
| `purple_{ilmn,ont,pb}.bed` | PURPLE | ilmn / ont / hifi | **CN1 = minor, CN2 = major**, each rounded separately | Raw `cnv.somatic.tsv` keeps the unrounded values; PURPLE has no subclonal model. Not phased. |
| `savana_{ont,pb}.bed` | SAVANA | ont / hifi | CN1 = round(total − minor), CN2 = round(minor) | Raw `*_Savana.tsv` keeps unrounded values. Not phased. |
| `wakhan_{ont,pb}.bed` | Wakhan, rank-1 solution (checked: 100 % bp match) | ont / hifi | **CN1 = HP1, CN2 = HP2**, plus coverage columns | Only tool with haplotype-specific CN. Raw folder also has per-haplotype unrounded CN and alternative solutions. |

- **Illumina-only tools:** Battenberg and HATCHet.
- **Long-read-only tools:** SAVANA and Wakhan.
- **The only same-tool, three-platform comparison is PURPLE.** That is the cleanest test of a pure platform effect.
- **Purity:** about 0.99 in every cell line for PURPLE, Battenberg and Wakhan. HATCHet H1395 says 0.41 and SAVANA says 0.49–0.78 in some lines, so purity error can't be tested here.

## 2. Results

Method: all chr1–22 profiles were cut at the union of every breakpoint, centromeres removed, and every measure is weighted by base pairs. A pair counts as "same solution" when its average CN differs by less than 15 %.

**Average CN per profile** (approximate ploidy, from the integer calls):

| Cell | BB | HATCHet | PURPLE ilmn / ont / hifi | SAVANA ont / hifi | Wakhan ont / hifi |
|---|---|---|---|---|---|
| H1395 | 2.65 | **3.50** | 2.94 / 2.93 / 2.83 | **1.67 / 2.05** | 2.87 / 2.78 |
| H1437 | 2.74 | 2.90 | 2.90 / **1.62** / 2.90 | 2.91 / 2.91 | 2.87 / 2.88 |
| H2009 | **1.99** | **4.67** | 2.39 / 2.38 / 2.39 | 2.43 / 2.43 | 2.39 / 2.39 |
| HCC1937 | 3.08 | 3.88 | 2.25 / 2.25 / 2.21 | 3.37 / 2.35 | 4.29 / 4.39 |
| HCC1954 | 4.52 | 4.56 | 4.68 / 4.64 / 4.64 | **3.59 / 3.61** | 4.59 / 4.57 |

Bold = more than 15 % off the cell line's median. HCC1937 has no consensus at all: three clusters at about 2.2, 3.1–3.4 and 3.9–4.4.

**Allele-specific (major/minor) disagreement, same-solution pairs only:**

| Comparison | Pairs kept / total | Major/minor disagree | Total CN disagree | LOH Jaccard | Breakpoints within 10 kb / 100 kb / 1 Mb |
|---|---|---|---|---|---|
| PURPLE short vs long (ilmn–ont, ilmn–hifi) | 9/10 | **0.047** (range 0.006–0.146) | 0.046 | 0.98 | 0.54 / 0.73 / 0.89 |
| PURPLE long vs long (ont–hifi) | 4/5 | **0.066** | 0.059 | 0.98 | 0.42 / 0.72 / 0.92 |
| Wakhan ont–hifi | 5/5 | 0.100 | 0.098 | 0.99 | 0.81 / 0.84 / 0.90 |
| SAVANA ont–hifi | 3/5 | 0.148 | 0.140 | 0.88 | 0.15 / 0.35 / 0.61 |
| Illumina tools among themselves | 7/15 | **0.198** | 0.193 | 0.92 | 0.28 / 0.49 / 0.64 |
| Long-read tools, same platform | 15/30 | 0.091 | 0.087 | 0.97 | 0.31 / 0.54 / 0.70 |
| Short tool vs long tool | 38/80 | 0.185 | 0.181 | 0.95 | 0.33 / 0.51 / 0.66 |

**By stratum** (major/minor disagreement; reference = either profile of the pair, pooled bp):

| Comparison | <1 Mb | 1–10 Mb | >10 Mb | <100 kb from a breakpoint | 0.1–1 Mb | 1–5 Mb | >5 Mb | LOH | balanced | high CN ≥5 | imbalanced het |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PURPLE short vs long | 0.39 | 0.13 | 0.030 | 0.43 | 0.19 | 0.061 | 0.025 | 0.036 | 0.051 | 0.095 | 0.040 |
| PURPLE long vs long | 0.53 | 0.17 | 0.042 | 0.56 | 0.25 | 0.074 | 0.038 | 0.054 | 0.068 | 0.12 | 0.061 |
| Wakhan ont–hifi | 0.42 | 0.22 | 0.068 | 0.39 | 0.25 | 0.14 | 0.058 | 0.094 | 0.093 | 0.19 | 0.064 |
| Illumina tools | 0.61 | 0.28 | 0.17 | 0.65 | 0.39 | 0.22 | 0.16 | **0.39** | 0.071 | 0.32 | 0.044 |

The "<1 Mb" bin is only about 1–3 % of the genome (≈150–300 Mb pooled per row).

- **Per chromosome:** PURPLE short-vs-long disagreement is near 0 on most chromosomes. It clusters in a few: H1395 chr19 0.57, chr6 0.46, chr22 0.29; HCC1937 chr22 0.42, chr12 0.26; HCC1954 chr21 0.36.
- **Segment counts** (after merging neighbours with the same state): PURPLE 85–564 (N50 20–85 Mb); Battenberg 95–346 (26–68 Mb); Wakhan 170–960 (19–48 Mb); SAVANA 287–961 (12–40 Mb); HATCHet 845–2872 (4–17 Mb). PURPLE HiFi in H1395 has 413 segments vs 251 for ilmn and ONT.
- **What kind of error, given the calls differ:** PURPLE ilmn → long: 39 % major −1, 19 % major +1, 16 % minor −1, 8 % minor +1. PURPLE ont → hifi: 50 % major −1, 18 % minor −1. Battenberg → PURPLE ilmn: 78 % major +1. Battenberg is systematically one major copy lower, a tool bias.
- **Whole-genome-doubling ambiguity** (one call is exactly twice the other): explains about 85 % of the disagreement between Battenberg and the others in H1437 and H2009 (e.g. 2+0 vs 1+0). It explains ≤0.06 for PURPLE short vs long.

**Subclonal / non-integer states.** "Non-integer" = either allele more than 0.25 away from a whole number. Share of genome flagged: PURPLE 0.07–0.49; SAVANA 0.16–0.88; Wakhan 0.05–0.30; Battenberg 0.04–0.18 (its own subclonal flag: 0.26–0.46); HATCHet 0–0.28.
- Overlap between platforms (Jaccard): PURPLE ilmn–long 0.27–0.95 (high in HCC1937, low in HCC1954); Wakhan ont–hifi 0.14–0.50; SAVANA ont–hifi 0.34–0.90.
- Unrounded total CN where the integer calls agree: PURPLE ilmn–long median |Δ| 0.016–0.09, 90th percentile 0.04–0.32; Wakhan ont–hifi median 0, 90th percentile 0–0.36.

**Het-SNP read counts (same SNPs, same phasing, all three platforms):**
- Depth per SNP: Illumina 82–235, ONT 69–104, HiFi 55–62.
- Which haplotype is the major one, imbalanced segments: Illumina–ONT agree on 99.49 % of bp, Illumina–HiFi 99.97 %, ONT–HiFi 99.46 % (765 segments; 3–6 disagree).
- Extra-binomial noise (beta-binomial ρ), median of 5 lines: HiFi 0.027, Illumina 0.037, ONT 0.042. Same order in every line. These are inflated by unevenness inside segments, which hits all platforms alike.
- Reads on the absent haplotype inside LOH: Illumina 0.5–1.7 %, ONT 1.0–2.4 %, HiFi 0.5–1.5 %.
- Major haplotype switches between neighbouring imbalanced segments: 11–19 % of pairs, almost identical on all platforms (one line differs by 2 switches). So this is a property of the genome or of the phasing, not of the platform.
- Wakhan HP1/HP2 labels: ONT vs HiFi, 110 chromosomes: 51 same, 47 whole-chromosome flip, 12 mixed. By bp: 5.2 Gb same, 4.6 Gb flipped, 0.7 Gb mixed. So each run picks an arbitrary orientation per chromosome, with about 7 % of imbalanced bp switching inside a chromosome. Against the shared VCF, Wakhan labels agree only 29–72 %, mixed on 14–64 % of chromosomes. Wakhan re-phases first, so its HP labels are in a different frame from the shared VCF.

## 3. Platform effect vs tool effect
- Platform effect, same tool: PURPLE short vs long disagrees on 4.7 %, no more than ONT vs HiFi (6.6 %). Breakpoints, LOH and the major-haplotype orientation behave the same. The only platform signals are small read-count differences: noise is HiFi < Illumina < ONT, and ONT has the most allele error.
- Tool effect, same platform: about 20 % on Illumina, 9 % on long reads, even with matching ploidy.
- Ploidy-solution failures depend on the tool, not the platform. Excluding HCC1937 (no consensus), 8 of 36 runs fail: SAVANA 4/8, HATCHet 2/4, Battenberg 1/4, PURPLE 1/12 (ONT H1437, ploidy 1.62 vs 2.9 → only 0.3 % agreement), Wakhan 0/8. Split by platform: Illumina 3/12, ONT 3/12, HiFi 2/12.
- Caveat: where two calls disagree I can't tell which one is wrong. Halving the disagreement assumes errors are independent and equal.

## 4. Most surprising
1. Short vs long reads add no extra CN error within one tool. PURPLE ilmn vs long disagrees 4.7 %; ONT vs HiFi 6.6 %.
2. Ploidy-solution choice is the largest error, and it is tool-driven. About 22 % of runs pick a different solution. HCC1937 gets three: about 2.2, 3.1 and 4.3. Battenberg calls one major copy fewer than the others. The 2+0 vs 1+0 confusion explains most Battenberg-vs-others disagreement in H1437 and H2009.
3. Haplotype identity comes from the phasing, not the tumour reads. With the same phased VCF, Illumina allele counts give the same major haplotype as ONT/HiFi on ≥99.5 % of imbalanced bp. Illumina-only phasing (e.g. reference-panel phasing) was not tested.
4. HP labels are only defined up to a flip per chromosome. Two Wakhan runs flip about half of the chromosomes and disagree inside about 7 % of imbalanced bp.
5. Subclonal / non-integer calls are barely reproducible. Wakhan ONT vs HiFi overlap is only 0.14–0.50; SAVANA calls up to 88 % of the genome non-integer. Illumina allele counts are 1.3–1.5× noisier than HiFi despite 2–3× the depth.

## 5. Proposed error model (same for short and long reads; only read-count noise depends on platform)

| Layer | Parameter | Value | How derived |
|---|---|---|---|
| Solution | probability a run gets the wrong ploidy | 0.2 | 8 of 36 runs off by more than 15 % from the cell median (HCC1937 excluded) |
| Solution | what a wrong solution looks like | ×0.5–0.6 or ×1.6–2: integer states rescaled, LOH kept | e.g. 2.9 → 1.6, 2.4 → 4.7 |
| Segment, per call | P(major/minor differ), segments <1 Mb | 0.20 | about half of the 0.39–0.53 pairwise disagreement (PURPLE pairs) |
| | 1–10 Mb | 0.07 | about half of 0.13–0.17 |
| | >10 Mb | 0.02 | about half of 0.03–0.04 |
| | ×1.5 multiplier | when CN ≥5 or within 1 Mb of a breakpoint | about half of 0.43 (<100 kb) and 0.19 (0.1–1 Mb) |
| Segment | what the error is | major ±1: 0.6 (biased toward −1); minor ±1: 0.25; other: 0.15 | PURPLE transition tables |
| Tool-mismatch add-on (optional) | P(differ) | +0.1 | gap between Illumina-tool disagreement (0.20) and PURPLE short vs long (0.05) |
| Breakpoints | P(within 10 kb / 100 kb / 1 Mb) | 0.5 / 0.75 / 0.9 for depth+BAF callers; 0.8 / 0.84 / 0.9 for SV-guided callers (Wakhan) | breakpoint matching |
| Subclonal | P(non-integer call is reproduced on another platform) | ~0.3 (Jaccard 0.14–0.5) | Wakhan and PURPLE overlaps |
| Subclonal | unrounded CN noise around the true state | sd ≈ 0.05–0.15 | 90th percentile of \|Δ\| on same-integer regions |
| Read counts | beta-binomial ρ | HiFi 0.027, Illumina 0.037, ONT 0.042 | median of 5 lines, at depth 60 / 80–235 / 70–100 |
| Read counts | allele error | Illumina 1 %, ONT 1.7 %, HiFi 1 % | reads on the absent haplotype in LOH |
| Haplotype | major-haplotype orientation error, given phasing | 0.005, any platform | cross-platform orientation agreement |
| Haplotype | label frame across runs | random flip per chromosome (p = 0.5), plus 7 % of imbalanced bp switching inside a chromosome | Wakhan ONT vs HiFi |
| Haplotype | adjacent imbalanced segments with opposite major haplotype | 0.15 | 11–19 % observed; real mirrored imbalance vs phasing switch not separated |

## 6. Uncertain or unresolved
- Battenberg platform is assumed to be Illumina; the files don't say.
- The shared phased VCF behind the het-SNP files has unknown origin. Its phase blocks aren't available, so the 15 % orientation switches can't be split into real mirrored imbalance vs phase-block boundaries.
- PURPLE HiFi outputs for H1395 are named `BL1395.*`, the matched-normal name. It may just be a naming slip: purity is 0.99 and the calls agree 85 % with Illumina.
- No ground truth; halving the disagreement assumes independent errors.
- Downsampling unknown: the PURPLE sample sheet points at downsampled BAMs; I can't tell which BAMs the profiles came from.
- Small, near-pure sample: 5 cell lines, purity ≈ 0.99.
- ρ is an upper bound, because unevenness inside segments is included.
- The 15 % same-solution cut-off and the 0.25 non-integer cut-off were picked once and not tuned.

## 7. Rerun
See /bip8_disk/boyu114/autoexp_20261211c_data/x1/scripts (00_sanity.py … 06_wakhan_phase_and_rho.py, shared loaders cnlib.py); extraction commands as in the hand-back (tar of wakhan_zenodo_21611881/*.tar.gz and selected castle_benchmarks.tar.gz members into x1/src). `05_hets.py` ~10 min. src/castle_benchmarks ≈ 2.2 GB (`._*` macOS files not removed).
Outputs in x1/out/: pairwise_overall.tsv, pairwise_strata.tsv, segstats.tsv, 03_nonint_per_profile.tsv, 03_fractional_pairs.tsv, 03_transitions.tsv, 05_depth.tsv, 05_segments.tsv, 05_switches.tsv, 05_wakhan_labels.tsv, 06_wakhan_ont_vs_pb_orientation.tsv; summaries 00_sanity.txt, 02_strata_summary.txt, 03_summary.txt, 04_transitions.txt, 05_summary.txt, 06_summary.txt.
