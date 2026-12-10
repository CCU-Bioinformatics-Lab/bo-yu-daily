# Real-side per-SNV HP tables, 5 ONT cell lines (autoexp 20261210, line B)

Data: `/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/` (not in git). Code: this directory.

## Rerun (repo root)

```
.claude/skills/autoexp/scripts/job run bulk_all -- bash autoexp/20261210/bulk/run_all.sh            # all 5 lines
.claude/skills/autoexp/scripts/job run bulk_one -- bash autoexp/20261210/bulk/run_all.sh HCC1954    # one line
```
`run_all.sh` = `prep.py LINE` (site lists) → `worker.py LINE CHROM` (12 in parallel) → `merge.py LINES` (final tables + `summary.tsv`).
Intermediates go to `.../real/bulk/work/` and are deleted after merge by hand (`rm -r .../real/bulk/work`).

## Inputs
- Tumor / normal ONT CRAM: `/big8_disk/Google_somatic_data/bams/<LINE>/<LINE>_{Tumor,Normal}_ONT.GRCh38.sorted.cram` (HCC1395: full tumor CRAM, not the 50x one). Reference `/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta`.
- Truth SNVs: `orthogonal-tools-benchmark/vcfs/<LINE>_..._somatic-only.vcf.gz`, PASS, single base, inside `beds/<LINE>_orthogonal-tools-benchmark.bed`, chr1-22,X. **The beds contain no chrX**, so in practice chr1-22 only (HCC1937 has 42k of its 61k truth records on chrX, HCC1395 41k; all dropped).
- Phased germline hets: `/big8_disk/Somatic_calling/<LINE>/ClairS/v0.4.0-ssrs/tmp/clair3_output/phased_output/tumor_phased_chr*.vcf.gz` (clair3 on the tumor, phased on the tumor): PASS, GT `0|1`/`1|0`, PS set, single base, truth-SNV positions removed. ~2.4–2.6 M hets per line.

## Read filters and HP rule
- Both CRAMs: `samtools mpileup -B -d 0 -q 20 -Q 10 --ff 0xF04` (MAPQ ≥ 20, base quality ≥ 10, skip unmapped / secondary / supplementary / QC-fail / duplicate; deletions ignored).
- Read HP (tumor only): at every phased het the read covers, count bases equal to the HP1 allele (n1) or HP2 allele (n2), per phase block (PS). Use the PS with the most informative sites on that read. HP1 if n1+n2 ≥ 2 and n1/(n1+n2) ≥ 0.7; HP2 symmetrically; otherwise unphased. Whole read is used (not a ±20 kb window).
  Same MIN_INF = 2 / AGREE = 0.7 / MAPQ 20 as the HG008 table below; differences from HG008: base quality ≥ 10 filter, per-PS counting (HG008 used NIST whole-chromosome phasing), whole read instead of ±20 kb.
- SNV `ps` = most common PS among HP-tagged reads at the SNV. Reads tagged in another PS are counted as unphased; their number is `n_otherps`.

## Outputs (one set per LINE)

`<LINE>.snv.tsv.gz` — one row per truth SNV

| column | meaning |
|---|---|
| chrom, pos, ref, alt | truth SNV (1-based) |
| depth | tumor reads with a base call at the site (ref + alt + other base) |
| ref_count, alt_count | tumor ref / alt reads |
| hp1_ref, hp1_alt, hp2_ref, hp2_alt | tumor ref / alt reads tagged HP1 / HP2 (in the SNV's PS) |
| unphased_ref, unphased_alt | tumor ref / alt reads not tagged (incl. reads tagged in another PS) |
| ps | phase block id (PS of the het VCF), `.` if no tagged read |
| n_otherps | ref/alt reads tagged in a different PS (counted in unphased) |
| normal_depth, normal_ref, normal_alt | same counts in the matched normal CRAM |
| loc_n_het | phased hets within ±100 kb |
| loc_tumor_depth, loc_normal_depth | summed tumor / normal depth over those hets (CN proxy: depth ratio) |
| loc_n_het_ps, loc_hp1, loc_hp2 | hets within ±100 kb in the SNV's PS, and summed tumor reads carrying the HP1 / HP2 allele at them (allelic-imbalance proxy; HP1/HP2 orientation = the SNV's) |

`<LINE>.germline_normal.tsv.gz` — 100,000 phased hets sampled genome-wide (Python `random.Random(1).sample`), no AF filter:
chrom, pos, ref, alt, hp1_base, ps, tumor_depth, tumor_ref, tumor_alt, normal_depth, normal_ref, normal_alt.
Caveat: the het set was called and phased on the tumor, so hets lost by LOH in the tumor are missing (biases toward retained-het regions).

`<LINE>.pairs.tsv.gz` — truth SNV pairs ≤ 10 kb apart (each SNV paired with up to 50 following SNVs):
chrom, pos1, pos2, n_both (tumor reads with ref/alt at both), n_alt_alt, n_alt_ref, n_ref_alt.

`summary.tsv` — per line: n_snv, frac_snv_with_ps, frac_reads_phased (of ref+alt reads), frac_alt_reads_phased, median tumor / normal depth, mean / median VAF, hVAF (alt / depth on the HP holding most phased alt reads, SNVs with ≥ 3 phased alt reads), alt HP purity (max(hp1_alt, hp2_alt) / phased alt), n SNVs with normal alt ≥ 2, germline sample size / median normal depth / mean normal VAF (sites with ≥ 10 reads), n pairs.

## Copy number: Wakhan segments are NOT available locally
`/big8_disk/boyu114/benchmark_data/CASTLE/wakhan_zenodo_21611881/` holds only:
`cna_profiles_visualization_castle.tar.gz` (per-chromosome PDFs), `benchmarking.tar.gz` (scripts + `profiles_{ont,hifi,ilmn}/<LINE>.nocen.bed`, which are per-het-SNP haplotype read counts `chrom pos count_a count_b` used as input to `profile_score.py`, not CN segments), `tools_cmd.tar.gz`, `timing_scripts.tar.gz`. The Wakhan / tool CN calls are in the not-downloaded `castle_benchmarks` (6.7 GB, `/big8_disk/boyu114/benchmark_data/README.md`). So the SNV tables have **no integer CN columns**; use the `loc_*` columns (tumor/normal depth ratio and HP1/HP2 allele depth at nearby hets) as a CN proxy, or fetch `castle_benchmarks` later.

## HG008 equivalent (not regenerated)
`lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer/hg008_ont_hp_counts_allcn.tsv` (12,263 ClairS-PASS SNVs inside NIST CNV v0.6 PASS segments; script `hg008_counts_allcn.py`, read rule from `lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/build_input.py` `count()`: hets within ±20 kb, MIN_INF 2, AGREE 0.7, MAPQ 20, no BQ filter, NIST full tumor-normal phased VCF).
Column mapping to this schema: chrom→chrom, pos→pos, ref_hp1→hp1_ref, alt_hp1→hp1_alt, ref_hp2→hp2_ref, alt_hp2→hp2_alt, ref_unphased→unphased_ref, alt_unphased→unphased_alt; ref_count = sum of ref_*; alt_count = sum of alt_*; cn_hp1 / cn_hp2 = NIST integer haplotype CN (no equivalent here). No ref/alt bases, ps, normal counts or loc_* columns. HG008 germline ρ was measured in autoexp 20261209 (REVIEW.md); no germline table here.

## Run of 2026-12-10 (14:13–14:58, 45 min wall, 12 workers; samtools CRAM decode is the bottleneck, ~1 min per 50 Mb per line)

| line | n SNV | SNV with PS | reads phased (ref+alt) | median depth T / N | median VAF | median hVAF | alt HP purity ≥ 0.9 | SNV normal alt ≥ 2 | pairs ≤ 10 kb |
|---|---|---|---|---|---|---|---|---|---|
| H1437 | 76,922 | 0.991 | 0.860 | 75 / 47 | 0.375 | 1.00 | 0.996 | 11,878 | 302,962 |
| H2009 | 137,324 | 0.984 | 0.807 | 95 / 28 | 0.500 | 1.00 | 0.995 | 269 | 137,000 |
| HCC1395 | 81,968 | 0.801 | 0.472 | 83 / 19 | 0.588 | 1.00 | 0.989 | 221 | 625,091 |
| HCC1937 | 15,843 | 0.996 | 0.908 | 152 / 24 | 0.276 | 0.40 | 0.993 | 46 | 1,377 |
| HCC1954 | 20,665 | 0.989 | 0.841 | 72 / 31 | 0.243 | 0.46 | 0.992 | 111 | 6,153 |

Data notes:
- HCC1395: 57% of its SNVs are in two dense clusters (chr6 28.9k, chr16 18.5k); only 67% of the chr6 SNVs get a PS (LOH / few hets), so the read-phased fraction is low (0.47).
- H1437: chr9 holds 27.7k SNVs (one dense cluster). On average, truth-SNV VAF in the normal is 2.6% of the tumor VAF (HCC1395: 0.4%), so there is about 2–3% tumor-in-normal signal; 11.9k SNVs have ≥ 2 alt reads in the normal.
- Germline normal VAF mean 0.49–0.50 in all lines.
- Intermediates `.../real/bulk/work/` (627 MB) and `.../real/bulk/cn_extract/` (CASTLE extract) still exist: the agent's deletion was blocked by the permission policy. Safe to remove by hand.
