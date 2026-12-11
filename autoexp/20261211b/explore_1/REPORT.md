# 子代理原文（explore_1：真實 ONT 細胞株同讀數共現 vs diplosim，2026-12-11）

## explore_1 (autoexp 20261211b): same-read co-occurrence of somatic SNV pairs in real ONT lines compared with diplosim_cn4

**Bottom line**
- The current `--pair-copy-reads` copy model is right where it matters most: it does not produce impossible four-gamete pairs at 1–2 copies, and for multiplicity-1 SNV pairs more than 5 kb apart, the share on the same copy vs different copies matches chance.
- It gets two things wrong:
  - It places multiplicity ≥2 SNVs on overlapping copy sets that cannot happen in a real copy tree, so it produces 2–8% four-gamete pairs at c ≥ 3 (47–67% for (2,2) pairs at c=3). Real data has about 0%.
  - It has no read-level errors. Real data has about 1.2–1.8% discordant reads per pair (0.4–1.0% at base quality ≥ 20).
- Real four-gamete pairs are rare (0.2–1.8%) and come from base-call errors at low base quality, not from phasing switches.
- **New data problem:** the HCC1937 tumour CRAM holds exact duplicate records. 36.6% of reads appear twice (same name, flag, position and CIGAR), so all earlier HCC1937 depth and per-SNV counts are inflated about 1.37× (152 vs roughly 111 unique). The normal CRAM and the other 4 lines have no duplicates.

**Setup**
- Lines: H2009, H1437, HCC1954, HCC1937. HCC1395 was skipped (47% of reads phased, doubtful Wakhan).
- Read-level extraction from the tumour CRAMs (MAPQ ≥ 20, base quality ≥ 10, also a base quality ≥ 20 rerun). Read HP comes from the ClairS tumour-phased hets, using the 20261210 rule.
- Pairs counted per HP, pairs up to 30 kb apart. A pair needs ≥ 8 spanning reads, and a pattern counts if it has ≥ 2 reads.
- Each pair also gets the own-HP copy number c (Wakhan major/minor plus local het depth), as in the 20261211 run.
- **Wakhan ploidy solutions:** I extracted all of them from the tarball and used rank 1 everywhere: H2009 2.39 (its only one), H1437 2.87, HCC1954 4.59, HCC1937 4.29.
  - The alternatives have implausible purity for a cell line (H1437 0.35, HCC1954 0.46), except HCC1937 2.24 (purity 0.98), which I also ran.
  - Co-occurrence picks the WGD solution for HCC1937. Under 2.24, single-copy regions show 12% split pairs (impossible with one copy unless there are subclones). Under 4.29 that is 1.6%.
- **Sims:** 4 clones, 5000 SNVs, 80% truncal, purity 1, depth and density matched per line, 30 kb reads, `--cn-contiguous`, no-WGD vs WGD (`--clonal-wgd true --post-wgd-loss 0.3`), `--pair-copy-reads` vs independent, 3 seeds. 44 of 48 ran; 4 failed on the duplicate-position assert, and my rerun script was blocked by the permission check.

### Q1. Pairs per SNV, spanning reads, class mix by state (base quality ≥ 10; columns cis / nested / split / four-gamete)

| | c=1 | c=2 | c=3 | c≥4 |
|---|---|---|---|---|
| real H2009 | .87/.12/.01/.002 | .57/.37/.06/.006 | .84/.13/.02/.003 (cluster) | .46/.45/.06/.018 |
| real H1437 | .97/.03/0/0 | .61/.33/.03/.003 | .56/.28/.13/.006 | .27/.39/.30/.014 |
| real HCC1954 | .82/.15/.02/.005 | .52/.21/.22/.006 | .79/.09/.11/0 | .39/.20/.32/.004 |
| real HCC1937 | .72/.25/.02/0 | .43/.43/.08/.002 | .26/.41/.27/.003 | .19/.35/.40/.005 |
| sim WGD copy, H2009 (all SNVs) | .46/.17/0/0 | .26/.48/.17/0 | .13/.51/.22/**.048** | .10/.51/.29/**.035** |
| sim WGD independent, H2009 | – | .18/.47/.02/**.25** | –/–/–/**.38–.41** | – |

Full tables: `pair_classes.tsv` (and `.bq20.tsv`), by state and by c.

**By multiplicity pair (m1, m2) and copy count c** (`mclass.tsv`):
- (1,1), c=2, pairs more than 5 kb apart: real cis/split about 0.42–0.51 / 0.37–0.44, matching the 50/50 chance split. At c=3 real cis about 0.26–0.27, chance is 1/3. At c=4 about 0.22, chance is 1/4. The sim matches here.
- Below 1 kb, real (1,1) pairs are 88–94% cis: local clusters on one copy.
- (2,2) at c=3: real cis 0.78–0.89 and four-gamete ≤ 0.02 (H2009 n=200, H1437 n=208, HCC1954 n=60, HCC1937 n=43). Sim copy model: four-gamete 0.47–0.67.
- (2,2) at c=4: real is cis or split (HCC1937 .68/.23, HCC1954 .47/.34), four-gamete 0. Sim four-gamete 0.55.

**Pairs per SNV and spanning reads:**
- Real pair evidence is extremely clustered.
  - The top 1% of 1-Mb windows hold 56% of pairs in H1437, 51% in HCC1954, 20% in H2009 and 10% in HCC1937. Sim: 4–9%.
  - H1437 averages 33–37 pairs per SNV in 1+1 (chr9 cluster) against 0.6 in sim.
  - Median partners per SNV: real 1–3, max 61–174; sim max 3–8 (`ppsnv.tsv`).
- Median spanning reads per pair is about half the sim's: c1 is 12–14 real vs 23 sim (H2009, depth 95), and 8 vs 17 (HCC1954).
- The fraction of reads spanning both SNVs falls more gently with distance in real data: 0.17–0.27 at 25–30 kb vs 0.09 in sim (`decay.tsv`). Real reads are N50-like (H2009 median 16 kb, q90 42 kb), whereas sim reads are fixed at 30 kb.
- Sim pair depth runs 1.16× the SNV's HP depth at short distance. Pair reads are drawn separately from the SNV counts and are not consistent with them.

### Q2. Four-gamete pairs: how often, why, and the error rate a clusterer must tolerate
- **How often** (pairs with ≥ 8 spanning reads, at c = 1/2/3/≥4):
  - H2009: 0.2 / 0.6 / 0.3 / 1.8%
  - H1437: 0.02 / 0.3 / 0.6 / 1.4%
  - HCC1954: 0.5 / 0.6 / 0 / 0.4%
  - HCC1937: 0 / 0.2 / 0.3 / 0.5%
  - Number of four-gamete pairs: H2009 845, H1437 192, HCC1954 15, HCC1937 11.
- **Errors explain them** (`errmodel.tsv`):
  - Per-read, per-SNV alt→ref rate ε = 0.63–0.91%, measured on c=1 pairs where both SNVs have hVAF ≥ 0.85 (64k–473k pairs in H2009/H1437).
  - Predicted four-gamete share from ε alone vs observed: H2009 0.95% vs 0.57% at c2; H1437 0.19% vs 0.28%; HCC1937 0.17% vs 0.25%. HCC1954 is 0.08% vs 0.6%, but that is 6 pairs.
  - The minority class almost always has just 2 reads, a median 5–10% of the alt-carrying reads (`diag_summary.tsv`).
  - Minority reads have low base quality at the ref-called SNV (mean 18–21) vs 28–36 in genuine split/nested discordant reads.
  - Their HP agreement is the same as majority reads (0.991–0.995), so this is not phasing switches, and MAPQ is 60.
- **Copy structure does not produce them:** the copy sets of real SNVs are nested or disjoint (consistent with a copy tree), so error-free data gives no four-gamete pairs even at c ≥ 3.
- **Trans control** (SNVs on opposite HPs; a read with alt at both is impossible): 0.08–0.18% of tagged reads, 0.19–0.25% of untagged reads. This is the chimera/misassignment floor (`trans_summary.tsv`). HCC1937 untagged reads are 9.7% (n=659), suspect.
- **Error rate to tolerate:** discordant reads in pairs that should be pure cis are 1.2–1.8% per pair-read at base quality ≥ 10, and 0.4–1.0% at base quality ≥ 20.
  - Base quality ≥ 20 removes about 3–11% of pairs.
  - It cuts four-gamete to ≤ 0.1% at c ≤ 3 (H1437 c≥4 0.6%).
  - It halves false "nested" pairs in single-copy regions (H1437 3.4% → 1.5%; H2009 c1 11.8% → 8.9%).
  - So a clusterer should use base quality ≥ 20 and still allow about 1% discordant reads per pair; a pair with a 2-read minority is not reliable evidence.

### Q3. Other real vs sim differences, ranked by how much they could change tree reconstruction
1. **Non-tree copy sets in the sim** (`pattern_weights_copy`, `src/pairs.rs`: each position draws a cyclic run of m copies from a hash anchor). This produces impossible four-gamete pairs at c ≥ 3 and too few cis pairs for m ≥ 2. Fix: draw mutated-copy sets from a per-segment copy tree (nested/disjoint), with m=1 SNVs on random copies. The independent mode (no `--pair-copy-reads`) is much worse: 17–41% four-gamete pairs.
2. **No read/base errors in sim pairs.** Real data has about 1.5% discordant reads, which creates false nested pairs in single-copy regions (3–15%) and rare four-gamete pairs. Without this, any co-occurrence clusterer is tested on unrealistically clean data. Candidate: one per-read allele-flip ε of about 0.005–0.009, or tie it to the base-quality filter.
3. **Pair evidence concentrated in hypermutated clusters** (APOBEC/kataegis-like: real <1 kb gaps are 2.4–10× uniform; same HP for 72–96% of neighbours under 1 kb vs 50% in sim; `spacing.tsv`). Most real pairs are cis pairs from local clusters that say little about the tree, while sparse regions give 0.1–0.3 pairs per SNV. Sim `--cis-cluster-frac` was not used here, but needs a heavy tail.
4. **Untagged reads:** real untagged share among pair-spanning reads is 7–36% (HCC1954 highest, H1437 lowest; higher at mid distances); sim 0. Read lengths: the sim's fixed 30 kb overstates pair depth at 5–20 kb and cuts off at 30 kb.
5. **HCC1937 duplicate records:** about 1.37× inflated depth, with correlated read copies inflating apparent read support. Earlier HCC1937 numbers (depth 152, ρ, sim coverage) should be redone with unique-read counting. My pair counts deduplicate by read name.
6. **Earlier findings confirmed:** sims with `--cn-contiguous` now have a contiguous CN state (neighbour change 0.004 vs real 0.001–0.034). The c=1 split share (1.6–2.3%) is consistent with small subclones in HCC1954/HCC1937.

### Files
- Scripts and summary tables: `/bip8_disk/boyu114/main_work/autoexp/20261211b/explore_1/work/`. Tables: `pair_classes{,.bq20}.tsv`, `mclass.tsv`, `errmodel.tsv`, `diag_summary.tsv`, `trans_summary.tsv`, `decay.tsv`, `ppsnv.tsv`, `spacing.tsv`.
- Bulky outputs: `/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/`, holding `reads/` (841 MB per-read calls), `pairs/` (26 MB), `sims/` (65 MB), `castle/` (all Wakhan solution beds).
- **Rerun** (from `work/`):
  1. `job run expl_extract -- bash -c 'for L in ...; do for c in $(seq 1 22); do echo $L chr$c; done; done | xargs -P 4 -n 2 python3 extract.py'`. `extract.py` refuses to redo a line/chromosome while its `.lock` file in `reads/<LINE>/` exists.
  2. `python3 pairs.py LINE [20]`
  3. `python3 annotate.py LINE SOLUTION`
  4. `python3 analyze.py` and `BQSUF=.bq20 python3 analyze.py`
  5. `python3 errmodel.py; python3 mclass.py H2009 H1437 HCC1954 HCC1937; python3 diag.py LINE; python3 diag_summ.py ...; python3 decay.py ...; python3 ppsnv.py; python3 spacing.py`
  6. Sims: `bash run_sims.sh`
- **Not deleted:** the permission policy blocked deletion. The bulky `reads/` (841 MB) is needed only to rerun `diag.py`. Regenerable large files in `work/` that can go by hand: `pairs_annot_*.tsv.gz` (about 20 MB), `diag_reads_*.tsv.gz`, `snv_*.tsv.gz`, `an_*.txt`, plus the `*.lock` files in `reads/<LINE>/`.

### Caveats
- Absolute c is uncertain in H1437 (its Wakhan depth ratios do not fit).
- m_est = round(hVAF·c) mixes subclonal SNVs into m=1.
- The pattern threshold of ≥ 2 reads is ad hoc. A threshold of max(2, 10% of reads) gave similar results (`s_*` columns).
- Sims are few seeds with 5000 SNVs each.
