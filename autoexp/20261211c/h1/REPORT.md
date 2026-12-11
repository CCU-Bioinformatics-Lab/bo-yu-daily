（子代理原文節錄，H1：haploclone `--precluster-segstate`；主代理未改寫，只省略重跑段落的格式。完整檔案在 /bip8_disk/boyu114/autoexp_20261211c_data/h1/）

## Summary
Added opt-in flag `--precluster-segstate` to haploclone. Outputs match mclust8.py: on E5 one-to-one 38/80 vs mclust8 40/80, no cell off by more than 1/20 (target ≤2/20 met). E0 78 vs 80 (no cell more than 1 lower). E3 better than mclust8: 70 vs 61. Flag off → bit-identical to base binary; cargo test passes. Not finished: deletion of intermediates was denied (~330 MB left).

## Code changes
Worktree /bip8_disk/boyu114/autoexp_20261211c_data/haploclone_wt, branch precluster-segstate-20261211c from main a4fb55f. Not pushed, not merged; exp/float-variants untouched.
- 6c3a016 feat: src/data/precluster/segstate.rs (new), src/data/precluster.rs (segstate option, default false, early dispatch), src/main.rs (flag; meta.json and stderr line change only when on).
- c2b80d3 docs: one line in docs/decisions.tsv.
What the flag does: HP SNVs = mclust8 model ported exactly (cases i/ii/iii, m_b=0 only if b<a, subclonal m=1 up to 2 only inside gained state; CCF grid 0.01–1, tol 0.02; top cluster all configs). SNVs without HP (fix #7) = mclust9 rule (total reads, m ≤ major CN), fitted together with phased SNVs. K by BIC 1..6 as mclust8. --precluster-rho → beta-binomial, else binomial. Missing seg_* → rounded cn_hp1/cn_hp2 with phi=0; else 1 copy per hap.
Deliberate difference: EM starts = 3 random + K−1 "split" starts from best K−1 centres. Random-only was stuck on E3 c100 p0.7 (2/20 vs mclust8 6/20); 30 random starts found the one-to-one 0.32/0.19 solution → mclust8's 3 starts are also start-sensitive. With split starts that cell went to 11/20. Speed ~0.6 s/tree vs ~4 s mclust8.

## Checks
Bit-identical: 6 inputs (E0/E3/E5 × c100/c200, both purities) with full run_g5.sh settings, base (08a1628) vs new build without flag: identical bytes in all 60 compared files except 6 run logs (path text and interleaved chain-line order; identical after normalising and sorting). cargo test --release: all pass incl. new configs_follow_mclust8 and wgd_subclone_is_not_aliased.

## Comparison (seeds 101–120; one-to-one; flag / mclust8 / mclust9 / haploclone default / agree flag–mclust8)
| cell | flag | mclust8 | mclust9 | default | agree |
|---|---|---|---|---|---|
| E0 c100 p0.7 | 19 | 20 | 20 | 18 | 19 |
| E0 c100 p0.9 | 20 | 20 | 20 | 19 | 20 |
| E0 c200 p0.7 | 19 | 20 | 20 | 17 | 19 |
| E0 c200 p0.9 | 20 | 20 | 20 | 20 | 20 |
| E3 c100 p0.7 | 11 | 6 | 6 | 14 | 13 |
| E3 c100 p0.9 | 19 | 16 | 16 | 17 | 17 |
| E3 c200 p0.7 | 20 | 19 | 19 | 20 | 19 |
| E3 c200 p0.9 | 20 | 20 | 20 | 5 | 20 |
| E5 c100 p0.7 | 0 | 1 | 1 | 0 | 19 |
| E5 c100 p0.9 | 1 | 1 | 1 | 0 | 18 |
| E5 c200 p0.7 | 19 | 19 | 19 | 0 | 20 |
| E5 c200 p0.9 | 18 | 19 | 19 | 0 | 19 |
Totals /80: E5 38/40/40/0; E0 78/80/80/74; E3 70/61/61/56.
With 40% SNVs randomly snv_hp=NA (fix #7 test), totals /80: E0 78/58/79/63; E3 63/30/57/49; E5 39/24/39/0; all 240: 180/112/175/112.

## Discrepancies
Remaining per-tree differences = EM local optima (E3 c100 p0.7 s109, E5 c100 p0.9 s106) or near-identical fits differing by a few SNVs (E0 c100 p0.7 s120). RNG differs from numpy. E3 c100 p0.7 still below haploclone default (11 vs 14), same start sensitivity; 30 random starts fixed 2 of 3 trees checked; default left at 3 random + split starts.

## Rerun
Scripts in /bip8_disk/boyu114/autoexp_20261211c_data/h1/ (gen.sh, cmp.sh, score.py, bitid.sh). Build: cd haploclone_wt && cargo build --release. haploclone_base's bootstrap starts up to 16 threads regardless of RAYON_NUM_THREADS → use taskset (load reached ~150 without it).
Files: h1/table_hp.tsv, table_na.tsv, per_hp.tsv, per_na.tsv, cargo_test.log. Left behind (deletion denied): h1/target_v2 (248 MB), h1/bitid (11 MB), h1/v1 (4 MB), h1/t, h1/per.tsv. h1/in (66 MB) reusable.
