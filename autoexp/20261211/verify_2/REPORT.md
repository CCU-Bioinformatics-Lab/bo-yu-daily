> 子代理原文（獨立驗證 2），主代理 2026-12-11 照原文存檔。

**Verdict:** the improvement is real and I found no leak. But the headline numbers count trees where only one arm was right, not totals, and the rescue biases hVAF downward.

**(1) Recount** (my scripts: `/bip8_disk/boyu114/main_work/autoexp/20261211/verify_2/work/v.py` and `v2.py`)
- I recomputed k_pre from the cluster files. It matched `score.tsv` on all 480 trees.
- The claimed 16/7, 23/3, 25/9 reproduce exactly, but they are trees where only F1s05 hit k_oracle vs trees where only F1u05 did.
- Totals, F1u05 → F1s05 (out of 160):
  - cn11: 42 → 51 (McNemar p 0.093, not significant)
  - cnmod: 38 → 58 (p 9e-5)
  - cnloh: 45 → 61 (p 0.009)
- Trees with more pure subclones reproduce as claimed: 15/4, 13/1, 13/4 (sign p 0.019, 0.002, 0.049). Total pure subclones: 35→47, 37→50, 31→40.
- Context: F1s05 still trails perfect phasing (F1 wins oracle hits 31–6, 20–12 and 31–8) and beats F0 (27–4, 28–3, 20–5).

**(2) Leakage: none found.**
- `snv_hp` is recomputed from the phased alt reads left after the drop, and k_pre/k_oracle are scored on the fully phased originals, identically for both arms.
- The rescue uses only purity, cn_hp and the observed counts; no truth fields.
- Both arms come from the same random draws. I re-derived the drop for all 425,480 SNVs: F1u05 matches exactly, and F1s05 equals F1u05 plus the moved reads (0 mismatches).
- Caveat: no simulated SNV has alt reads on both HPs (0/425,480). "All unphased alt reads belong to the own HP" is therefore exactly true here and would not be in real data. Per-read random unphasing is also unrealistic; real unphased reads come in whole regions.

**(3) Artefacts**
- Why it helps: the pre-clustering (`precluster.rs` at 08a1628) fits only phased own-HP reads. F1u05 therefore loses half the depth, and the rescue gives it back.
- Bias: the rescue splits all unphased ref reads by the depth share, while the unphased alt reads also came out of the own-HP share. The own HP gets about (1−share)·alt_unphased extra ref reads.
- Measured own-HP hVAF minus expected, on single-copy SNVs: original +0.006, F1u05 +0.014, F1s05 −0.061 (SD 0.096, 0.136, 0.113). So hVAF is pushed down, not up.
- CCF error still drops: MAP-tree CCF mean absolute error vs true CCF goes 0.103→0.079 (cn11), 0.115→0.099 (cnmod), 0.115→0.096 (cnloh). The bias does not turn into worse CCF.
- Over-splitting is negligible (1–5 trees per arm). Under-splitting stays dominant (F1s05 under k_oracle in 97–106 of 160).
- Trunk splitting is mixed: down in cn11 (81→70), up in cnmod (73→80), about level in cnloh (70→67).

**(4) Counterexamples by purity**
- Oracle hits, F1u05 → F1s05 (out of 40 trees):
  - cn11: p0.3 11→12, p0.5 6→13, p0.7 11→11, p0.9 14→15
  - cnmod: p0.9 12→22
  - cnloh: p0.9 13→15
- The gain sits mainly at p0.5 for cn11 and p0.9 for cnmod; elsewhere it is small (cn11 p0.3, p0.7, p0.9 change by 0 to +1).
- cnloh p0.9: pure subclones are 19 → 18, with 3 trees better under F1u05 vs 2 under F1s05.
- Trunk splits jump at p0.9: cnmod 16→30, cnloh 8→16.

**Suggested rewording:** "oracle-count hits 42→51 / 38→58 / 45→61 of 160 (only-one-arm-right trees 16/7, 23/3, 25/9; cn11 not significant). Gain mostly at p0.5 (cn11) and p0.9 (cnmod). Rescue biases hVAF by about −0.06."
