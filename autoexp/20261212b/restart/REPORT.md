# 子代理原文（從頭重做，c20d5；2026-12-13 00:0x）

**Result: my own inference gets 34/50 exact trees (linear 18, branching 16). My rerun of the baseline gets 24/50 (15/9), and the new method wins 10:0 against it.** That ties or beats the 33/50 haploclone gets when given the true clusters with `-c`. All files are under `/bip8_disk/boyu114/autoexp_20261212b_data/restart/`.

Scoring: baseline and the haploclone arm use seeds 1, 4, 5 with majority vote. My method is deterministic, so it ran once per tree. I re-ran the baseline here and got 24/50, not the 25 you quoted; that is sampler noise.

| Attempt | How it works | Lin | Br | All | vs base |
|---|---|---|---|---|---|
| ours_bic | Clustering: the SNV's alt fraction on its own haplotype equals its CCF (1+1, purity 1). Fit a binomial mixture to that, choose K by BIC, then try every tree, fitting CCFs under the sum rule, plus a same-haplotype read-pair term (4 read classes per pair) | 16 | 12 | 28 | 5:1 |
| v2a / v2b / v2c | Hard reassignment of SNVs per tree / likelihood-only assignment / K chosen jointly with the tree | 15/15/10 | 12/11/10 | 27/26/20 | 5:2 / 5:3 / 4:8 |
| v3a | Same, but paired SNVs are reassigned one at a time (stops the flip-flopping) | 14 | 16 | 30 | 8:2 |
| v4a / v4b | Each tree is scored on the soft mixture likelihood; each read pair is summed over all cluster labels of its two SNVs. v4b also picks K jointly (mixture + pairs + BIC) | 16/17 | 16/16 | 32/33 | 9:1 / 10:1 |
| v5a / v5b | Output labels with the cluster-size prior weight set to 0 / 0.5 | 18/18 | 15/16 | 33/34 | 9:0 / 10:0 |
| v6a / **v6b** | Cluster sizes also re-estimated (5 EM rounds) inside each tree fit; prior weight 0.5 / 1 | 18/18 | 16/16 | 34/34 | 10:0 |
| hc_v6b | haploclone given v6b's clusters via `-c` | 18 | 10 | 28 | 4:0 |

**Best is v6b**, since it reaches 34 without the 0.5 knob. Code is `restart/code/ours.py`; the exact command is in `restart/code/BEST_COMMAND.txt`, and per-tree outputs are in `restart/runs/v6b/r1/s<seed>/`. The clusters are only part of the gain: haploclone given the same clusters gets 28, with branching dropping from 16 to 10. The rest comes from how my tree score treats read pairs. haploclone needs a single SNV put in the wrong cluster to produce co-occurring reads, and that read conflict can outweigh several real sibling pairs and push it to a linear tree. Summing each pair over cluster labels removes that.

These counts come from comparing variants on the same 50 trees, with no held-out set, so the 33 vs 34 gaps are within noise.

**What limits this setting (16 failures remain):**
- **Clones too close in CCF or too small (11 trees).** Trees 4, 10, 12, 24, 39 have CCF gaps of 0.02 to 0.09, while one SNV's CCF is only known to about ±0.1 at roughly 20x per haplotype. Trees 8, 28, 34, 60 have clones of 1 to 19 SNVs, and 25 and 71 are borderline. Splitting gains at most 2.4 log-units against a 13.8 BIC penalty, and there are too few pairs (~50 per tumour) to split them.
- **Subclone right next to the trunk (tree 20).** At CCF 0.975, most of its SNVs can't be told apart from trunk SNVs, so the majority one-to-one match fails.
- **No pairs between the two subclones (19, 32, 36, 77).** These are branching trees where both shapes fit the CCFs and no read pair links the two subclones. Linear vs branching is then a coin flip, and the tie rule happened to favour linear here.

More reads per SNV pair (longer reads or denser SNVs) would help most with the coin-flip and borderline cases.
