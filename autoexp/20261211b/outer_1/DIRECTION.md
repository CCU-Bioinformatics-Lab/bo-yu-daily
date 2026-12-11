# 子代理原文（外圈 1 方向 subagent，2026-12-11）

**Recommended action: change representation.** Use the HP-aware external clusterer (F1m2) to find clusters, and use haploclone only to build the tree from them (`-c`). Candidate A below is the one I recommend. B and C are alternatives. For grounding I only listed the data directory and read one data_hp.tsv and one score.tsv header. I ran no experiments.

---

### Candidate A (recommended): F1m2 clusters into haploclone -c
**Surprises:** 1, 3, 5. All three point to haploclone's HP pre-clustering as the weak step, not the HP signal itself. It only fits SNVs whose own HP has one copy, so it fails when CN is rounded up (1). It does worse with partial phasing while the external EM is monotone (3). Its advantage shrinks under subclonal LOH (5).

- **Hypothesis:** feed haploclone the clusters from the HP-aware EM, which sums over multiplicity for any own-HP CN. That should recover the HP gain the EM already shows at the tree level. Expected on the subwgd, subloh and t4 partial-phasing grids, against F1 and F0m2 via `-c`:
  - pure subclones (≥70% purity) up by ≥ +8/240, the same order as the equal-depth HP gain in surprise 2;
  - tree_exact up by ≥ 5 percentage points;
  - pure subclones going up steadily with phasing fraction (0 → 25 → 50 → 100%).
- **Alternative explanations:**
  - The EM's gain could come from its multiplicity sum, not from HP. The control is F0m2 clusters given to `-c` in the same way.
  - haploclone's tree search under fixed clusters could itself be the limit. If F0m2→`-c` and F1m2→`-c` reach the same tree_exact even though the clusters differ, that is the case.
- **Abandon if:** F1m2→`-c` beats F0m2→`-c` by < +3 pure subclones and < 2 points of tree_exact across all grids. Also abandon if the partial-phasing curve is still not monotone once haploclone only places clusters.
- **Parameter range:**
  - phasing fraction 0 / 0.25 / 0.5 / 1;
  - purity 0.3–0.9;
  - CN classes none / submod / subloh / subwgd, leaving out clonal WGD (all methods fail there);
  - existing seeds only, no new simulation.
- **30-minute probe:** take the existing `F0m2/clusters` and `F1m2/clusters` on one subloh grid (purity 0.5 and 0.7) and the t4 partial-phasing configs. Convert them to `-c` input and run haploclone run-only in parallel on about 40 cores. Score with the existing scorer and compare to F1/score.tsv and F0b/score.tsv. If the pure-subclone and tree_exact deltas match the expected sign on ≥2 of the 3 configs, roll out to all grids.

### Candidate B: an exchange rate between HP and depth
**Surprises:** 2, 4.

- **Hypothesis:** HP's value is an effective depth multiplier. The 40×+HP result should equal total reads at some depth d* between 40× and 100×. Reporting "HP is worth d*/40× depth" is more honest than "HP helps", and it ties into the information limit in surprise 4. Expected: pure subclones against depth is concave, and 40×+HP (27–33/240) sits at d* ≈ 55–70×.
- **Alternative explanation:** the HP gain may not scale like depth. It could be confined to CN-asymmetric segments, which would mean HP gives qualitatively different information and is not a depth substitute. Check this by splitting the gain into SNVs on CN-asymmetric vs symmetric segments.
- **Abandon if:** the curve is so flat or noisy across seeds that d* cannot be bracketed within ±15×. Also abandon if the HP gain sits entirely in the asymmetric-CN subset, in which case report that instead.
- **Parameter range:**
  - depth 40, 50, 60, 70, 80, 100× (binomially thin the 100× t3 counts, which needs no simulator change);
  - the same clusterer throughout (F0m2 vs F1m2);
  - the t3 configs.
- **30-minute probe:** thin the t3 100× data.tsv to 50/60/70/80×. Run only F0m2 on these (the cheap external EM), score pure subclones, and interpolate where the 40× F1m2 value falls.

### Candidate C (change direction): co-occurrence for topology, not clustering
**Surprise:** 5, and the 0-pure-subclone WGD failure. HP helps CCF estimation little once CN events exist. Same-read co-occurrence is the long-read feature that can tell sibling clones from a linear chain directly. Two SNVs on one read are either seen together (ancestral) or never together (siblings).

- **Hypothesis:** among trees where clusters are correct but the tree is wrong (count_ok=1, tree_exact=0), co-occurrence evidence turns ≥30% into exact trees. This is distinct from the separate effort, which uses co-occurrence to cluster under WGD.
- **Alternative explanations:**
  - Most count_ok-but-wrong trees may come from impure clusters, not topology ambiguity.
  - At about 1000 SNVs per genome, pairs of SNVs within read length are too rare to matter.
- **Abandon if:** fewer than 15% of count_ok trees fail only on topology. Also abandon if the expected informative pairs per clone pair is < 5 at a realistic SNV count and read length.
- **Parameter range:**
  - read N50 10–50 kb;
  - SNV count 1k–20k (the simulator's default-off co-occurrence option, already merged);
  - designed sibling-LOH trees E0–E5.
- **30-minute probe:** this is pure analysis with no new runs.
  1. From the existing score.tsv files, count trees with count_ok=1 & tree_exact=0, and check how many have exactly the true clusters (purity ≥0.9) but the wrong parent.
  2. Estimate informative pairs analytically as n_SNV² × read length / genome size, split by clone pair.
  3. Run the grid/cooc_* data, which already exists, only if both checks pass.

---

**Ordering:** start with probe A (about 30 minutes, no simulation, fits the 22:00 deadline). Run probe B's thinning in parallel, since it shares no compute. Hold C unless A's control shows that haploclone's tree search, not its clustering, is the limit.
