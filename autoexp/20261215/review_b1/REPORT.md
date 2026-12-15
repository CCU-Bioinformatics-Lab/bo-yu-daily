（子代理原文，瓶頸反駁 B1，2026-12-15 16:2x；主代理未改寫）

I reviewed the LOG baseline section, diag_a7c.txt, split_oracle_a7c.txt, diag.py and split_oracle.py. Numbers below are my own recount of the two text files.

**(1) Does M1 target the exact-tree bottleneck? Mostly no. Upper bound about 1–3 trees, 11 at the very most.**
- Of the 23 parent-child pairs with 2LLR > 6, 10 sit in trees where K is already right and only 12 in under-split trees (oracle lines joined to diag by seed).
- In a K-right tree, a second test that can only add clusters pushes K to K+1. That tree gets worse unless the extra cluster is absorbed at the same time.
- Trees whose every merged pair is parent-child with 2LLR > 6 number 11: 8 K-right with an extra cluster, 2 under-split with an extra, 1 under-split with no extra.
- So by splitting alone, only 1 tree becomes clean; 3 if the extras also go away; 11 only if M1 also removes the wrong extra cluster.
- The oracle uses true labels and true CCFs, so these counts are optimistic. The "+3 to +6" in the LOG is a stretch.

**(2) Evidence that the bottleneck is elsewhere, and it is in the files.**
- **Correct K does not make a tree exact.** 64 trees have K right, but only 30 have no merge and no extra cluster, and only 26 are exact. Even perfect clustering leaves 4 trees wrong in shape.
- **Merge plus extra looks like a misplaced cut, not a missing cluster.** 27 K-right trees have this pattern (21 with one merge and one extra, plus 6 more). The merged "small" clones are often not small: s3033 merges 260/229 with an extra of 149, s3040 merges 172/328 with 153, s3059 merges 209/135 with 93, s3106 179/119. The method found the right number of components but put the boundary in the wrong place.
- **"Invisible tiny clones" explains only part of it.** It fits the under-split trees (73/118 merged pairs have the smaller clone ≤ 50 SNVs; 72/118 have CCF gap < 0.1). It does not fit these K-right trees.
- **The oracle leaves out the cleanest pair signal.** It scores only parent-child pairs, but 47/118 merged pairs are siblings or cousins. Those clones are mutually exclusive, so pairs between them should show n11 ≈ 0, which is likely the strongest evidence of all.

**Bugs that change the numbers:**
- **diag.py, missing clones:** `obs = size>0` filters nothing, and a true clone with no SNVs in `<arm>_map.tsv` gets `to_pred = None`. That is the only way the 7 "k_right, no merge, one extra" trees can exist, so their K-right label is spurious (really K−1 clones seen, then over-split). Several unmapped clones would also land together under key None and be reported as "merged".
- **Tie-breaking differs:** diag.py takes the largest cluster id on ties, split_oracle.py takes the first one seen. That is why parent-child merges are 67 in diag but 70 in the oracle. The intermediate measure's denominator is inconsistent.
- **Pairs inside one group are counted pairwise:** a group of 3 merged clones counts as 3 pairs, which inflates the 118 total (see the m3/m6 trees).

**(3) A more promising attempt: keep K fixed and fix the assignment.**
Keep A7's K. Then refine which cluster each SNV belongs to by combining the VAF likelihood with a pair likelihood (n11/n10/n01 against the SNV's partners, both nesting and sibling exclusivity), via EM or Gibbs. Add one K-preserving move: merge the extra cluster into its majority-clone cluster and, in the same step, split the merged cluster along the pair evidence. Accept only if the joint likelihood improves.
- Target: the 27 merge-plus-extra K-right trees, plus the 4 clean-but-wrong-shape trees through tree choice.
- Before running, fix diag.py's None and tie-break handling and add sibling/cousin pairs to the oracle. That will show how many of the 27 have usable pair evidence.
