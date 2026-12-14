# Identifiability rule (fixed 2026-12-13 before scoring any holdout tree)

Data per SNV: alt a and depth d on the SNV's own HP (data_hp.tsv; 1+1, purity 1 so own-HP VAF = CCF). Pairs NOT used
(rule = what one bulk VAF sample can show; data_hp is identical across L20/L36/L111).
True model H1: K-component binomial mixture, CCFs = truth_tree true_ccf, weights = true SNV fractions per clone.

A clone is UNIDENTIFIABLE if either
 (R1) it has < 5 SNVs with >= 2 alt reads on its HP, or
 (R2) for some other clone j, merging i and j is not rejected: H0_ij = same mixture with i, j replaced by one component
      (weight w_i+w_j, CCF fitted by ML; all other components fixed at truth). T = 2[logL(H1) - max logL(H0_ij)].
      p = parametric bootstrap from fitted H0_ij (observed depths, labels redrawn by weights), B = 499; unidentifiable if p >= 0.05.
All K(K-1)/2 pairs are tested (parent/child, siblings, others). A tree is identifiable iff all its clones are.
CCFs clipped to [1e-4, 1-1e-4].

Failure split for baseline (majority of base_h1/h4/h5; per-metric majority as in hold/score.py), exact = 0:
 (a) tree unidentifiable; (b) identifiable and one-to-one majority = 0 (clustering wrong);
 (c) identifiable, one-to-one = 1, exact = 0 (ordering wrong). Extra for (c): number of sum-rule-feasible labelled trees
     given TRUE clustering (feasible_trees.py); > 1 means ordering is ambiguous from VAF alone.
