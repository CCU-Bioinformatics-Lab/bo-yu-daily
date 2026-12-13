# Identifiability with same-read SNV pairs (fixed 2026-12-13 before scoring any holdout tree)

Extends `../ident/RULE.md` (VAF-only). Question: do same-read pairs make clones identifiable that one bulk VAF sample
cannot separate, and how does that depend on read length? Upper bound: true parameters throughout.

Data per tree: SNV alt a / depth d on its own HP (data_hp.tsv, rows with snv_hp HP1/HP2; identical across settings) and
pairs.tsv of the setting (rows with n11+n10+n01+n00 = 0 dropped; pairs touching a dropped SNV dropped).
Settings: L20, L36, L111 (eps = 0) and L36e (eps = 0.026, the value used to simulate it). Seeds 2001-2120.

Model (generative; labels z_s iid ~ w; given labels, VAF and pair counts independent):
- VAF: a_s ~ Bin(d_s, c_{z_s}), c clipped to [1e-4, 1-1e-4] (as ident).
- Pair (s,t) with n_st spanning reads: (n11,n10,n01,n00) ~ Mult(n_st, q(z_s,z_t)). True patterns from cell fractions:
  A ancestor-or-equal of B -> p11 = c_B, p10 = c_A - c_B, p01 = 0, p00 = 1 - c_A (and symmetric);
  unrelated (siblings, or different roots of a forest) -> p11 = 0, p10 = c_A, p01 = c_B, p00 = 1 - c_A - c_B.
  Negative entries clipped to 0, then renormalised to sum 1
  (implementation fix 20:33, before any result: without it invalid H0 forests gave sums > 1 and the bootstrap crashed). Read error (alt->ref per SNV per read, prob eps):
  q11 = p11 s^2, q10 = p11 s e + p10 s, q01 = p11 s e + p01 s, q00 = p11 e^2 + (p10+p01) e + p00 (s = 1-eps, e = eps).
  Floor: q <- q(1-4E) + E, E = 1e-3 (as scratch/sc2).
- Likelihood = sum over all labels, computed exactly per connected component of the pair graph (multinomial
  coefficients dropped; they cancel in the LR).

H1: true clones, true_ccf from truth_tree, weights = true SNV fractions per clone, true tree (ancestor relations).
H0_ij: clones i, j replaced by one clone m with weight w_i + w_j; all other CCFs, weights fixed at truth.
  Tree: m placed anywhere — every rooted forest on (others + m) whose ancestor relations among the others equal the
  truth's; for each, c_m fitted by ML on [min(c_i,c_j)-0.1, max(c_i,c_j)+0.1] ∩ [1e-4, 1-1e-4]
  (11-point grid, then bounded Brent around the best grid point); H0 = max over forests and c_m.
T = 2[logL(H1) - logL(H0_ij)], VAF + pair terms.
p: parametric bootstrap from the fitted H0_ij (best forest, c_m): labels redrawn by weights, a ~ Bin(observed d),
  pair counts ~ Mult(observed n_st, q under H0 with the same eps); each replicate refits H0 (all forests) and
  recomputes H1 at truth. B = 499, p = (1+#{T_b >= T})/(B+1). Early stop once #{T_b >= T} reaches 24
  (p >= 0.05 is then certain; reported p is then a lower bound). Pair ij not rejected if p >= 0.05.
Unidentifiable clone: R1 unchanged (< 5 SNVs with >= 2 alt reads on own HP), or in some not-rejected pair (R2+pairs).
Tree identifiable iff all clones are. Reported against ident's VAF-only result (46/120).
Informative pairs for merge ij: spanning-read pairs with both SNVs in {i, j} (by true label), and pairs with exactly
one SNV in {i, j}.
