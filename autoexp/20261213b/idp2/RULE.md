# IDP2: identifiability under realistic read errors (fixed 2026-12-14 before running any test)

Question: with realistic read errors, how many first-holdout trees stay identifiable with VAF only and with VAF + pairs?

Data: first-holdout trees re-simulated (seeds 2001-2120, K 3/4/5 by 40s; settings exactly as `../hold/run.sh` L36, L111)
plus `--noise-profile ont --artifact-frac 0 --pair-read-error 0.026` (frozen diplosim d3e4d2c, `sim.sh`):
HP mis-tagging 0.002 per read (ONT_PROFILE), no artefact SNVs (checked: same SNV rows and truth_tree as hold),
pair reads alt->ref error 0.026. Output `/bip8_disk/boyu114/autoexp_20261213b_data/idp2/<setting>/s<seed>/in`.

Rule = `../idp/RULE.md` (VAF + pairs) and `../ident/RULE.md` (VAF only), with exactly ONE change in the model:
- VAF term uses a per-read error E_vaf = 0.01 (HG008's measured HP mis-tag 0.95%; not tuned):
  a_s ~ Bin(d_s, c'(z_s)), c' = c(1 - E_vaf) + (1 - c) E_vaf, c clipped to [1e-4, 1-1e-4] first.
  The parametric bootstrap draws a from the same c' under H0.
- Pair model: eps = 0.026 in both L36 and L111 (as L36e in idp); pattern floor E = 1e-3 unchanged.
Everything else unchanged (R1: < 5 SNVs with >= 2 alt reads on own HP; H0_ij merge with other CCFs/weights/tree at truth;
B = 499, early stop at 24 exceedances for the pair version (as idp); alpha 0.05; tree identifiable iff all clones are).

Runs: `idp2.py` (VAF + pairs) and `ident2.py` (VAF only = ident.py with the same E_vaf), both on idp2 L36 and L111 data.
Reported next to the error-free numbers (VAF only 46; VAF + pairs L36 72, L111 79).
Mis-specification left in on purpose: the model uses E_vaf 0.01 while the data were simulated with 0.002 (HG008-like
caution, conservative for identifiability).
