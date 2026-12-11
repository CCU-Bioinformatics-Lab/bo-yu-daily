# 子代理原文（diplosim 設計樹輸入，2026-12-11）

`--design FILE` is in diplosim on branch `design-tree-20261211b`. Without `--design` the output is bit-identical to the old binary, and `cargo test --release` passes (30 of 30). One step is not done: the scratch dir `/bip8_disk/boyu114/main_work/autoexp/20261211b/designs/work/` (21 MB) is still there because the permission check refused `rm -rf`. It is untracked; the user needs to delete it or allow the deletion.

**Commits** (on top of `c3497c5`; not pushed or merged):
- `7b44109` feat: `--design FILE`
- `568a1b2` HPs are drawn before event positions; events that remove an HP skip impossible SNVs
- `8dc6928` `--help` text
- The commit messages have no attribution lines.

**Binary:** `/bip8_disk/boyu114/autoexp_20261211b_data/bin/diplosim_design`. The `.commit` file next to it says `diplosim design-tree-20261211b 8dc6928`.

**Design-file format** (tab or space separated, `#` starts a comment; also in `--help` and the DECISIONS.md row):
```
clone NAME PARENT CCF N_SNV        # PARENT root = normal; exactly one trunk, CCF 1; CCF in (0,1]
event CLONE EVENT N_POSITIONS      # gain_A gain_B gain_both loss_A loss_B cnloh_A cnloh_B (A = HP1, B = HP2)
wgd   CLONE                        # WGD on that clone's branch (clonal if CLONE is the trunk)
```
- **Checks with clear errors:** sum rule (children's CCFs add up to at most the parent's; the message names the parent and children), one trunk with CCF 1, parents defined, no cycles, known event names, total CN positions ≤ SNVs, no duplicate WGD.
- **Clone numbering:** clones get ids 1..n in file order and the normal is n+1. A new file `truth/design_clones.tsv` (NAME, CLONE, PARENT, CCF, N_SNV) maps names to ids, and `_info.tsv` gets a `design` row. Both appear only in design mode.
- **Counts:** the N_SNV column sets the SNV count. `--n-clones` and `--n-snv` can be left out; if given they must match.
- **Rejected with a design:** `--prop-pos-gained/-lost`, `--prop-pos-second-cna`, `--prop-mutloss-positions`, `--clonal-wgd`, `--subclonal-wgd`.
- **Ignored with a design:** topology, clone-alpha, prop-truncal-snvs, minimum-branch-length, gain-events, loss-events.
- **Proportions:** each clone's share is its CCF minus its children's CCFs, times purity. Purity is still drawn U(min, max).
- Everything downstream is reused unchanged: genotypes, mutation loss, HP split, reads, `--hp-rho`, pairs / `--pair-copy-reads`, `--cn-contiguous`, `--prop-snv-before-gain`, `--post-wgd-loss`, `--cis-cluster-*`.

**How positions are chosen** (seeded; a different seed gives different positions but the same events per clone):
- **SNVs:** a random permutation of the positions is cut into each branch's N_SNV.
- **One CN event per position**, as in CONIPHER. Subclone events are drawn first, trunk events after.
- **With `--constant-multiplicity true` (default):** a subclone event only takes positions whose SNV is subclonal and not on one of its ancestors' branches. This is CONIPHER's `prevent_subclonal_cnas` rule. Trunk events take any free position. With `false`, any free position.
- **Added rule:** loss_X and cnloh_X never take a position whose SNV is on HP X and arises on that clone or below it. Such an SNV could never exist, because its HP is already gone or the shuffle puts the SNV after the loss. My first version produced 1–4.5% SNVs absent from every clone; with this rule it is 0 in all six designs.
- **Keeping the designed HP:** the HPs are drawn before the event positions. An event at a position whose SNV is on B is stored mirrored, so the existing `hp::relabel` turns it back into the designed HP. `truth/events.tsv` therefore shows exactly the designed names, e.g. cnloh_A gives A=0, B=2 in that clone.
- **Validity:** with one event per position on a 1+1 (or doubled) genotype, no event can remove the last copy.

**Bit-identity check:** I compared the old binary (built from `c3497c5`) with the new one using `diff -r` on 78 output files. Every file in each run was compared (main tsv, TX, treeedges, cloneprops, info, pairs, all `truth/`), and all were identical, both after the first commit and the second. The runs were seeds 1, 2, 3 crossed with three flag sets:
1. Defaults (4 clones, 1000 SNVs).
2. `--prop-pos-gained 0.3 --prop-pos-lost 0.1 --prop-gained-truncal 0.5 --prop-lost-truncal 0.5 --clonal-wgd true --read-length 30000 --snvs-per-mb 25 --pair-copy-reads --coverage 40`.
3. CN with subclonal WGD, `--prop-pos-second-cna 0.3`, `--prop-mutloss-positions 0.05`, `--prop-snv-before-gain 0.3`, `--cn-contiguous`, `--hp-rho 0.01`, `--read-length 20000`.

**Tests:** 30 of 30 pass; 3 are new.
- `designed_tree_truth_files_match_the_design`: checks tree edges and SNVs per branch, clone CCFs rebuilt from cloneprops, event type and count per clone, the WGD node, the designed-HP genotypes, the constant-multiplicity rule, that no SNV is absent, and that a different seed gives different positions.
- `design_errors_are_rejected`: sum rule (also via the CLI), bad trunk, unknown parent, two trunks, bad event name, too many events, too few eligible positions, rejected flags, mismatched `--n-snv`.
- `without_design_output_is_unchanged`: FNV hashes of every file for two runs (default, and the CN+WGD+pairs set) taken from the old binary.

**Design files** in `/bip8_disk/boyu114/main_work/autoexp/20261211b/designs/`. All six share one tree: C1 trunk (CCF 1.0, 600 SNVs); under it C2 (0.5, 150 SNVs) and C4 (0.35, 100); under C2, C3 (0.25, 100) and C5 (0.2, 50). That is 1000 SNVs. Ids are C1..C5 = 1..5 and the normal is 6.
- **D0_control:** no CN events.
- **D1_subclone_gain:** C2 gain_B on 200 positions (20%).
- **D2_subclone_cnloh:** C4 cnloh_A on 100 positions.
- **D3_sibling_cnloh_AB:** C2 cnloh_A 100 and C4 cnloh_B 100 (C2 and C4 are siblings).
- **D4_subclone_wgd:** wgd on C4.
- **D5_clonal_wgd_subclone_loss:** wgd on C1 plus C4 loss_A on 100 positions.

Each ran once with `--seed 1 --coverage 40 --min-tumour-purity 0.7 --max-tumour-purity 0.7`. All exited 0 with no warnings, 1000 rows and 0 absent SNVs, and the event counts per clone in `truth/events.tsv` matched the design.

**Limitations:**
- Events cannot be stacked on one position across clones (e.g. a trunk gain then a subclone loss at the same spot).
- Events on the same clone as a WGD fall before or after it at random (CONIPHER shuffle). For example, D5's C4 loss_A gives 1+2 or 0+2 per position.
- With the default constant multiplicity, a subclone event never hits truncal or ancestor-branch SNVs. So it causes no mutation loss and does not change the multiplicity of SNVs that sit in that clone. `--constant-multiplicity false` allows it, including real mutation loss of ancestor SNVs.
- CN-only positions don't exist: every position carries an SNV, as in CONIPHER.
- A clone's CCF must be > 0.
- The `--help` Usage line now shows only `--out` as required, because `--n-clones` and `--n-snv` are optional when a design is given. Missing them without a design still gives the same "required arguments" error.

Files changed: `/bip8_disk/boyu114/main_work/diplosim/src/design.rs` (new), `src/evolution.rs`, `src/lib.rs`, `src/params.rs`, `src/output.rs`, `src/sequencing.rs`, `src/topology.rs` (`Tree::new` made `pub(crate)`), `tests/behaviour.rs`, and one 2026-12-11 row in `DECISIONS.md`.
