# 子代理原文（M4 移植進 haploclone）

The port works and matches the Python exactly on all 5 trees, including the final trees. It is committed as **ce99214** on branch `precluster-pairs-20261212b` (worktree `/bip8_disk/boyu114/autoexp_20261212b_data/src/haploclone`, cut from c2b80d3). Not pushed or merged, and the commit message has no attribution lines.

**Files changed**
- New: `src/data/precluster/pairs.rs`. It holds `refine_with_pairs()` plus the EM itself, a faithful port of `pairassign.py`, including tie-breaks, the sorted-string label order and the order sums are taken in.
- `src/data/precluster.rs`: registers the module and re-exports it with `PAIRS_EPS` and `PAIRS_ITERS`.
- `src/main.rs`: adds `--precluster-pairs` (run, default off). Without `--pairs` it stops with an error. With it, after `<out>.precluster.tsv` is written, it writes `<out>.precluster_pairs.tsv` and uses that file for the tree search. `meta.json` gets `settings.precluster.pairs_refinement` (method, eps, max/actual iterations, SNVs moved, labels, rates, sizes, relations). The existing pre-cluster meta code moved into a `precluster_meta()` helper.
- `docs/decisions.tsv`: one new row in the existing format.

**Tests:** `cargo test --release` all pass, with 0 build warnings. Two new unit tests: an SNV whose VAF sits between two sibling subclones is moved by its read pairs, and the pair likelihood ranks the relations in the right order.

**Flag off:** on s19, `haploclone_seg` and the new binary give byte-identical `map.tsv`, `map.nwk`, `run.precluster.tsv`, `trees.tsv`, `clusters.tsv` and `meta.json`.

| Tree | SNVs differing from Python | Labels | Iterations | SNVs moved | `map.nwk` and `map.tsv` vs `pa/h1` |
|---|---|---|---|---|---|
| s19 | 0 | identical | 30 | 37 | identical |
| s71 | 0 | identical | 30 | 30 | identical |
| s3 | 0 | identical | 30 | 125 | identical |
| s38 | 0 | identical | 10 | 118 | identical |
| s5 | 0 | identical | 30 | 8 | identical |

The pre-cluster files from my flagged runs are also identical to `hpp/h1`.

**Worth knowing:** 4 of the 5 trees stop at the 30-iteration cap rather than settling, so the assignment probably keeps flipping. The Python does the same thing, which is why the results still match.

Everything else is in `/bip8_disk/boyu114/autoexp_20261212b_data/port/work/`; `runall.sh` reruns the comparison runs.

# 子代理原文（M9 拆群移植，2026-12-13 03:1x）

I added `--precluster-pairs-split` and committed it as **1898157** on branch precluster-pairs-20261212b (worktree /bip8_disk/boyu114/autoexp_20261212b_data/src/haploclone; not pushed or merged). All 9 trees match pairsplit_k7.py with 0 differing SNVs.

**Files changed**
- New: src/data/precluster/pairsplit.rs, the port of m5/pairsplit.py with KMAX = 7 and MINSIZE = 5.
- src/data/precluster/pairs.rs: input loading moved into a shared function used by both steps; the M4 refinement results are unchanged.
- src/data/precluster.rs: exports for the new step.
- src/main.rs: the new flag. It needs `--pairs` and does the pair refinement itself. It writes `<out>.precluster_pairs.tsv` (before splits) and `<out>.precluster_pairs_split.tsv`, and places the second one. In meta.json, `pairs_refinement` is kept and a new `pairs_split` entry sits next to it: kmax, minsize, penalty, the kept splits with their gains, final K, rates and sizes.
- docs/decisions.tsv: one new row.

**Tests:** one new unit test (two sibling subclones at nearly the same VAF split into n2; nothing split without pairs). `cargo test --release`: 129 passed, 0 failed, no warnings.

**Byte-identical check (s601):** new binary vs ce99214, flags off and `--precluster-pairs` alone: run files, meta.json, precluster tsvs, map tsv/nwk identical; only run.log differs (parallel chain print order).

**Equivalence:** regenerated pre-cluster file identical to hpp/h1/run.precluster.tsv on all 9 trees; vs ps/clusters.tsv labels and kept-split gains identical.

| Tree | Differing SNVs | K |
|---|---|---|
| k5/c100d25 s601 | 0 | 4 |
| s602 | 0 | 4 |
| s603 | 0 | 5 |
| s610 | 0 | 4 |
| s620 | 0 | 4 |
| mixk s841 | 0 | 3 |
| s850 | 0 | 3 |
| s885 | 0 | 4 |
| s900 | 0 | 5 |

**Differences:** none on these inputs. When splitting is on, the first EM follows M5, not M4: it re-reads the cluster set every iteration, so a cluster that empties disappears. It also adds the pair terms in M5's order.

Scratch files and logs are in /bip8_disk/boyu114/autoexp_20261212b_data/port9/work/.
