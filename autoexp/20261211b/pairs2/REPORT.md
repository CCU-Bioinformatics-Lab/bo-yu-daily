# 子代理原文（diplosim 共現逼真度修正，2026-12-11）

## Report: two co-occurrence realism flags for diplosim

Both flags are built and tested. With neither flag set, the output is bit-identical to the binary built from the old HEAD (`8dc6928`). With `--pair-copy-tree`, four-gamete pairs drop to 0 at every c.

**Branch and commit.** Branch `pairs-realism-20261211b` (made from `design-tree-20261211b`), one commit `0260625`. Not pushed or merged, and the message has no attribution lines.

**Binary.** `/bip8_disk/boyu114/autoexp_20261211b_data/bin/diplosim_pairs2`. The file `diplosim_pairs2.commit` next to it contains `diplosim pairs-realism-20261211b 0260625`. It is byte-identical to the binary I tested.

### Copy-tree sets (`--pair-copy-tree`, needs `--pair-copy-reads`; code in `src/pairs.rs`: `pattern_weights_tree`, `fit`, `pair_uniform`)
- **Why it is an approximation.** You asked me to derive the sets from the event order if possible. It isn't: CONIPHER gives each position its own copy-number event history, so two positions have no shared copy tree to read off. `post_wgd_losses` also changes genotypes without recording events.
- **The approximation.** On a real copy tree, two SNVs' copy sets are nested or disjoint, and the same relation holds in every cell. So for each pair and HP, the code picks one relation for all cells. Let q = mutated copies / copies of that HP. The options are:
  - j inside i: patterns 11 = q_j, 10 = q_i − q_j, 00 = 1 − q_i.
  - i inside j: the mirror of the above.
  - Disjoint: 10 = q_i, 01 = q_j.
- **Which relation is chosen.**
  - Only relations that every cell allows are candidates. A cell carrying only one of the two SNVs rules out any relation that would add the third pattern.
  - If both nested and disjoint are allowed, nested is chosen with probability max(q_i, q_j), taken in the largest cell that carries both SNVs.
  - That probability is exactly the chance a uniformly random single copy (m = 1) falls inside the other SNV's m copies, so two m = 1 SNVs share a copy with probability 1/c, as before.
  - (2,2) pairs at c = 3 can only nest; at c = 4 they nest half the time.
  - The random number comes from a splitmix hash of (seed, i, j), so it uses no RNG stream.
- **When no relation fits every cell.** This happens mostly in cells where the two positions have different copy numbers. The code takes the relation that needs the least change, weighted by read share. In the cells that break it, it adjusts only the spanning-read shares, without ever creating or removing an SNV in a cell: for nesting, the larger share is lowered to the smaller; for disjoint, both are scaled so they sum to 1. I added this after the first test run found such pairs. I did not count how often it fires.

### Read errors (`--pair-read-error ε`)
- Each read in the pair output turns alt into ref at each of the two SNVs independently with probability ε.
- It uses RNG stream 5, so the error-free counts are unchanged.
- Only alt→ref is modelled. I left out ref→alt to avoid another flag; the real trans background is 0.1–0.2%, and this is recorded in DECISIONS.
- When a flag is set, `_info.tsv` gets a `pair_copy_tree` / `pair_read_error` row. `--pair-copy-tree` without `--pair-copy-reads` is rejected.

### Bit-identity check
I compared the binaries from `8dc6928` and the new commit with `diff -r` over all output files: seeds 1–3 × 2 flag sets.
- Set 1: CN events only.
- Set 2: `--clonal-wgd true --post-wgd-loss 0.3 --read-length 30000 --snvs-per-mb 25 --pair-copy-reads` plus CN events.

All 6 runs were identical. I ran the check twice, the second time on the final binary.

### Tests
`cargo test --release -j 8`: 32 pass, including 2 new ones in `tests/behaviour.rs`.
1. `copy_tree_pairs_have_no_four_gamete_pattern_at_any_copy_number`:
   - Uses WGD, gains, losses and post-WGD loss 0.3, with 5000 SNVs and seeds 1–2.
   - No pair has all of N11, N10 and N01 above 0, and no pair's weights are four-gamete.
   - At least 5 mixed pairs at each of c = 1, 2, 3 and ≥ 4.
   - The old cyclic model does produce four-gamete pairs on the same simulations.
2. `pair_read_error_flips_alt_to_ref_at_rate_eps_and_keeps_read_totals`:
   - SNV rows and read totals per pair are unchanged, and alt counts only go down.
   - Truncal 1+1 pairs at purity 1 are all 11 without error.
   - With ε = 0.01, the flip rate per read per SNV is within 0.01 ± 0.0015, over more than 50k reads.

### DECISIONS.md
One row added, dated 2026-12-11. It gives the explore_1 Q1–Q3 evidence as the reason, says both flags default off, and lists the results and limitations.

### Measured four-gamete share
The requested setup, seeds 1–3, with the same class rules as `copy_info.py` (pairs with ≥ 8 reads, a class counts with ≥ 2 reads; c = own-HP copy number, equal at both SNVs):

| c | n pairs | copy model | copy-tree | copy-tree + ε 0.008 |
|---|---|---|---|---|
| 1 | 58 | 0 | 0 | 0 |
| 2 | 2111 | 0 | 0 | 0.003 (6 pairs) |
| 3 | 83 | **0.084** (7 pairs) | **0** | 0.012 (1) |
| ≥ 4 | 57 | **0.018** (1) | **0** | 0.018 (1) |

- The copy-model values at c = 3 and c ≥ 4 match the 2–8% that explore_1 reported.
- With the copy tree, the c = 3 cis share rose from 0.13 to 0.25.
- With ε = 0.008, the measured flip rate per read per SNV on clonal pairs with every copy mutated is 0.0086, over 25k read-SNV observations.

### Limitations
- The relation is chosen per pair rather than derived from event order, so one SNV's copy placement need not agree across its different pairs.
- In cells where the two positions have different copy numbers, the spanning-read shares are adjusted.
- Few pairs have c ≥ 3 here (n = 83 and 57). (2,2) pairs at c = 3 did not occur at all, so the "(2,2) at c = 3 is 47–67% four-gamete" case is covered only by the design rule, not measured.
- ε does not touch the single-SNV counts, and ref→alt is not modelled.

### Scratch
Everything is under `/bip8_disk/boyu114/main_work/autoexp/20261211b/pairs2/work/`: `bitid.sh`, `bitid2.sh`, `meas.sh`, `meas2.sh`, `fourg.py`, plus outputs in `bit/`, `bit2/`, `meas/` and `meas2/`. The table above comes from `meas2/`, run with the final binary. `rm -rf` of the stale `meas/` (made with a binary from before the fallback fix) was blocked by permissions, so it is still there and can be deleted by hand.
