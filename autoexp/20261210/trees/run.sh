#!/usr/bin/env bash
# Rebuild the real-side tree tables (under 1 minute).
# Intermediate R exports go to $OUT/work and are removed at the end.
set -euo pipefail
R=/bip8_disk/boyu114/main_work
B=/big8_disk/boyu114/benchmark_data
OUT=/bip8_disk/boyu114/autoexp_20261210_data/real/trees
mkdir -p "$OUT/work"
Rscript "$R/tools/sc_panel_export.R" miles "$B/Miles2020_scDNA_myeloid/raw/final_sample_summary.rds" "$OUT/work"
Rscript "$R/tools/sc_panel_export.R" morita "$B/Morita2020_AML_scDNA/raw/AML_tree_obj.RData" "$OUT/work"
python3 -I "$R/autoexp/20261210/trees/build.py" "$OUT"
python3 -I "$R/autoexp/20261210/trees/sanity.py" "$OUT" | tee "$OUT/sanity_summary.txt"
rm -r "$OUT/work"
