#!/usr/bin/env bash
cd "$(dirname "$0")"
for z in /big8_disk/boyu114/benchmark_data/PCAWG/CliPP_mdacc/raw/*.zip; do unzip -c "$z" '*.txt' -x '__MACOSX/*'; done | ./bin/clipp2 /big8_disk/boyu114/benchmark_data/PCAWG/icgc25k_open/evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt
