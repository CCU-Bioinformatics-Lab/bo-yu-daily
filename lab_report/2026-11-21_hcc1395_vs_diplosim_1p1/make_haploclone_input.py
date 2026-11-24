"""HCC1395 ASCAT 1+1 SNVs -> haploclone inputs (data.tsv base, data_hp.tsv A1). purity 0.99 (SEQC2 / longphase-s 0.992).
snv_hp = the HP with more tagged alt reads (ties -> HP1); NA when no tagged alt read. Untagged reads -> *_unphased.
Usage: python3 -I make_haploclone_input.py PER_SNV_HP_TSV OUT_DIR
"""
import csv, sys, pathlib
src, out = sys.argv[1], pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
base_cols = ["mutation_id", "sample_id", "ref_counts", "alt_counts", "major_cn", "minor_cn", "normal_cn", "tumour_content"]
hp_cols = base_cols + ["snv_hp", "cn_hp1", "cn_hp2", "ref_hp1", "alt_hp1", "ref_hp2", "alt_hp2", "ref_unphased", "alt_unphased"]
rows = []
for r in csv.DictReader(open(src), delimiter="\t"):
    if not (r["ascat_total"] == "2" and r["ascat_minor"] == "1"):
        continue
    a1, a2, au = int(r["alt_hp1"]), int(r["alt_hp2"]), int(r["alt_untagged"])
    f1, f2, fu = int(r["ref_hp1"]), int(r["ref_hp2"]), int(r["ref_untagged"])
    hp = "NA" if a1 + a2 == 0 else ("HP1" if a1 >= a2 else "HP2")
    base = {"mutation_id": f'{r["chrom"]}_{r["pos"]}', "sample_id": "S1", "ref_counts": f1 + f2 + fu,
            "alt_counts": a1 + a2 + au, "major_cn": 1, "minor_cn": 1, "normal_cn": 2, "tumour_content": 0.99}
    rows.append({**base, "snv_hp": hp, "cn_hp1": 1, "cn_hp2": 1, "ref_hp1": f1, "alt_hp1": a1,
                 "ref_hp2": f2, "alt_hp2": a2, "ref_unphased": fu, "alt_unphased": au})
for name, cols in (("data.tsv", base_cols), ("data_hp.tsv", hp_cols)):
    with open(out / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
print(len(rows), "SNVs;", sum(r["snv_hp"] == "NA" for r in rows), "with snv_hp NA")
