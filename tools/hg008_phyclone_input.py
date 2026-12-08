"""Build a PhyClone input TSV for one HG008 p23 bulk callset (one sample).

usage: python3 -I tools/hg008_phyclone_input.py <caller.vcf.gz> <sample_id> <out.tsv> <dropped.tsv>

Columns written (PhyClone schema, haploclone src/data/pyclone.rs:163-174):
  mutation_id, sample_id, ref_counts, alt_counts, major_cn, minor_cn, normal_cn, tumour_content, chrom
Rules (each dropped SNV is logged with its reason in <dropped.tsv>):
  - caller FILTER == PASS, single-base REF and ALT, chr1-22 and chrX; ref/alt counts from FORMAT/AD.
  - germline: the site is in the NIST v0.4 full tumor-normal VCF with an ALT allele in HG008-N (the callers
    are tumor-only, so germline variants leak in).
  - copy number: NIST CNV v0.6 PASS BED (columns: total CN, CN_HAP1, CN_HAP2); major = max, minor = min.
    Sites outside the BED, or with major CN 0, are dropped.
  - normal_cn = 2 everywhere (HG008 is female); tumour_content = 1.0 (cell line, nominal, not measured).
"""
import bisect
import gzip
import sys

NIST = "/big8_disk/yungjen114/data/HG008/NIST"
GERMLINE_VCF = f"{NIST}/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_full_tumornormal.vcf.gz"
CN_BED = f"{NIST}/somatic-stvar-CNV_v0.6_20261006/GRCh38/GRCh38_HG008-T-V0.6_somatic-CNV_PASS.draftbenchmark.calls.bed"
CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
TUMOUR_CONTENT = 1.0
NORMAL_CN = 2


def germline_sites():
    sites = set()
    with gzip.open(GERMLINE_VCF, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, p, _id, _r, _a, _q, _f, _i, fmt, normal = line.split("\t")[:10]
            gt = normal.split(":")[fmt.split(":").index("GT")]
            if any(x not in "0./|" for x in gt):
                sites.add((c, int(p)))
    return sites


def cn_segments():
    seg = {}
    for line in open(CN_BED):
        c, s, e, _tot, h1, h2 = line.split("\t")[:6]
        seg.setdefault(c, []).append((int(s), int(e), int(h1), int(h2)))
    for c in seg:
        seg[c].sort()
    return seg, {c: [x[0] for x in v] for c, v in seg.items()}


def lookup(seg, starts, c, pos):
    if c not in seg:
        return None
    i = bisect.bisect_right(starts[c], pos - 1) - 1
    if i >= 0:
        s, e, h1, h2 = seg[c][i]
        if s < pos <= e:
            return max(h1, h2), min(h1, h2)
    return None


def main(vcf, sample, out, dropped):
    germ = germline_sites()
    seg, starts = cn_segments()
    n = {"kept": 0}
    with gzip.open(vcf, "rt") as f, open(out, "w") as o, open(dropped, "w") as d:
        o.write("mutation_id\tsample_id\tref_counts\talt_counts\tmajor_cn\tminor_cn\tnormal_cn\ttumour_content\tchrom\n")
        d.write("mutation_id\treason\n")
        for line in f:
            if line.startswith("#"):
                continue
            c, p, _id, r, a, _q, flt, _i, fmt, smp = line.rstrip("\n").split("\t")[:10]
            if flt != "PASS" or len(r) != 1 or len(a) != 1 or c not in CHROMS:
                continue
            mid = f"{c}:{p}:{r}>{a}"
            pos = int(p)
            ad = smp.split(":")[fmt.split(":").index("AD")].split(",")
            ref_n, alt_n = int(ad[0]), int(ad[1])
            why = None
            if (c, pos) in germ:
                why = "germline_in_HG008-N"
            else:
                cn = lookup(seg, starts, c, pos)
                if cn is None:
                    why = "no_cn_segment"
                elif cn[0] == 0:
                    why = "major_cn_0"
            if why:
                d.write(f"{mid}\t{why}\n")
                n[why] = n.get(why, 0) + 1
                continue
            o.write(f"{mid}\t{sample}\t{ref_n}\t{alt_n}\t{cn[0]}\t{cn[1]}\t{NORMAL_CN}\t{TUMOUR_CONTENT}\t{c}\n")
            n["kept"] += 1
    print(sample, n)


if __name__ == "__main__":
    main(*sys.argv[1:5])
