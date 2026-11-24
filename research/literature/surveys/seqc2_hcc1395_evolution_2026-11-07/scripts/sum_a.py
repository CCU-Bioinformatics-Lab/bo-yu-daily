#!/usr/bin/env python3
"""Summarize existing SEQC2 CNV outputs. Reads only; no new inference."""
import collections
import glob
import io
import os
import re
import zipfile

C = "/big8_disk/boyu114/benchmark_data/SEQC2/CNV"
Z = zipfile.ZipFile(f"{C}/SEQC_CNV_raw_data.zip")


def hatchet_header(lines):
    head = lines[0].lstrip("#").split("\t")
    first = lines[1].split("\t")
    props = {}
    for i, name in enumerate(head):
        if name.startswith("u_"):
            props[name[2:]] = float(first[i])
    return props


print("## HATCHet: file, n_tumor_clones, normal, tumor proportions (descending)")
counter = collections.defaultdict(collections.Counter)
rows = []
for name in sorted(Z.namelist()):
    if "__MACOSX" in name or not name.endswith(".hatchet.txt"):
        continue
    group = name.split("/data/")[1].split("/")[0]
    with Z.open(name) as fh:
        lines = [fh.readline().decode().rstrip("\n"), fh.readline().decode().rstrip("\n")]
    p = hatchet_header(lines)
    tumor = sorted([v for k, v in p.items() if k != "normal"], reverse=True)
    counter[group][len(tumor)] += 1
    rows.append((group, os.path.basename(name), len(tumor), p.get("normal"), tumor))
for r in rows:
    if r[0] in ("WGS", "WES") or (r[0] == "SPP" and ("300" in r[1] or "100X" in r[1])):
        print(r[0], r[1], r[2], f"normal={r[3]:.3f}", " ".join(f"{x:.3f}" for x in r[4]))
print("\n## HATCHet clone-count histogram per dataset")
for g, c in counter.items():
    print(g, dict(sorted(c.items())))
wgs = [r for r in rows if r[0] == "WGS"]
print("WGS largest clone: min/max", min(r[4][0] for r in wgs), max(r[4][0] for r in wgs))
print("WGS smallest clone: min/max", min(r[4][-1] for r in wgs), max(r[4][-1] for r in wgs))


def facets_rows(path):
    with open(path) as fh:
        header = fh.readline().replace('"', "").split()
        for line in fh:
            parts = line.replace('"', "").split()
            yield dict(zip(header, parts[1:]))


print("\n## FACETS WGS: file, purity proxy=max cf.em, distinct cf.em clusters with >=1% genome (length-weighted)")
for path in sorted(glob.glob(f"{C}/WGS/facets/*")):
    weight = collections.Counter()
    total = 0
    for row in facets_rows(path):
        try:
            length = int(float(row["end"])) - int(float(row["start"]))
            cf = row["cf.em"]
        except (KeyError, ValueError):
            continue
        total += length
        if cf != "NA":
            weight[round(float(cf), 2)] += length
    big = {k: round(v / total, 3) for k, v in weight.items() if v / total >= 0.01}
    print(os.path.basename(path), len(weight), "big:", len(big), dict(sorted(big.items(), reverse=True)))

print("\n## DRAGEN WGS: file, purity, ploidy, model source, count of records with SUBCLONAL")
for path in sorted(glob.glob(f"{C}/WGS/dragen/*")):
    meta = {}
    sub = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                m = re.match(r"##(EstimatedTumorPurity|OverallPloidy|ModelSource)=(.*)", line)
                if m:
                    meta[m.group(1)] = m.group(2)
            elif "SUBCLONAL" in line.upper() and not line.startswith("#"):
                sub += 1
    print(os.path.basename(path), meta.get("EstimatedTumorPurity"), meta.get("OverallPloidy"), meta.get("ModelSource"), sub)
print("\n## DRAGEN SPP 300x")
for path in sorted(glob.glob(f"{C}/SPP/dragen/*300x*")) + sorted(glob.glob(f"{C}/SPP/dragen/*300X*")):
    meta = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            m = re.match(r"##(EstimatedTumorPurity|OverallPloidy)=(.*)", line)
            if m:
                meta[m.group(1)] = m.group(2)
    print(os.path.basename(path), meta)

print("\n## ASCAT WGS: columns")
path = sorted(glob.glob(f"{C}/WGS/ascat/*"))[0]
print(open(path).readline().strip(), "(no purity/ploidy/clone column; caveman CSV has integer CN only)")
print("\n## Zip non-CNV-caller top-level")
top = collections.Counter(n.split("/data/")[1].split("/")[0] for n in Z.namelist() if "/data/" in n and "__MACOSX" not in n)
print(top)
