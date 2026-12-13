"""S1 step 1a: HG008 NIST somatic SV draft benchmark v0.6 (GRCh38, shared read-only copy) counts by type and clonality."""
import gzip, collections, sys
D = "/big8_disk/yungjen114/data/HG008/NIST/somatic-stvar-CNV_v0.6_20261006/GRCh38/"
def recs(f):
    for line in gzip.open(D + f, "rt"):
        if line.startswith("#"): continue
        c = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in c[7].split(";"))
        yield c, info
def klass(info):
    et = info.get("EVENTTYPE", info.get("SVTYPE"))
    if et.startswith("INS"): return "INS (incl. MEI; copy-neutral marker)"
    if et in ("INV",) or et.endswith(":BALANCED") or et == "TRA:BALANCED": return "copy-neutral (INV / balanced TRA)"
    if et.startswith("DEL") or et.startswith("DUP") or et.endswith("UNBALANCED"): return "CN-changing (DEL / DUP / unbalanced TRA)"
    return "other:" + et
for f in ["GRCh38_HG008-T-V0.6_somatic-stvar_PASS.draftbenchmark.vcf.gz", "GRCh38_HG008-T-V0.6_somatic-stvar_ALL.draftbenchmark.vcf.gz"]:
    print("##", f)
    tab = collections.Counter(); et = collections.Counter(); events = collections.defaultdict(set); filt = collections.Counter()
    vaf = collections.defaultdict(list); seen = set()
    for c, info in recs(f):
        filt[c[6]] += 1
        sub = info.get("SUBCLONAL", "NA")
        k = klass(info)
        # count BND mates once: one event per MATEID pair
        if info.get("SVTYPE") == "BND" and info.get("MATEID"):
            key = frozenset([c[2], info["MATEID"]])
            if key in seen: continue
            seen.add(key)
        tab[(k, sub, c[6])] += 1
        et[(info.get("EVENTTYPE"), sub)] += 1
        try: vaf[(k, sub)].append(float(info.get("SVVIZ_VAF_ALL")))
        except: pass
    print("FILTER records:", dict(filt))
    print("class\tSUBCLONAL\tFILTER\tn (BND pairs counted once)")
    for k in sorted(tab): print(*k, tab[k], sep="\t")
    print("EVENTTYPE x SUBCLONAL:", sorted(et.items()))
    for k in sorted(vaf):
        v = sorted(vaf[k])
        if v: print("VAF", k, "n=%d median=%.2f" % (len(v), v[len(v)//2]))
    tot = collections.Counter()
    for (k, sub, fl), n in tab.items(): tot[(fl, sub)] += n
    print("TOTAL by FILTER x SUBCLONAL:", sorted(tot.items()))
