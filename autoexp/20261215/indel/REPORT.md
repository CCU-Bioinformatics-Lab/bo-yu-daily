（子代理原文，第二線步驟 1：HG008 indel／MNV 當同 read 配對標記，2026-12-15；主代理未改寫）

## HG008 somatic indels/MNVs as same-read pair markers (line 2, step 1)

**Bottom line:** indels add very few markers. At most about 0.16 indels/Mb are clean enough, which is about +5% markers on top of SNVs. That gives about ×1.07–1.08 more same-read pairs on every platform. No class meets the <5% alt→ref and <1% ref→alt rule on pooled rates. MNVs add nothing: none of the 154 has a clean record.

**Method.** The scan ran in about 7 minutes with 15 processes.
- **Records kept:** single-ALT benchmark records with normal GT 0|0 and tumor GT 1|0, 0|1, 1|. or .|1. That is 14,388 records: 9,416 SNVs and 4,972 indels. Multi-allelic records (somatic change at a germline indel site) and complex records were skipped. Every MNV record is multi-allelic or overlaps a germline variant, so 0 were kept.
- **Reads:** primary reads with MAPQ ≥20, HP from phased germline het SNVs. The HP convention checks out: SNV alt share is 94–97% on the carrying haplotype and 0.3–1.0% on the other.
- **Indel calls:** look for a same-type CIGAR event inside the repeat tract ±5 bp.
  - Strict: same length = alt; no same-type event = ref; anything else = no-call.
  - Tolerant: length within ±1 (±10% for >20 bp) = alt.
- **Error (a):** tcn==2 records only. alt→ref = ref reads on the carrying haplotype; ref→alt = alt reads on the other haplotype.
- **Error (b):** % of indel ref calls on reads where a truncal-labelled SNV on the same haplotype is alt.

**Per-read error, strict (pooled % / median per variant %).** Format is alt→ref, ref→alt. Only variants with ≥10 reads on each haplotype count toward the median. Pair column is (b).

| class (n ONT) | ONT | PacBio | ONT_UL | pair (b) ONT / PacBio |
|---|---|---|---|---|
| SNV, truncal label (4930) | 3.6, 0.5 / 0, 0 | 1.1, 0.0 / 0, 0 | 4.7, 0.8 / 2.8, 0 | 3.1 / 0.2 |
| 1 bp, homopolymer ≥10 (1915) | 55, 24 / 56, 22 | 22, 17 / 19, 14 | 55, 24 | 53 / 22 |
| 1 bp, homopolymer 4–9 (369) | 15, 7 / 4–11, 5 | 9–11, 3–5 / 2–7, 2–4 | 15–17, 7–9 | 15–18 / 13–19 |
| 1 bp, non-repeat (184) | 16, 10 / 4, 4 | 11, 6 / 0, 0 | 17, 9 | 7.6 / 4.2 |
| 2–4 bp, tandem repeat (89) | 23, 11 / 15, 4 | 12, 8 / 4, 0 | 24, 12 | 27 / 9 |
| 2–4 bp, non-repeat (163) | 18, 6 / 0, 0 | 9, 3 / 0, 0 | 19, 5 | 15 / 7 |
| 5–20 bp, non-repeat (175) | 12, 3.6 / 0, 0 | 9, 2.6 / 0, 0 | 12, 3.4 | 8 / 1.2 |
| >20 bp, non-repeat (56) | 20, 1.6 / 0, 0 | 13, 1.5 / 0, 0 | 20, 3.2 | 29 / 0 |

- **No-calls:** strict mode leaves 17–30% of reads uncalled for indels ≥2 bp (5–10% for 1 bp). Tolerant mode removes the no-calls but raises both error rates.
- **Long homopolymers dominate:** 3,289 of the 4,972 scanned indels are 1 bp in homopolymers ≥10. That class is unusable on ONT (about 55% alt→ref) and poor on PacBio (about 20%).
- **Non-repeat indels ≥2 bp:** the typical variant behaves like an SNV (median 0/0). A heavy tail of bad sites (75th percentile alt→ref 8–33%) inflates the pooled rates. Those bad sites may be benchmark or haplotype errors, or subclonal.

**Usable markers per Mb** (benchmark region 2,792.6 Mb; SNVs = 3.37/Mb; all scanned indels = 1.78/Mb):
- Pooled-class rule: 0–6 indels, effectively 0/Mb.
- Non-repeat indels outside 50 bp of germline variants (NIST `nogermlinewithin50bp` bed): 433 indels = 0.16/Mb (+5%). Same-read pairs ×1.07–1.08 and alt-alt pairs ×1.07–1.08 (ONT, PacBio, ONT_UL alike).
- Per-variant screen (alt→ref ≤10%, ref→alt ≤3%, ≥10 reads per haplotype; 70–87% of truncal SNVs pass it): 0.11 (ONT), 0.18 (PacBio), 0.09 (ONT_UL) indels/Mb, pairs ×1.05–1.08.
- Upper bound if all 10,369 benchmark indels were error-free: markers ×2.06, pairs about ×4. Real error rates close this off.

**Caveats**
- The skipped multi-allelic records are mostly homopolymer-length changes, the worst class anyway.
- tcn==2 only; the alt→ref figures include subclonal or absent-in-some-cells cases. The SNV rows are the matched baseline.
- Rates are pooled per read; medians are given because the tail is heavy.
- Only the HG008 benchmark is used, and HG008's indels are mostly long homopolymers (MSI-like), so the per-Mb numbers will differ in other tumours.

**Rerun** (from /bip8_disk/boyu114/main_work):
```
AUTOEXP_JOBS=autoexp/20261215/jobs .claude/skills/autoexp/scripts/job run indel_scan -- python3 autoexp/20261215/indel/indel_scan.py /bip8_disk/boyu114/autoexp_20261215_data/indel/scan 15 ONT PacBio ONT_UL
python3 autoexp/20261215/indel/indel_stats.py /bip8_disk/boyu114/autoexp_20261215_data/indel/scan ONT PacBio ONT_UL > autoexp/20261215/indel/indel_stats.txt
python3 autoexp/20261215/indel/pv_median.py /bip8_disk/boyu114/autoexp_20261215_data/indel/scan > autoexp/20261215/indel/pv_median.txt
```
Intermediates: /bip8_disk/boyu114/autoexp_20261215_data/indel/scan/ (variants.tsv, {ONT,PacBio,ONT_UL}.reads.tsv, per_variant.tsv).
