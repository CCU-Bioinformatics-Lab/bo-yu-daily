# HG008 copy number 1+1 區：main clone 的 SNV 有沒有被每個 subclone 繼承、而且留在同一條 HP（2026-11-23）

**結論：在能檢查的 SNV 上，支持。** 8 株 clone 中，main clone SNV 在各株落在同一條 HP 的比例是 98.0%（2,433／2,482 個；隨機約 6.2%）；8 株都定出 HP 的 1,497 個中，1,486 個（99.3%）8 株全同。分支 SNV 是 99.3%（150／151 個）。119 顆單細胞每顆都查到 71%–94% 的 main clone SNV，沒有一顆缺少 main clone；但單細胞資料沒有定相，**單細胞不能回答「是不是同一條 HP」**。

真值來源：沒有真值，這是細胞株的量測。讀長：8 株 clone 是 PacBio（long read，DeepSomatic＋HiPhase 定相）；119 顆單細胞是 UG100 short read（單細胞例外，2026-11-06）。輸入：NIST 公開 VCF；1+1 區＝NIST CNV v0.6 PASS 中 CN_HAP1＝CN_HAP2＝1 的區段（bulk p23）。生成方法：見「重跑」。

用到的會議：2026-11-18（主軸第 2、3 項）。使用者問題（2026-11-23）：投影片 ISA 頁的「main clone 的 SNV 在 HP1，剩下的 subclone 都繼承、也在 HP1」，在 HG008 1+1 區能不能證明？延伸 `../2026-11-20_hg008_phase_inheritance/`（那份只比成對的相對關係、全基因組）。

![結果圖](hap_inheritance.png)

## 做法（規則在第一次執行前寫在 `tools/hg008_snv_hap_inheritance.py` 檔頭）

1. SNV：`../../hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_patterns.tsv` 的單鹼基 SNV，落在 1+1 區。main clone SNV＝8 株都有（3,963 個）；分支 SNV＝參考樹上的分支型態（288 個）。
2. 每一株、每一個 phase block，用同一個 block 內「其他」main clone SNV 當錨點（它們在 GIAB V0.4 有 hap1／hap2 標籤，不用被檢查的 SNV 自己的標籤）。錨點 ≥ 3 個、≥ 80% 同向，這個 block 才定得出方向；再由 SNV 自己的 GT 讀出它在 hap1 還是 hap2。
3. 每個 SNV：有 k 株定出 HP（k ≥ 2 才比），k 株全同＝一致。隨機值 0.5^(k−1)。
4. 單細胞：每顆細胞查到的 1+1 main clone SNV 比例；分支用「分支比例 ÷ main clone 比例 ≥ 0.5＝帶」（同 `tools/hg008_sc_clade_test.py`）。

## 結果〔實測〕`tables/summary.tsv`、`tables/sc_*.tsv`

| | SNV 數（1+1） | ≥ 2 株定出 HP | 各株 HP 全同 | 隨機值 | 所有帶它的株都定出 HP 且全同 | 和 GIAB 自身標籤同 |
|---|---|---|---|---|---|---|
| main clone | 3,963 | 2,482 | 2,433（98.0%） | 6.2% | 1,486／1,497 | 2,696／2,701 |
| 分支 | 288 | 151 | 150（99.3%） | 20.5% | 117／117 | 93／93 |

- 另加條件「每一株的 PURPLE 拷貝數也是 1+1」：main clone 97.9%（2,150／2,195），分支 99.3%（142／143），結論不變。
- 不一致的 49 個 main clone SNV：44 個只有 1 株和其他株不同，平均散在 8 株（每株 2–14 個）；chrX 11 個、chr11 8 個最多。型態和 11-20 一樣像定相誤差〔推論〕，沒有看到整個分支一起換邊。
- **沒檢查到的：** 1,481 個 main clone SNV（37%）在 < 2 株定出 HP（沒有 PS 或錨點不夠），這些沒有證據，不算支持也不算反對。
- 單細胞（119 顆，1+1 main clone SNV 3,963 個位點）：每顆細胞查到的比例 0.71–0.94，中位數 0.88；沒有細胞接近 0。分支（1+1）：111 層 111 顆帶、7 顆不確定、1 顆不帶；48 層 48 顆帶；16 層 14 顆帶、3 顆不確定。

## 能證明什麼、不能證明什麼

能證明：
- HG008 1+1 區，一個 main clone SNV 在 8 株 clone 裡大多落在同一條 HP（98.0%，隨機 6.2%），分支 SNV 在帶它的株裡也是（99.3%）。這支持 ISA 頁「後代繼承 SNV，也繼承它所在的那條 HP」。
- 119 顆單細胞都帶 main clone SNV（繼承），分支也照參考樹套疊。

不能證明：
- **單細胞看不到 HP。** UG100 short read VCF 只有 `0/1`、沒有定相；要看單細胞的 HP，需要原始 read（CRAM，本機沒有），而且 300 bp read 只能和很近的 germline 位點一起定相。
- **HP1 只是 GIAB 組裝的編號**，不是父源或母源；「HP1 在各株都是 HP1」的意思是「同一條同源染色體」。
- **方向靠錨點。** block 的方向由同一 block 內其他 main clone SNV 的 GIAB 標籤決定；如果某一株整個 block 都換邊，錨點會一起換、仍然定得出方向，所以這個方法看得到「單一 SNV 換邊」，對「整段一起換邊」靠 11-20 的成對比較和錨點一致率（≥ 80%）。
- 37% 的 main clone SNV 沒有定出 HP；8 株是同一細胞株的選殖株，不是病人腫瘤；8 株不是 p23 本身。

## 這個結果會改變什麼決定

不會改變模擬器設定。它是 ISA 頁「SNV 留在原來的 HP」在 1+1 區的實測，可以放進投影片。

## 重跑

```bash
N=/big8_disk/yungjen114/data/HG008/NIST
O=lab_report/hg008_hap_inheritance/2026-11-23_hg008_1p1_hap_inheritance
python3 -I tools/hg008_snv_hap_inheritance.py /big8_disk/boyu114/benchmark_data/GIAB/HG008 \
  lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_patterns.tsv \
  $N/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz \
  $N/somatic-stvar-CNV_v0.6_20261006/GRCh38/GRCh38_HG008-T-V0.6_somatic-CNV_PASS.draftbenchmark.calls.bed \
  lab_report/hg008_tree/2026-11-07_hg008_sc_check/tables/sc_calls.tsv.gz lab_report/hg008_tree/2026-11-07_hg008_sc_check/tables/cell_sensitivity.tsv $O/tables
python3 tools/plot_hg008_snv_hap_inheritance.py $O/tables $O/hap_inheritance.png
```

「只有 1 株不同」與染色體分布是看到結果後才算的，用來解釋不一致的 SNV。
