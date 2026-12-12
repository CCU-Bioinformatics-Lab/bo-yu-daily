（子代理原文：探索線 HG008 clone 對比探勘；主代理未改寫。資料與腳本：/bip8_disk/boyu114/autoexp_20261212_data/explore/）

## 結論

在 HG008 真實 long-read bulk 資料裡，除了 VAF 以外，subclone 的 SNV 至少有一個新訊號，兩個平台都看得到：**支持 alt 的 read，CpG 甲基化程度和同位點 ref read 不一樣**，而且方向和大小依 clone 而定。

- E 支（SC14、SC28 那條線，p23 單細胞約 16/119）的 alt read，整條 read 的 5mC 平均比**同一 haplotype 的 ref read**高：
  - PacBio：+0.044（95% CI 0.030–0.058）
  - ONT：+0.073（CI 0.038–0.104）
- 對照組 truncal 的 alt − ref 是 0.000（PacBio，CI ±0.003）。

這個訊號和 VAF 的相關很低（Spearman ρ 為 −0.07 到 −0.26，低於門檻 0.5）。單一 SNV 能分開的程度弱（AUC 約 0.63–0.69），但整群 SNV 一起看就很強：約 15 個 SNV（PacBio）或約 60 個（ONT）就能在 z=3 下測出 0.044 的差。所以它適合拿來判斷兩群 VAF 相近的 SNV 要不要拆開，不適合用來分類單一 SNV。

第二個有用的訊號是三核苷酸序列背景（mutational signature），但效果弱，而且 CloneSig 這類已發表的方法已經在用，不是 long read 特有。其他 read 層級的特徵扣掉 VAF 和深度之後，都沒有可用的差異。

## 資料與分組

- 標籤直接沿用 `lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_classes_vaf0.25_qual20.tsv`（8 株選殖株的「誰有這個 SNV」pattern），沒有重算。
- 分組方式和 12-03 的報告一致，只用 bulk 測得到的分支，不含 low_qual，只用單鹼基 SNV：

| 組 | 內容 | 位點數 | PacBio 中位 VAF |
|---|---|---:|---:|
| T | truncal，隨機抽 2,500 個 | 2,500 | 0.54 |
| A | 除了 3E4 的 7 株 | 393 | 0.60 |
| B | 除了 3E4、SC6 | 19 | 0.43 |
| D | SC14、SC24、SC28、SC9 | 19 | 0.13 |
| E | SC14、SC28 | 129 | 0.055 |

- 另外放了 bulk 裡不存在的分支當錯誤基線：C（2D6,2E6）58 個、F（SC24,SC9）31 個、private 隨機 400 個。
- BAM 用共用副本 `PacBio/HG008.bam`（116×，MM/ML 只有 5mC）和 `ONT/HG008.bam`（63×，5mC 加 5hmC）。

## 結果

| 特徵 | 對比 | 效果 | 扣掉 VAF 後的檢定 | 和 VAF 的 ρ | 能不能用 |
|---|---|---|---|---|---|
| **alt read 與同 haplotype ref read 的整條 read 5mC 差** | E 對 A／T | PacBio 每位點 AUC 0.67／0.64（p=1e-6／0.06）；ONT 方向相同 | 群體 CI 不含 0，兩平台重現 | −0.26 | **能**，在群層級最有用 |
| alt read 與全部 ref read 的 5mC 差（不分相） | E 對 T | PacBio 合併後 +0.041 對 +0.0002；ONT +0.053 對 +0.015 | E 對 T 的 LR p=0.22（每位點有雜訊） | −0.07 | 能，比分相版弱 |
| 同上，±1 kb 內的 5mC | E 對 T | PacBio +0.043 對 0.000；ONT +0.060 對 +0.016 | 同上 | 低 | 同上 |
| 三核苷酸序列背景，96 類 naive Bayes，10-fold CV | T 對分支 | AUC 0.56（p=8e-6）。TCW（APOBEC）T 22.8%、A／E 14%（p=1e-7）；C>A 在分支較多；DBS 和 1 kb 內的聚集在 T 較多（p=0.01、0.004） | 和 VAF 無關 | 0.03 | 弱；只能群層級用；有已發表的方法 |
| alt 與 ref 的 BQ 差 | T 對 A | AUC 0.557 | PacBio LR p=1e-10 | PacBio −0.02，ONT 0.45 | 不能：效果太小，ONT 和 VAF 相關 |
| strand 失衡、soft clip、SA／supplementary、read 長度、在 read 上的位置、divergence（de）、MAPQ | 各對比 | 低 VAF 組在中位數上「顯著」 | LR 全部不顯著；合併後的 alt−ref 差 CI 都含 0 | — | 不能，只是 alt read 少造成的假象 |
| GC、homopolymer、GIAB 困難區、低 mappability、segdup、±5 kb 內 germline het 密度 | T 對分支 | 不顯著 | — | — | 不能 |
| 5hmC（只有 ONT） | E 對 T | +0.005 對 −0.005 | CI 勉強分開 | 低 | 證據不足 |

同 haplotype 對比的細節（整條 read 5mC 平均，位點 bootstrap 500 次）：

- E：
  - PacBio：alt−RS +0.044、alt−RO +0.040、RS−RO −0.011（含 0）。也就是非 E 細胞在同一條 haplotype 上和另一條沒有差別，只有 E 細胞偏高。
  - ONT：alt−RS +0.073、RS−RO −0.013。
- E 的穩健性檢查都還在：拿掉 CpG 位點、拿掉 C>T、只留 nalt≥4、chr1–11 和 chr12 以後分開算，PacBio 的平均差都在 0.021–0.036。
- A：PacBio alt−RS −0.045（CI −0.066 到 −0.020），代表 3E4 那條約 7% 的少數譜系甲基化較高。但同 haplotype 的 ref read 很少（中位每位點 1 條），而 A 有 1/3 是 shared_absent_in_loh、1/4 是 shared_lost，可能有分相錯誤。ONT 是 −0.029（CI 含 0），**算暫定**。
- D（19 個）：兩個平台都不顯著，位點太少。

## 方法

- `extract.py`：用 pysam pileup（不過濾，排除 secondary、dup），把 read 分成 alt／ref，記錄 MAPQ、該位點 BQ、±10 bp 平均 BQ、strand、read 長度、soft clip、到 read 端點的距離、de、SA、從 MM/ML 算的 ±1 kb 和整條 read 的 5mC 與 5hmC 平均。每個位點算 alt 平均、ref 平均和兩者的差。
- `sitefeat.py`：三核苷酸序列背景、GC ±50、homopolymer、到最近 SNV 的距離、NIST phased germline het／hom（±5 kb）、GIAB v3.6 stratification。
- `analyze.py`：Mann–Whitney 給 AUC。另做 logistic LR test：基準模型是 VAF、VAF²、log 深度，加上該特徵看有沒有多出解釋力（「扣掉 VAF 後」那欄），並算和 VAF 的 Spearman ρ，再做 Bonferroni。
- `pooled.py`：合併所有 read 算 alt−ref 差，用位點 bootstrap 給 CI，排除 alt read 少造成的中位數偏差。
- `context.py`：96 類 naive Bayes，10-fold CV。
- `hapmeth.py` 與 `hapana.py`：用 ±8 kb 內 NIST HG008-N 已 phase 的 het SNP 投票決定每條 read 的 haplotype（MAPQ≥20），然後比 alt 對同 haplotype ref（RS）、alt 對另一條 haplotype ref（RO）。T 隨機 400 個加全部 A、B、D、E。

## 重跑指令

```bash
cd /bip8_disk/boyu114/autoexp_20261212_data/explore
export OMP_NUM_THREADS=1 AUTOEXP_JOBS=/bip8_disk/boyu114/main_work/autoexp/20261212/jobs
J=/bip8_disk/boyu114/main_work/.claude/skills/autoexp/scripts/job
python3 scripts/make_sites.py out
python3 scripts/sitefeat.py out/sites.tsv out/all_snv_pos.tsv out/sitefeat.tsv
$J run explore_pb -- bash -c "cd $PWD && python3 scripts/extract.py /big8_disk/yungjen114/data/HG008/PacBio/HG008.bam out/sites.tsv out/feat_pb.tsv 8"
$J run explore_ont -- bash -c "cd $PWD && python3 scripts/extract.py /big8_disk/yungjen114/data/HG008/ONT/HG008.bam out/sites.tsv out/feat_ont.tsv 8"
cd out && python3 ../scripts/analyze.py feat_pb.tsv sitefeat.tsv pb && python3 ../scripts/pooled.py pb_merged.tsv pb_pooled.tsv && python3 ../scripts/context.py   # ONT 同樣做，tag 換成 ont
$J run explore_hap_pb2 -- bash -c "cd .. && python3 scripts/hapmeth.py /big8_disk/yungjen114/data/HG008/PacBio/HG008.bam out/sites.tsv out/hapmeth_pb.tsv 8"
python3 ../scripts/hapana.py hapmeth_pb.tsv hap_sites_pb.tsv hap_summary_pb.tsv
```

每個抽取步驟約 1–3 分鐘。腳本沒有用 `python3 -I`，因為 numpy 裝在 user site。

## 注意事項

- **細胞株：** 甲基化差異可能是培養中各 clone 的細胞狀態不同（例如增殖速度），不一定能推到腫瘤組織。訊號清楚的只有 E 一個 subclone（129 個 SNV）。A 的反向訊號是暫定，D 和 B 的 SNV 太少。
- **標籤雜訊：** 標籤來自第 13 代分出、PacBio 定序的 8 株選殖株，bulk 是 Liss 第 23 代，兩條培養路線不同。E 的 SNV 在 bulk VAF 約 0.05，部分「alt read」可能是錯誤。不過 bulk 不存在的分支（C、F、private）的錯誤 read 沒有一致的甲基化方向。
- **ONT 偏差：** ONT 在 truncal 也有 +0.015 的 alt−ref 偏差（ref read 的 de 較高，看起來和讀取品質有關），所以 ONT 要和 truncal 基線相減後再看。ONT 的分相也比較雜（T 有 165 個位點出現「同 haplotype ref」，理論上應該沒有）。
- **限制：** 同 haplotype 的版本要用到 germline het 分相（屬於 HP 分相，不是被禁止的同 read SNV 對）；不分相的版本也看得到效果，但比較弱。沒有做拷貝數校正（CN 只是背景因素，沒拿來當特徵）。replication timing 本機沒有現成資料，沒做。
- **對分群的意義：** 每個 SNV 的 AUC 只有 0.6–0.7，要當成群層級的 emission，例如每群一個甲基化平移參數，主要用來拆開 VAF 相近、甲基化不同的群。模擬器目前沒有這個機制。

## 檔案

全部在 `/bip8_disk/boyu114/autoexp_20261212_data/explore/`，共 18 MB：

- `scripts/`：make_sites、extract、sitefeat、analyze、pooled、context、hapmeth、hapana
- `out/` 的摘要表：sites.tsv、`{pb,ont}_merged.tsv`、`{pb,ont}_tests.tsv`、`{pb,ont}_pooled.tsv`、`hap_sites_{pb,ont}.tsv`、`hap_summary_{pb,ont}.tsv`、ctx_scores.tsv
- 每條 read 的表：hapmeth_pb.tsv、hapmeth_ont.tsv（各約 5 MB）

刪除權限被拒絕，所以小的測試檔和 log（test_sites.tsv、test_pb.tsv、*.err）還留在 `out/`，需要清理的話請手動刪除。沒有改動任何 git 追蹤的檔案，也沒有 commit。
