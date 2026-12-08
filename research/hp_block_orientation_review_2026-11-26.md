# 用 somatic 錨點把各株 phase block 對到 GIAB hp1／hp2：合理嗎？（2026-11-26）

**結論：** 部分合理。用一份真值單倍型對齊每個 phase block 的方向，是分相 benchmark 的標準做法。但標準做法用 germline 雜合位點當錨點，而且目的是數分相錯誤。我們改用 truncal somatic SNV 當錨點，再拿結果推論「HP 跨株遺傳」，這不是既有慣例。97.7% 能說明「可轉換的區塊裡，truncal SNV 之間的相對位置在 8 株一致」。它不能說明親本來源一致，也不能代表 LOH、CN 區。

- 對應研究問題：`findings.md` Q3。被評估的實驗：`lab_report/hg008_hap_inheritance/2026-11-25_hp_label_origin/`，程式 `tools/hg008_snv_hap_inheritance.py:121-160`。
- 用到的會議：2026-11-25（Q1：說清楚分相與 HP 編號對齊）。
- 方法：3 個 subagent 分頭查（分相 benchmark 慣例、HG008／GIAB 原始檔、方法批判與替代設計），主 agent 回查本機檔案與 HiPhase 原始碼。標 〔已核對〕 的是主 agent 讀過原文；標 〔subagent 擷取〕 的是 AI 從網頁擷取的引文，引用前要回原文核對。

## 1. 分相 benchmark 怎麼對齊 block

| 來源 | 做法 | 對我們的意義 |
|---|---|---|
| WhatsHap compare 文件與 `whatshap/cli/compare.py` `compare_block()` 〔subagent 擷取〕 | 每個 block 試兩種方向，取 Hamming 距離最小的；switch error 不受方向影響 | 支持「先對齊方向再比」 |
| vcfdist wiki〔subagent 擷取〕 | 每個 supercluster 比較正、反兩種方向，取編輯距離低的；預設門檻 0.6 | 和我們的 ≥ 80% 同方向是同一類規則 |
| HiPhase 論文 Holt et al. 2024, doi:10.1093/bioinformatics/btae042〔subagent 擷取〕 | 以 GIAB v4.2.1 germline 分相真值計算 switch、flip、NG50 | 評估對象是 germline，不是腫瘤 |
| Shasta/GFAse, doi:10.1101/2023.02.21.529152〔subagent 擷取〕 | 組裝經 dipcall 轉成分相 VCF，再用 WhatsHap compare 評估 | 用同一人的組裝當分相真值，是已有做法 |

**和我們的差別：** 上面的工具，錨點都是真值和受測資料都有的 germline 雜合位點，目的都是數分相錯誤。在 web search（關鍵字："orient phase block somatic SNV anchors clonal lines"、"HG008 tumor normal diploid assembly somatic haplotype hap1 hap2"）中，沒找到用 somatic SNV 當錨點、跨株比 HP 的做法。

**建議措辭：** 「分相 benchmark 會先把每個 block 對到真值單倍型，再數錯。我們借用同樣的對齊概念，但錨點改用 truncal somatic SNV；這不是既有慣例，需要自己驗證。」不要寫「這是評估分相的常用做法」。

## 2. HG008 的 GIAB 標籤與 HiPhase 〔已核對〕

- **GIAB 標籤來自兩份組裝，不是 8 株：**
  - HG008-N v6.3 用 verkko 2.2（HiFi、ONT、Hi-C）組裝，每條染色體分相（`/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/README.md:145`）。
  - HG008-T v3.4 腫瘤組裝用 dipcall 對到 v6.3（同檔 :146）。
  - 兩者再按單倍型分別跑 rtg vcfeval（同檔 :166）。
  - somatic 變異在能判定時標上 hap1 或 hap2（同檔 :188）。
  - 可能是 subclonal 的變異（VAF < 100%）被排除（同檔 :170），所以標籤只有 truncal 變異。
- **v6.3 的 hap1／hap2 用 Hi-C 分相，沒有 trio。** 它是組裝編號，不是父源或母源。
- **HiPhase 不沿用輸入的相位：**
  - 使用手冊寫：「HiPhase will not use any pre-existing phase information」，並且會「remove or overwrite any existing phase information」（HiPhase v1.5.0 `docs/user_guide.md:343-344`）。
  - 各株的指令都輸入了 HG008-N v6.3 dipcall germline VCF（`HG008T-2D6.deepsomatic.vcf.gz` 標頭 `##HiPhase_command`）。
- **原始結果 55% 高於隨機的可能原因〔程式＋推論〕：**
  - HiPhase 的 A* 在兩條單倍型相同時跳過 1|0（`src/astar_phaser.rs:374-376`），所以每個 block 的第一個雜合位點固定寫成 0|1。
  - 兩株的 block 如果從同一個 germline 雜合位點開始，原始 0|1 就指同一條物理染色體。
  - 這個機制已讀程式確認。它能不能完整解釋 55%，還沒有計算各株共享的 block 起點。
  - 因此 `2026-11-25_hp_label_origin/README.md` 原本「可能沿用 germline VCF 相位」的推論不成立，已更正。
- **同型合子被改成 0/1：** 株的 VCF 標頭有 `bcftools +setGT -- -t q -n c:0/1 -i FMT/GT="1/1"`，所以 1/1 call 在分相前被改成 0/1。在 LOH 區，錨點和受測的 GT 都可能是人工產物。97.7% 來自 11-24 全基因組版本，沒有限定 1+1 區，所以這點會影響結果。

## 3. 風險

1. **同類錨點（最重要）〔推論〕：** 錨點和受測 SNV 都是 truncal somatic SNV。如果某株的整個區塊連同錨點一起換到另一條，轉換後仍判為一致。實際測到的是「相對位置是否保持」，接近分相的可重複性。leave-one-out 只排除受測位點本身。
2. **選擇偏差〔推論〕：** 65% 的「SNV × 株」沒轉成座標，多在 LOH、CN、短區塊。反例最可能出現在這些地方。Refphase 在 64／99 個腫瘤中，看到不同樣本的 CN 事件發生在相反的單倍型上（PLoS Comput Biol 2023, PMC10621967〔subagent 擷取〕）。
3. **生物上本來就難翻轉〔推論〕：** mitotic recombination 或 CN-LOH 會讓 SNV 變成同型合子或消失，不會留成另一條上的雜合位點。所以在雜合、二倍體區，一致是預期結果，這個測試的鑑別力有限。
4. **獨立性只確認一部分：** GIAB 的確認步驟用了「HG008-T and HG008-N alignments across multiple technologies」（README:150）。8 株的 read 有沒有包含在內，沒有確認。

## 4. 其他做法（方案，帶到週會，不在週間實作）

| 方案 | 核心想法 | 優點 | 風險／成本 |
|---|---|---|---|
| A. germline 錨點 | 用各株的 `HG008T-<clone>.dipcall.germline.vcf.gz`，它和 somatic call 共享 PS。用 germline 雜合位點替每個 block 定向 | 錨點和受測 SNV 不同類，消除同類錨點問題；錨點多 | 要下載各株 germline VCF（先問實驗室有沒有副本）；dipcall GT 是否為 hap1\|hap2，未確認 |
| B. read 直接成對（Conbase、LiRA 式） | 在每株直接數同時帶 SNV alt 和鄰近 germline allele 的 read | 不依賴 block 定向 | 只涵蓋一個讀長內的位點；LiRA 只有 17–27% 候選可分析〔subagent 擷取〕 |
| C. 現行流程加對照 | 正對照：germline 位點當受測；負對照：打亂各株 block 方向、改測 LOH 區；依株數 k 分層，對照 2^(1−k) | 改動最小 | 同類錨點的問題只能量化，不能消除 |

## 5. 待核對

- HG008 組裝預印本（doi:10.64898/2026.05.01.722316）只讀到公告。hap1／hap2 怎麼建、v3.4 用哪批細胞，要回查全文。
- 第 1、3 節標 〔subagent 擷取〕 的引文，還沒逐篇讀原文。
