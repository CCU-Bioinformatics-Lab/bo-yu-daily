（子代理原文，X2：HG008 真實資料的同讀數配對型態 vs 單細胞真值；主代理未改寫。檔案：/bip8_disk/boyu114/autoexp_20261211c_data/x2/ sibcheck.py、tab.py、filt.py、pairs_annot.tsv、pairs_annot_f.tsv、tables.txt、filt_tables.txt）

## HG008 真實資料檢查：同一條 read 上的「sibling 型」能不能用

結論：
- 偽陽性可以量：在 HG008 ONT 裡，同一克隆或上下層的 SNV 對，只要兩個 SNV 在同一條 HP、該 HP 拷貝數為 1、兩點距離大於 10 bp、不在低可比對區或 segdup，sibling 型是 0/601（P1）、0/553（P2）。這和模擬的「拷貝數 1 時約 0」一致。
- 敏感度量不到：HG008 的 p23 bulk 裡沒有「兩個 SNV 都有真值、又分在不同枝」的 SNV 對，兩份表都是 0/0。p23 只看得到 main ⊃ A ⊃ D ⊃ E 這一條巢狀鏈（12-03 報告、119 顆單細胞都是 111 ⊃ 48 ⊃ 16）。C、F 和 8 條 private 枝在 p23 測不到。所以 HG008 只能驗偽陽性，不能驗敏感度。
- 四個過濾都不能少：不加過濾時，真實資料的偽陽性很高。

### 資料與真值
- P1：/bip8_disk/boyu114/autoexp_20261210b_data/real/bulk/HG008.pairs.tsv.gz（ONT tumor，NIST v0.4 somatic SNV，兩點距離 ≤10 kb，1,916 對）。每個 SNV 的 HP 取自 HG008.snv.tsv.gz：alt read 至少 90% 在同一條 HP、至少 2 條。
- P2：11-15 的表 lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/pairs.tsv（ONT，ClairS PASS，只含 NIST 1+1 區，距離 ≤100 kb，58,955 對，表裡已有 HP）。
- 真值：8 株樹（11-07）lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_classes_vaf0.25_qual20.tsv；只收 truncal、shared_clean、private 且 pattern 剛好等於樹上某節點的 SNV。關係：同節點 = same；子集 = anc；交集為空 = diff。
- 兩個 SNV 都有真值的對數：P1 1,004（read ≥10 的 1,002），P2 1,383（read ≥10 的 1,005）。用到的節點只有 main、A、D、E、C 各一點、p_SC14 一點，沒有任何 diff。
- 拷貝數：NIST CNV v0.6 PASS bed（tumor assembly 單倍型，和 HP 不一定對應）→ SNV 所在 HP 的 CN 用估的：區段總 CN × 局部 germline het 的 HP 比例，四捨五入。P2 全部在 1+1 區。

### 型態定義（n_both ≥ 10）
sib：n_alt_alt = 0 且 n_alt_ref ≥ 2、n_ref_alt ≥ 2；same：n_alt_alt ≥ 1、另兩個 0；nested：n_alt_alt ≥ 1、另兩個恰一個 0；mixed：n_alt_alt ≥ 1、另兩個都 ≥ 1；其他 uninf。

### 表 1：逐步加過濾後的 sibling 型（sib 對數／該類總數）
| 過濾 | P1 同節點 | P1 上下層 | P1 main 與無標籤 | P1 都無標籤 | P2 同節點 | P2 上下層 | P2 main 與無標籤 | P2 都無標籤 |
|---|---|---|---|---|---|---|---|---|
| F0：read ≥10 | 78/978 | 6/24 | 48/127 | 148/754 | 235/960 | 10/45 | 139/262 | 1062/54456 |
| F1：加「同一條 HP」 | 0/867 | 0/17 | 1/68 | 108/452 | 1/662 | 0/26 | 7/84 | 33/45162 |
| F2：加「該 HP 的 CN = 1」 | 0/778 | 0/16 | 0/60 | 86/272 | 1/662 | 0/26 | 7/84 | 33/45162 |
| F3：加「距離 >10 bp」 | 0/618 | 0/16 | 0/54 | 0/62 | 1/571 | 0/26 | 7/83 | 33/45055 |
| F4：加「不在低可比對區或 segdup」 | 0/586 | 0/15 | 0/54 | 0/40 | 0/530 | 0/23 | 0/59 | 0/24 |
- 偽陽性率（F4，同節點＋上下層）：P1 0/601（95% 上界約 0.5%）；P2 0/553（上界約 0.54%）。
- 該 HP 的 CN > 1（P1，同 HP、距離 >10 bp、不在難區）：1/15 是 sib（chr20 56.9 Mb 擴增區，main 與無標籤 → 假的）。和模擬「CN > 1 時約 1–3%」方向一致，但只有 15 對。
- 沒有分相時偽陽性很高：同節點但兩個 SNV 在不同 HP：P1 75/75 sib，P2 194/209（反式）。HP 不明的同節點對 P2 40/89 sib。「同一條 HP」是必要條件。

### 表 2：F4 之後其餘型態分布（「容錯」＝把只有 1 條的 n_alt_ref 或 n_ref_alt 當 0）
| 表與類別 | 對數 | 嚴格 same／nested／mixed | 容錯 same／nested／mixed |
|---|---|---|---|
| P1 同節點 | 586 | 458／119／9 | 565／21／0 |
| P1 上下層（A 對 main） | 15 | 0／13／2 | 13／2／0 |
| P2 同節點 | 530 | 191／255／84 | 413／109／8 |
| P2 上下層 | 23 | 3／20／0 | 8／15／0 |
- 嚴格規則：上下層多半是 nested（P1 13/15，P2 20/23），但同節點也有 20%（P1）到 48%（P2）是 nested（定序錯誤或錯配；P2 沒過濾鹼基品質）。單看「有沒有 1 條不一致的 read」分不開 same 和 nested。
- 容錯規則：同節點變乾淨，但 A 對 main 也幾乎變成 same（A 細胞比例約 0.93，每對只有 1–2 條「只有 truncal 是 alt」的 read）。CCF 很接近時 nested 訊號和雜訊同量級。sibling 型要兩邊各 ≥2 且 n_alt_alt = 0，受影響小得多。

### 意外發現（真實資料才有的偽陽性來源）
1. 相鄰鹼基的假 SNV 對：F2 之後 P1 剩下的 86 對 sib 全部是距離 1–7 bp 的相鄰位點（如 chr7:49588802–809、chr9:13236270–276、chr13:30003097–102、chr18:63073078–083、chr19:43978935–940），像 STR 或 indel 錯位比對被拆成多個 SNV，NIST v0.4 裡也有。距離 >10 bp 全部排除。
2. segdup 和著絲粒附近：P2 有 33 對無標籤 sib 和 7 對 main 與無標籤 sib，集中在 chr15:17–28 Mb、chr20:26.4 Mb、chr13:17.7 Mb、chr16:88.1 Mb、chrX；很可能是旁系同源 read 錯配（PSV）。11-15 的密集 SNV 叢集也幾乎全在這些區：加難區過濾後 45,055 對只剩 24 對。
3. chrX：P1 的 PAR1（chrX:249–250 kb）一叢 sib；P2 一對 main 對 main 的 sib（chrX:104011456/104022048，n_alt_ref 24、n_ref_alt 11），在 segdup 或難區，可能 HP 標錯或錯配；都被 F4 排除。
4. HP 不明的 SNV 對不能用（一半是反式）。
5. 敏感度在 HG008 上無法驗：p23 裡和 A 並列的另一枝（不帶 A 的約 7% 細胞）沒有 SNV 真值。以 ONT 44x 估：同 HP 每對約 15 條 read，兩個姊妹克隆要各 ≥2 條，細胞比例大約要 ≥0.15–0.2。HG008 沒有這樣的姊妹群（推論）。

### 對模擬的意義
- 偽陽性結論在真實資料成立，但只在四個條件同時成立時：同一條 HP、該 HP 的 CN = 1、距離 >10 bp、不在低可比對區或 segdup。模擬沒有 STR 和 segdup。
- nested 和 same 在真實資料的雜訊下限：每對約 1 條不一致的 read，佔 20–48%。模擬若沒有這個錯誤率，ancestor 判定會偏樂觀。

### 重跑
cd /bip8_disk/boyu114/autoexp_20261211c_data/x2; python3 -I sibcheck.py .; python3 -I tab.py > tables.txt; python3 -I filt.py > filt_tables.txt
其他輸入：難區 BED /big8_disk/boyu114/benchmark_data/GIAB/stratifications_v3.6/GRCh38/Union/GRCh38_notinalllowmapandsegdupregions.bed.gz；CNV /big8_disk/yungjen114/data/HG008/NIST/somatic-stvar-CNV_v0.6_20261006/GRCh38/GRCh38_HG008-T-V0.6_somatic-CNV_PASS.draftbenchmark.calls.bed；p23 分支 lab_report/hg008_tree/2026-12-03_clone_tree_in_p23_bulk/README.md。
