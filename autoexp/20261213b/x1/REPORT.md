（子代理原文，X1：HG008 多 SNV read 是什麼、對重建有沒有用，2026-12-13；主代理未改寫）

## X1 報告：HG008 的多 SNV read 是什麼、對重建有沒有用（autoexp 20261213b 探索線）

**結論**
- 成簇大多是真的突變，比對假象只佔少部分。
- 多出來的部分主要來自 1 kb 內的「同一次事件」：相鄰 1–2 bp 的雙鹼基突變（DBS），以及 100–1000 bp 內同股的 APOBEC 群聚（TCW 位置上的 C>T／C>G，也就是 omikli／kataegis）。1 kb 內合併成一個事件後，36 kb 上 ≥ 3 個 SNV 的比例從 7.1% 降到 1.5%，和「每 1 Mb 內均勻」的虛無模型（1.5–1.8%）相同。也就是說，扣掉這些事件後剩下的只是 Mb 尺度的密度差異。
- 這些群聚幾乎全是同一分枝、同一條 HP，所以 ≥ 3 SNV 的 read 單倍型對排樹幾乎沒有額外資訊。建議不要做 ≥ 3 SNV 的似然。
- diplosim 早就有 `--cis-cluster-frac`（同一分枝、同一 HP、離錨點 1 kb 內）。設 0.07 就能重現真實的間距分布。但 diplosim 的讀數有一個和真實不一樣的地方，要先修（見下方「意外發現」第 1 點）。

**1. 間距與多 SNV read（固定讀長；benchmark 有 9,810 個 SNV；虛無模型各 3 次、diplosim 各 10 個 seed 取平均）**

| 集合 | 間距 < 1 kb | ≥ 3 SNV（36 kb） | ≥ 3 SNV（111 kb） | ≥ 2 SNV（36 kb） |
|---|---|---|---|---|
| 真實 benchmark | 0.071 | 0.071 | 0.159 | 0.239 |
| 在 benchmark bed 內均勻 | 0.004 | 0.007–0.011 | 0.071 | 0.13 |
| 每 1 Mb 內均勻（保留 Mb 尺度密度） | 0.005 | 0.015–0.018 | 0.11 | 0.15 |
| 真實，1 kb 內合併成一個事件 | – | 0.015 | 0.085 | 0.141 |
| diplosim 現行（位置均勻） | 0.006 | 0.014 | 0.113 | 0.165 |
| diplosim `--cis-cluster-frac 0.07` | 0.073 | 0.054 | 0.164 | 0.257 |

- **1 kb 內的相鄰 SNV 對**（benchmark 共 696 對，12% 的 SNV 屬於多 SNV 事件），依距離分：
  - 1 bp：299 對。標籤相同 166／166，HP 相同 198／198，屬於 DBS。
  - 2–100 bp：257 對。多在重複序列或低可比對區（重複序列 145／257），可能有一部分是假象。
  - 101–1000 bp：140 對。TCW 佔 151／280（其他 SNV 只有 20%），同一參考股 100／115，標籤相同 111／114 → APOBEC 群聚。
- kataegis（≥ 6 個 SNV、平均間距 ≤ 1 kb）：23 處、195 個 SNV。同一參考股的視窗 57／153，隨機預期約 31。
- **密集視窗**（50 kb 內 ≥ 3 個）：350 個視窗、1,360 個 SNV。和非密集 SNV 比，困難區偏多，但仍然少數：

| 特徵 | 密集區 | 非密集區 |
|---|---|---|
| 串聯重複／均聚物 | 0.30 | 0.13 |
| 低可比對 | 0.10 | 0.057 |
| 片段重複（segdup） | 0.035 | 0.049 |
| 沒有 8 株標籤 | 0.31 | 0.105 |

- 最大的兩個視窗是假象候選：chr18:15.5 Mb 有 21 個 T>G，全在低可比對區、都沒有標籤；chrX:0.25 Mb 在 PAR。其餘大視窗（chr13:39.5 Mb、chr3:165 Mb、chr14:66.9 Mb 等）是主幹的 C>T／C>G 群聚。

**2. 真的帶 alt 的 read 連到哪裡**
read 的 HP 是用 HG008-N 已分相的生殖細胞雜合位點判斷的，和 benchmark 分相的一致度 99.9%。8 株標籤只採用 truncal、private、shared_clean 三類。

| | ONT | PacBio | ONT-UL |
|---|---|---|---|
| 帶 alt ≥ 2 個的 read／蓋到 ≥ 2 個的 read | 19,374／80,377 | 31,281／106,808 | 31,856／121,665 |
| 帶 alt ≥ 2 個的 read 中，全部同標籤（多為主幹） | 14,451 | 23,113 | 23,170 |
| alt–alt 落在兄弟標籤（照樹不可能），read 數 | 36＋36 | 65＋45 | 36＋22 |
| 同 HP「A alt、B ref」，A 祖先、B 後代（一致），read 數 | 154 | 153 | 586 |
| 反方向（不一致），read 數 | 29 | 3 | 132 |
| 同標籤卻 A alt、B ref（雜訊），read 數 | 806 | 196 | 1,993 |
| 有排序 read 的有標籤 SNV 對／其中兄弟對／兄弟對兩個方向都看到 | 86／4／0 | 30／1／0 | 342／14／3 |
| 同 HP 標籤 ≥ 3 種的 read | 152 | 233 | 137 |

- 標籤 ≥ 3 種的 read 幾乎全在 4 個 1 Mb 區段：chr20:61、chr4:12、chr15:91、chr8:133 Mb。而且這些 read 在所有位置都是 alt，等於一次事件被單細胞標籤切成好幾種（推測是單細胞的等位基因脫落造成）。扣掉這 4 區後，ONT 只剩約 1 條 → ≥ 3 SNV 的 read 沒有配對以外的資訊。反過來，read 可以拿來修單細胞標籤。
- 模擬（10 個 seed、3 群、1,000 SNV）：每棵樹約 88 對同 HP 配對，其中同分枝 37 對、祖先／後代 50 對、兄弟 1.5 對。加 cis 0.07 後配對變 163 對，多出的全是同分枝對，排序資訊不變。

**意外發現（真實和模擬不同的地方）**
1. **群內的 VAF 不是獨立的抽樣。** 真實資料裡，1 kb 內同 HP 的 SNV 由同一批 read 讀到：read 狀態一致的比例 ONT 92%、PacBio 91%、UL 91%。所以群內 VAF 的變異只有二項獨立預期的 0.10–0.15 倍（ONT 0.0004 對 0.0039，各平台 47–49 群）。diplosim 的 cis 衛星 SNV 是獨立抽讀數（0.34 倍，和獨立預期約 0.45 相符）。直接開 `--cis-cluster-frac` 的話，一個 20 SNV 的群聚會被當成 20 個獨立的 VAF 量測，重建會過度自信。若要加，衛星 SNV 應沿用錨點的讀數。
2. **配對有雜訊底線。** 同標籤、同 HP 的 SNV 對出現「一個 alt、一個 ref」的比例：ONT 2.6%（1,352／51,983）、UL 3.5%、PacBio 0.26%。diplosim 無雜訊時是 0。ONT 的雜訊（806 條 read）比排序訊號（154 條）多，配對項需要錯誤率參數（diplosim 已有 `pair_read_error`，可照這幾個數字設）。
3. HG008 有大段 LOH（例如 chr21 幾乎只有 hap1），30% 的 benchmark SNV 拷貝數為 1。benchmark 是組裝出來的，幾乎全是主幹，不含 private SNV，所以子株分析要靠 8 株標籤集合。

**建議**
- diplosim 的成簇位置：沿用現有 `--cis-cluster-frac`（約 0.07、span 1000；真實 1 kb 內間距中位 2 bp、p90 約 360 bp），但先補「衛星 SNV 共用讀數」，預設關。
- ≥ 3 SNV 的 read 單倍型似然：不做。
- 1 kb 內的群在重建前應合併成一個事件，或在似然中降權。

**檔案**
- 摘要表與腳本都在 `autoexp/20261213b/x1/`：表 `snv_table.tsv`、`dist.txt`、`dist_windows_{bench,union}.tsv`、`collapse.txt`、`gaps_close.txt`、`read_links.txt`、`triple.txt`、`focus_vaf.txt`、`sim_pairs.txt`；腳本 `snv_table.py`、`dist_dense.py`、`collapse.py`、`gaps_close.py`、`read_scan.py`、`read_links.py`、`triple.py`、`focus_vaf.py`、`sim_pairs.py`
- 中間檔沒刪（刪除被權限擋下）：`/bip8_disk/boyu114/autoexp_20261213b_data/x1/{reads,sim,bench_snv.vcf}` 共約 26 MB。

**重跑**（在 `/bip8_disk/boyu114/main_work`；`x1` 指 `autoexp/20261213b/x1`；D＝`/bip8_disk/boyu114/autoexp_20261213b_data/x1`）
1. `python3 x1/snv_table.py x1/snv_table.tsv`
2. diplosim：照任務參數跑 seed 1–10，`--out D/sim/s$s`；再加 `--cis-cluster-frac 0.07` 跑一次，`--out D/sim/cis$s`
3. `python3 x1/dist_dense.py x1/snv_table.tsv D/dist D/sim/s{1..10} D/sim/cis{1..10}`
4. `python3 x1/collapse.py x1/snv_table.tsv`；`python3 x1/gaps_close.py x1/snv_table.tsv`
5. `AUTOEXP_JOBS=autoexp/20261213b/jobs .claude/skills/autoexp/scripts/job run x1_readscan -- python3 x1/read_scan.py x1/snv_table.tsv D/reads 18 ONT ONT_UL PacBio`（約 5 分鐘）
6. `python3 x1/read_links.py x1/snv_table.tsv D/reads x1/read_links.txt ONT PacBio ONT_UL`
7. `x1/triple.py`、`x1/focus_vaf.py` 同樣用 `x1/snv_table.tsv D/reads <平台>`；`python3 x1/sim_pairs.py D/sim/s*`
