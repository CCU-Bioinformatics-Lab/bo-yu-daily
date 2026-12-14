（子代理原文，探索線 x_err：HG008 真實 read 的錯誤結構，2026-12-14；主代理未改寫）

## x_err 結論：ONT 的讀錯並不獨立，最大的偏差來自一小群品質很差的 read

**結論**：在 ONT 上，「每條 read、每個位點的錯誤彼此獨立」這個假設不成立。

- **最大的偏差是「壞 read」**。
  - 以一條 read 所有鹼基 BQ 的平均值來分：平均 BQ <10 的 read 占 3.2%，換錯 allele 的比例是 ALT→REF 25.5%、REF→ALT 6.9%；平均 BQ 10–20 的 read 占 3.8%，比例是 13.8%／3.8%；平均 BQ ≥25 的 read 占 88.8%，只有 1.39%／0.30%。分母是 95,419 條已分 HP、MAPQ≥20 的 read。
  - 用另一個門檻看：錯誤數高出自己期望值 z>4、且至少 3 個錯的 read 有 2,558 條（占 2.7%），它們扛了全部錯誤的 37.6%。若錯誤獨立，這種 read 只應有 0.1%。
  - 每條 read 錯誤數的變異數是獨立模型的 2.7 倍（1.92 對 0.71）。有 ≥10 個錯的 read 有 393 條，獨立模型預期只有 41 條。
  - 這些 read 的特徵是平均 BQ 中位數 9.7（其他 read 37.1）、與參考的差異（divergence，de）中位數 16%（其他 0.7%）。長度和 MAPQ 不是主因。
  - 平均 BQ <10 的 read 占 3.8%，dorado 平常會把這類 read 濾成 fail，所以這份 BAM 看起來沒做品質過濾。這點是推論，沒有查 BAM 的產生流程。整份 BAM 只有一個 read group（dorado 0.3.4 sup）。
- **去掉壞 read 之後仍有相關**：拿掉平均 BQ 最差的 10% read，同一條 read 上「兩個位點同時錯」的次數，仍是位點錯誤率相乘所得期望值的 1.6–1.9 倍。
- **ALT→REF 和 REF→ALT 不對稱**：全體 2.47% 對 0.67%，好的 read 是 1.39% 對 0.30%。
- **哪些假設大致成立**：錯誤率沿 read 位置幾乎均勻、正反股沒有差別、read 長度和錯誤無關。
- **PacBio**：沒有壞 read 這個現象（變異數只是獨立模型的 1.17 倍）。它的偏差集中在少數位點：0.2% 的位點扛了 43% 的錯誤（錯誤率 ≥20% 的位點有 82 個）。

**對 diplosim 的建議（推論）**：ONT 錯誤可以用兩類 read 混合來模擬，約 7% 是壞 read（ALT→REF 約 20%、REF→ALT 約 5%），其餘是好 read（約 1.4%／0.3%）。另一個做法是實際分析時直接丟掉平均 BQ <20 的 read，大部分偏差就消失了。PacBio 則應該模擬少數高錯誤位點，而不是 read 層級的相關。

---

### 1a. 同一條 read、同一 HP 上兩個生殖系雜合位點的錯誤相關（ONT，排除 HP 切換 read）

- 表中「錯誤」= 這條 read 在該位點顯示的是另一條 HP 的 allele。
- 「觀測/期望」的期望值 = 兩個位點各自錯誤率相乘後加總。位點錯誤率用「扣掉這條 read 本身」的其他 read 算，這樣能排除「本來就難讀的位點」造成的假相關。

| 距離 | 位點對數 | P(錯) | P(第二點錯｜第一點錯) | 倍數 | 觀測/期望 | 拿掉最差 10% read 後的觀測/期望 | 兩點 BQ 都 ≥20 時的觀測/期望 |
|---|---|---|---|---|---|---|---|
| <1 kb | 542 萬 | 1.36% | 8.4% | 6.2 | 3.3 | 1.8 | 1.6 |
| 1–5 kb | 1,734 萬 | 1.35% | 7.1% | 5.3 | 3.7 | 1.7 | 1.3 |
| 5–20 kb | 3,684 萬 | 1.36% | 6.8% | 5.0 | 3.9 | 1.7 | 2.1 |
| >20 kb | 1,490 萬 | 1.36% | 6.8% | 5.0 | 4.1 | 1.6 | 1.7 |

- ONT 的相關幾乎不隨距離衰減，表示它來自整條 read 的品質，而不是局部問題。
- PacBio（排除 HP 切換 read）：

| 距離 | P(錯) | P(第二點錯｜第一點錯) | 倍數 | 觀測/期望 |
|---|---|---|---|---|
| <1 kb | 0.18% | 6.7% | 38 | 2.1 |
| 1–5 kb | 0.16% | 1.1% | 6.6 | 1.6 |
| 5–20 kb | 0.16% | 0.34% | 2.1 | 2.3 |

  PacBio 只有 1 kb 內相關明顯，而且大多可由少數難讀位點解釋。

### 1b. 每條 read 的錯誤數：觀測值與獨立模型比較

| 每條 read 錯誤數 | ONT 觀測 | ONT 獨立模型 | PacBio 觀測 | PacBio 獨立模型 |
|---|---|---|---|---|
| 0 | 73,645 | 65,589 | 175,567 | 174,965 |
| 1 | 14,181 | 21,241 | 4,685 | 5,447 |
| 2 | 3,625 | 6,002 | 569 | 540 |
| 3 | 1,464 | 1,691 | 154 | 109 |
| 4 | 760 | 509 | 65 | 32 |
| 5–9 | 1,351 | 346 | 61 | 12 |
| ≥10 | 393 | 41 | 4 | 0 |
| 變異數比（觀測/獨立模型） | 2.70 | | 1.40 | |
| 扛 50% 錯誤的 read 比例 | 4.1% | 8.9% | 1.1% | 1.4% |

ONT 依 read 平均 BQ 分組（`ont_mixture.tsv`，MAPQ≥20、已分 HP 的 read）：

| read 平均 BQ | read 占比 | ALT→REF | REF→ALT |
|---|---|---|---|
| <10 | 3.2% | 25.5% | 6.9% |
| 10–20 | 3.8% | 13.8% | 3.8% |
| 20–25 | 4.2% | 4.4% | 1.2% |
| ≥25 | 88.8% | 1.39% | 0.30% |

- 依 de 分組結果一樣：de 最高的 10% read 錯誤率 8.9%，最低的 10% 只有 0.31%。
- MAPQ 20–59 的 read 錯誤率 8.6%，但這類 read 只有 479 條。
- read 長度 6 組的錯誤率都在 1.4–1.6%，沒有差別。

### 2. 錯誤率與「離 read 端點距離」的關係

| 離最近 read 端點 | ONT 觀測數 | ONT 錯誤率 | ONT ALT→REF | PacBio 錯誤率 |
|---|---|---|---|---|
| 0–500 bp | 8.9 萬 | 1.65% | 2.68% | 0.21% |
| 0.5–2 kb | 27.5 萬 | 1.64% | 2.61% | 0.19% |
| 2–10 kb | 128 萬 | 1.55% | 2.46% | 0.20% |
| >10 kb | 115 萬 | 1.49% | 2.43% | 0.22% |

ONT 端點附近只高約 10%，5' 端和 3' 端一樣。PacBio 完全平坦。

### 3. 覆蓋至少 1 個雜合位點的 read 長度

| 平台 | read 數 | p10 | 中位數 | p90 | 每條 read 的雜合位點數（中位數，p90） |
|---|---|---|---|---|---|
| ONT | 140,358 | 2,140 | 29,480 | 48,272 | 13，60 |
| PacBio | 254,020 | 12,596 | 17,019 | 23,812 | 12，37 |

### 4. read 內 HP 切換

判定條件：至少 6 個資訊位點，切點兩側各至少 3 點、各自 ≥80% 一致，且兩側屬於不同 HP。

| | ONT | PacBio |
|---|---|---|
| 可檢查的 read | 85,971 | 164,927 |
| 有切換的 read | 178（0.21%） | 180（0.11%） |
| 其中切點和至少 3 條 read 共用（推論是真值 VCF 分相錯，不是 read 的問題） | 81 | 166 |
| 不共用的切換（看起來是 read 本身的問題） | 97（0.11%） | 14（0.008%） |
| 切點離 read 端點距離（p10／中位數／p90） | 1.4／5.6／12.4 kb | 1.9／4.7／8.1 kb |

- 兩個平台在同樣的位置一再出現切換：chr5:21.93M（ONT 24 條、PacBio 36 條）、chrX:103.99M（16 條、50 條）。PacBio 還有 chr15:28.4M 一帶多處。這些是真值分相的切換錯誤，會讓 read 層級的方法在這些位置看到假的 HP 錯誤。
- ONT 切換 read 的平均 BQ 中位數 31，一般 read 是 37。

### 5. 其他意外發現

- **ONT BAM 疑似含 fail read**：read 平均 BQ <10 的占 3.8%。單一 read group，dorado 0.3.4 sup。
- **ONT 也有難讀位點，但比 PacBio 輕**：9.4% 的位點扛 50% 的錯誤（錯誤率相同的二項模型是 14%）。錯誤率 ≥20% 的位點有 305 個（0.46%），扛 10% 的錯誤。錯誤數為 0 的位點占 63%，二項模型是 55%。
- **PacBio 的錯誤極度集中在位點**：0.3% 的位點扛 50% 的錯誤（二項模型是 7%）；95% 的位點完全沒錯（模型是 84%）。PacBio 的 MAPQ<60 read 在壞 read 中占 12%，一般 read 只占 0.1%，推論和比對到錯誤位置有關。
- **ONT 單一鹼基的 BQ 很有用**：BQ 0–9 的錯誤率 15.4%，BQ ≥40 只有 0.19%。
- 不分相 read 很少：MAPQ≥20 的 read 中，HP 判不出（<70% 一致）的 ONT 只有 962／139,315。
- 正反股沒有差別：ONT 1.53% 對 1.54%，PacBio 0.20% 對 0.19%。

### 做法

- 從 1+1 區隨機抽 50 kb 窗口（ONT 1,500 個、PacBio 1,000 個，seed 1）。每條 read 只在它比對起點所在的窗口計一次，所以不重複。
- 對每條 read 記下它覆蓋的每個雜合位點：allele、在 read 上的位置、BQ；另記 read 長度、MAPQ、平均 BQ、de。
- 雜合位點的條件和 G1 一樣：HG008-N 已分相、HG008-T 基因型相同、雙等位單鹼基；分析時只用離鄰近變異 >10 bp 的位點。
- read 的 HP 由它自己所有位點多數決（至少 4 點、≥70% 一致）。主分析只用 MAPQ≥20 的 read。

### 重跑指令（從專案根目錄）

```
D=/bip8_disk/boyu114/autoexp_20261214_data/x_err
AUTOEXP_JOBS=autoexp/20261214/jobs .claude/skills/autoexp/scripts/job run xerr_ont -- python3 autoexp/20261214/x_err/read_hets.py $D/ont --n 1500 --jobs 8
AUTOEXP_JOBS=autoexp/20261214/jobs .claude/skills/autoexp/scripts/job run xerr_pb -- python3 autoexp/20261214/x_err/read_hets.py $D/pacbio --bam /big8_disk/yungjen114/data/HG008/PacBio/HG008.bam --n 1000 --jobs 8
AUTOEXP_JOBS=autoexp/20261214/jobs .claude/skills/autoexp/scripts/job run xerr_an_ont -- sh -c "python3 autoexp/20261214/x_err/analyze.py $D/ont.reads.tsv.gz > $D/ont.analysis.txt"
AUTOEXP_JOBS=autoexp/20261214/jobs .claude/skills/autoexp/scripts/job run xerr_an_pb -- sh -c "python3 autoexp/20261214/x_err/analyze.py $D/pacbio.reads.tsv.gz > $D/pacbio.analysis.txt"
python3 autoexp/20261214/x_err/mixture.py $D/ont.reads.tsv.gz > autoexp/20261214/x_err/ont_mixture.tsv
```

- 抽取各約 1 分鐘。分析 ONT 約 17 分鐘、PacBio 約 37 分鐘，因為是單執行緒 Python。

### 檔案

- 腳本：
  - `/bip8_disk/boyu114/main_work/autoexp/20261214/x_err/read_hets.py`（新寫的抽取腳本，沿用 build_input.py 的路徑和函式，舊腳本沒動）
  - `/bip8_disk/boyu114/main_work/autoexp/20261214/x_err/analyze.py`
  - `/bip8_disk/boyu114/main_work/autoexp/20261214/x_err/mixture.py`
- 摘要表：
  - `/bip8_disk/boyu114/main_work/autoexp/20261214/x_err/ont_analysis.txt`
  - `/bip8_disk/boyu114/main_work/autoexp/20261214/x_err/pacbio_analysis.txt`
  - `/bip8_disk/boyu114/main_work/autoexp/20261214/x_err/ont_mixture.tsv`
  - `/bip8_disk/boyu114/main_work/autoexp/20261214/x_err/pacbio_mixture.tsv`（PacBio 的 read 全都落在平均 BQ ≥25，這個表沒有資訊）
- 資料（每條 read 一列）：
  - `/bip8_disk/boyu114/autoexp_20261214_data/x_err/ont.reads.tsv.gz`
  - `/bip8_disk/boyu114/autoexp_20261214_data/x_err/pacbio.reads.tsv.gz`
- 剩下沒刪的試跑檔：`/bip8_disk/boyu114/autoexp_20261214_data/x_err/test.reads.tsv.gz`（4 個窗口），以及 scratchpad 的 `/tmp/claude-1024/s/499994101391/scratchpad/sub.gz` 和 `/tmp/claude-1024/s/499994101391/scratchpad/sub.out`。

### 限制

- read 的 HP 是用同一批位點多數決定出來的，錯很多的 read 比較容易被排除（判不出 HP），所以壞 read 的影響可能還被低估。
- HP 切換只檢查單一切點。不共用切點的切換 read 沒有查是否帶 SA tag（是否為嵌合 read）。
