# read 共現：真實 HG008 read 和 diplosim 模擬並排看（2026-11-17）

**狀態：** 完成。使用者 2026-11-17：「畫一張 igv 圖表示，說不定你模擬的非常不好」。只畫圖檢查，不改模擬器。標記：〔實測〕〔程式〕〔推論〕。

![真實 vs 模擬](igv_real_vs_sim.png)

## 1. 資料

- **真實：** HG008 ONT（`/big8_disk/yungjen114/data/HG008/ONT/HG008.bam`，MAPQ ≥ 20，不含 secondary／supplementary）。SNV 對 chr3:99,466,040 C>T（truncal，CCF 1.0）× chr3:99,470,704 A>C（L111，CCF 0.93），相距 4.7 kb，11-13 的 HP 判定兩個都在 HP1（`../2026-11-15_hg008_snv_pairs/pairs.tsv`）。`fetch_real.py` → `real_reads.tsv`。
- **模擬：** diplosim 3 群第 3 棵樹（`/bip8_disk/boyu114/clone3_group_2026-11-17/d5.3`，seed 3；一條線 1.00 → 0.54 → 0.36，purity 0.9）。SNV 對 m982（0.54 群）× m908（0.36 群），HP2，相距 10.1 kb，pattern 11／10／01／00 ＝ 7／3／0／13。
- 圖：`plot_igv.py` → `igv_real_vs_sim.png`。

## 2. 看到什麼〔實測〕

| | 真實（62 條 read） | 模擬 |
|---|---|---|
| 兩個都 alt | 15 | 7 |
| 只有上層 alt | 2 | 3 |
| 只有下層 alt | 0 | 0 |
| 兩個都 ref | 24（BAM 沒有 HP tag；多半是另一條 HP 的 read〔推論〕） | 13（只有同一條 HP） |
| 只蓋到一個 SNV | 16 | 不產生 |
| 位點上是缺失或別的鹼基 | 5 片段裡有（8%） | 不產生 |

- **核心規則對：** 兩邊都是「有 11、有 10、沒有 01」，上下關係的 pattern 一樣。
- **模擬沒有 read：** diplosim 只輸出 4 種 pattern 的計數〔程式〕`diplosim/src/pairs.rs`。圖右 read 的長度（一律 33 kb）和左右位置是畫圖時放的。
- **單點計數和共現不一致：** 0.36 群那個 SNV，單點計數 HP2 38 條 read 裡 5 條 alt（13%），跨兩點的 23 條裡 7 條 alt（30%）。兩者是分開隨機產生的（DECISIONS 2026-11-15 已記「各抽一次」）。真實資料裡，跨兩點的 read 就是單點 read 的一部分。
- **模擬只有同一條 HP 的 read：** 真實資料要先替每條 read 判 HP；判錯或判不出時，另一條 HP 的 read 會混進來。
- **沒有定序錯誤：** 真實有 8% 的 read 在位點上是缺失或別的鹼基，ONT 在這種位點常見〔推論〕。

## 3. 對結論的影響〔推論〕

- 模擬的機制方向正確，但比真實樂觀，原因有三：(1) 共現的 read 是額外加的資料，等於同一批分子算了兩次，haploclone 拿到的資訊比真實多；(2) read 的 HP 完全已知；(3) 沒有缺失與錯誤。
- 所以模擬裡「共現有幫助」的結果，搬到 HG008 時會打折。要更接近真實，候選改法是讓 diplosim 真的產生 read（位置、長度、HP、錯誤），單點計數和共現都從同一批 read 算出來。這是設計選擇，帶週會。

## 4. 限制

- 真實和模擬各只看一對 SNV。
- 真實這對的 HP 是 11-13 用 germline 標的，BAM 本身沒有 HP tag，所以「兩個都 ref 多半是另一條 HP」是推論。
