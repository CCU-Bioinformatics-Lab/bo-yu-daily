# 真實 ONT 細胞株：多少 SNV 有 long read 跨過的配對、而且合法（2026-12-12）

**問題（使用者 2026-12-12）：** 在整個 SNV 資料裡，真的有 long read 同時穿過兩個位點、而且樣式合法（符合樹）的 SNV 佔多少？是全基因組嗎？拷貝數正常還是異常的區域？

**資料（〔再分析〕，不重抓）：**
- SNV：CASTLE orthogonal-tools benchmark 真值 SNV，限 benchmark 高信心 BED、chr1–22（BED 沒有 chrX）；每 SNV 表 `/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/<LINE>.snv.tsv.gz`。**不是全基因組。**
- 配對：autoexp 20261211b explore_1 從腫瘤 ONT CRAM 抽的同讀數配對（MAPQ ≥ 20、BQ ≥ 10、距離 ≤ 30 kb，依 read 名稱去重），`/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/pairs/<LINE>.pairs.tsv.gz`。
- 拷貝數：CASTLE Wakhan rank 1 解（H2009 2.39、H1437 2.87、HCC1954 4.59、HCC1937 4.29），只用 major/minor，不分 HP。

**定義：**
- 有配對：至少一組配對有 ≥ 8 條 read 跨過兩個 SNV。
- 合法：不是 11、10、01 同時各 ≥ 2 條（四配子檢定）。
- 合法且有 10／01：10 或 01 至少 2 條 read（兩個 SNV 不是一起出現）。

## 結果

全部（`overall.tsv`）：

| 細胞株 | SNV 總數 | 有配對 | 合法 | 合法且有 10／01 |
|---|---|---|---|---|
| H2009 | 137,324 | 92.9% | 92.8% | 81.4% |
| H1437 | 76,922 | 83.5% | 83.4% | 63.1% |
| HCC1954 | 20,665 | 43.1% | 43.1% | 34.5% |
| HCC1937 | 15,843 | 33.2% | 33.1% | 28.1% |

依拷貝數狀態（`by_cn.tsv`）：H2009 1+1 94.1% vs 其他 92.3%；H1437 99.2% vs 77.2%；HCC1954、HCC1937 幾乎全在拷貝數改變區（WGD），33–44%。

## 能說明／不能說明
- **能：** 有配對的 SNV 幾乎都合法（違反樹 < 0.1% 的 SNV）。覆蓋率主要看突變密度（H2009 約 47／Mb、H1437 26、HCC1954 7），不是拷貝數正常或異常。
- **不能：** 最後一欄是上限：ONT 每條 read 每個 SNV 約 0.6–0.9% 把 alt 讀成 ref，深度高時 2 條假的 10 很容易出現（explore_1：單拷貝區 3–15% 的假祖先關係）；多拷貝區的 10 也可能是同一 clone 不同拷貝。細胞株幾乎全是主幹突變；HCC1937 CRAM 有重複 read（配對已依 read 名稱去重，SNV 表未去重）。
- 和模擬對照：autoexp 20261212 的模擬（5 SNV／Mb、20 kb read）被併 clone 對只有 44% 有分離讀數，接近 HCC1954、HCC1937 的稀疏程度。

## 重跑
```
python3 lab_report/cooccurrence/2026-12-12_real_ont_pair_coverage/pairs_overall.py > overall.tsv
python3 lab_report/cooccurrence/2026-12-12_real_ont_pair_coverage/pairs_by_cn.py > by_cn.tsv
```
