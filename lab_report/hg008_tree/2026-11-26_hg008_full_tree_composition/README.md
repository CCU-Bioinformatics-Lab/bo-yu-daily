# HG008 完整 8 株樹的 SNV 組成，不限 1+1（2026-11-26）

**結論：** 不限拷貝數時，truncal 占 8 株全部 SNV 的 62–66%，不是 98%。只看單細胞驗證過的主線 4 層，truncal 占 93.5%。11-23 的 97.7% 另外排除了非 1+1 區，而且分母只算 bulk 測到、落在主線上的 SNV。〔實測〕

- 問題：「約 98% truncal」是不是被 1+1 和「只算主線」限制出來的？用最完整的 8 株樹重算（使用者 2026-11-26）。
- 真值來源：沒有真值，是 8 株細胞株的量測。讀長：PacBio Revio（long read）。輸入：11-07 參考樹的 `snv_classes_vaf0.25_qual20.tsv`（NIST 8 株 DeepSomatic PASS，VAF ≥ 0.25、QUAL ≥ 20）。生成方法：`tools/hg008_full_tree_composition.py`。
- 用到的會議：2026-11-25（第 2 項：觀察值 ≠ 完整演化歷程，Q2）。

## 方法

- 去掉 low_qual（QUAL < 20，和參考樹相同），**不做拷貝數篩選**，共 12,580 個 SNV。
- 兩種放法：
  - exact：「誰有」的組合剛好等於樹上一個分支，才放上去；其他記為 off_tree。
  - dollo：放到「包含所有帶者的最小分支」，缺的株當成丟失（例如 LOH）。

## 結果〔實測〕`tables/composition_vaf0.25_qual20.tsv`

| 節點 | exact | dollo |
|---|---:|---:|
| truncal（8 株） | 7,784 | 8,297 |
| L111（除了 3 號株） | 393 | 419 |
| L6（除了 3、7 號株） | 19 | 31 |
| L48（4、5、6、8 號株） | 19 | 22 |
| L16（4、6 號株） | 129 | 129 |
| {1、2 號株} | 58 | 58 |
| {5、8 號株} | 31 | 31 |
| private（8 株合計） | 3,593 | 3,593 |
| off_tree | 554 | 0 |

| 分母 | exact | dollo |
|---|---:|---:|
| truncal ／全部 SNV | 61.9% | 66.0% |
| truncal ／主線 4 層（truncal、L111、L48、L16） | 93.5% | 93.6% |
| 對照：11-23 嚴格 1+1 bulk、只算主線 | 97.7%（3,302／3,381） | — |

- private 每株 225–792 個，3 號株最多（792）、7 號株次多（620）。
- 這裡的分支數是全部 SNV；11-07 參考樹寫的 127、31、14、68、17 只算拷貝數乾淨的 SNV。

## 能說明什麼、不能說明什麼

- 能：98% 有很大一部分來自分母的選法（1+1、只算主線、只算 bulk 測得到的）。完整 8 株樹裡，三分之一以上的 SNV 在分支或 private 上。
- 不能：
  - private SNV 多數記錄的是各株被挑出前的譜系，在 bulk 裡頻率很低，所以「bulk 看得到的 truncal 比例」本來就會比這裡高〔推論〕，見 `research/hg008_evolution_knowledge_2026-11-26.md` 第 4 節。
  - dollo 把所有缺席都當丟失，會高估 truncal；exact 把丟失的 truncal 當 off_tree，會低估。真值在兩者之間〔推論〕。
  - 8 株只是 8 顆細胞的譜系，不是腫瘤的完整克隆結構。

## 重跑

```bash
python3 tools/hg008_full_tree_composition.py \
  lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_classes_vaf0.25_qual20.tsv \
  lab_report/hg008_tree/2026-11-26_hg008_full_tree_composition/tables/composition_vaf0.25_qual20.tsv
```
