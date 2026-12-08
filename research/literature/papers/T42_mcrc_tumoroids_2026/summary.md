# T42 Lee 等 2026：轉移性大腸癌單細胞衍生 tumoroid（Nat Commun）

**結論：** 6 位病人、58 個單細胞衍生 tumoroid＋18 個 bulk，short read WGS。作者報告：平均每個檢體 56.0% 的 base substitution 在 trunk（全部檢體共有）。前一份調查寫的「224 (20%) truncal」是 **L1 反轉位事件**，不是 SNV。〔論文全文〕〔補充檔 41467_2026_74384_MOESM5_ESM.xlsx，編號對應哪個 Supplementary Data 未確認〕

## 逐字引句

- SNV（Results 第一節）："On average, 56.0% of somatic base substitutions detected in a specimen were shared across all tumor samples in a patient (located in the trunk of the phylogenies), likely representing early-stage acquisitions in the mutational history. The remaining 44.0% of base substitutions were classified as late-stage mutations"
- L1（Results, L1 節）："Of all detected events, 224 (20%) were truncal events in the phylogenies, acquired before the diversification of the tumoroid clones."
- 樹形（Results）："one daughter lineage consistently produced more tumoroids than the other, with the repeated emergence of 'dominant subclones', resulting in an asymmetric tree topology"
- 限制（Discussion）："clones completely eradicated by anticancer therapy ..."（被治療清除的克隆看不到）

## 再分析（本檔自己算，不是作者結論）

來源：MOESM5 工作表 SNV（Trunk／Shared／Private 每檢體計數）。trunk 比例 = Trunk ÷ (Trunk+Shared+Private)。76 個檢體平均 0.560，和作者 56.0% 一致。

| 病人 | tumoroid 數 | tumoroid trunk 比例平均（範圍） | trunk SNV 數 |
|---|---|---|---|
| MC01 | 6 | 0.709（0.704–0.715） | 15,311 |
| MC02 | 6 | 0.001（3 個獨立原發，trunk 只有 4 個 SNV） | 4 |
| MC03 | 12 | 0.614（0.551–0.665） | 6,031 |
| MC04 | 20 | 0.714（0.579–0.847） | 5,768 |
| MC05 | 7 | 0.647（0.628–0.655） | 6,634 |
| MC06 | 8 | 0.337（0.275–0.376） | 6,153 |

- 〔推論〕5 位可比病人中，tumoroid 數（6–20）和 trunk 比例沒有明顯關係；n=5、tumoroid 數是取樣選擇，不能下結論。
- 〔推論〕MC06 比例低，可能和化療突變（SBSchemo）加在分支上有關；作者報告化療突變負擔和化療時間正相關。

## 能支持什麼

- 單細胞衍生、逐病人的 trunk 比例（每顆細胞的觀點），人類實體腫瘤，約 0.6–0.7（排除 MC02、MC06）。和 HG008 全樹 62–66%、B2905 62% 同一量級〔推論〕。

## 不能支持什麼

- 轉移、治療後腫瘤；trunk 定義為「該病人全部檢體共有」，含原發與轉移，和單一 bulk 的 truncal 不同。
- short read；不是 long read。clone 數取決於取了幾個 tumoroid。
