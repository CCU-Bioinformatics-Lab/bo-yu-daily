# T41 Lee-Six、Treger 等 2025：低突變 Wilms 腫瘤的高解析克隆結構（Nat Commun）

**結論（單細胞衍生 organoid＋顯微切割，short read WGS）：** 低突變的嬰兒 Wilms 腫瘤 trunk 極短（9–26 個共有突變），後面接很長的 private 分支（梳狀樹，很多分支）。突變較多的 Wilms 腫瘤與成人大腸癌則是 trunk 長、有大亞株。作者的解釋：一個 driver 就足以起始、之後沒有 sweep → 短 trunk＋多分支；需要多個 driver、每個帶一次 sweep → trunk 變長。〔論文全文〕

## 逐字引句

- 樹形（Results, "Clonal architecture of hypomutated tumours"）："Hypomutated tumours were characterised by an extremely short trunk of 9–26 shared mutations, followed by private branches hundreds of mutations long (Fig. 2b–d) ... More highly mutated Wilms tumours had far longer trunks and large subclones (Fig. 2e, f), which can be detected by bulk sequencing."
- 機制（同節）："A cancer that evolves following a classical model of iterative driver mutations and clonal sweeps throughout its life is expected to have a long trunk of clonal mutations, as well as some large subclones, one of which may, if sampled later, have completed a clonal sweep and become truncal (Supplementary Fig. 7)."
- 模型（"Driver mutations of infant Wilms tumours" 末段）："If ... a single particular driver mutation in an early embryonic cell suffices to seed a tumour, with no need for further selective sweeps in a growing organ, a tumour with a comb-like phylogeny will emerge. The short trunk will result in a low mutation burden from bulk sequencing. If, however, multiple driver mutations are required to transform an older cell, each engendering a clonal sweep and so lengthening the tumour trunk, the bulk-derived burden will be inflated"
- 方法："each tree was built using 20–30 biopsies of ~100 cells, isolated by laser capture microdissection ... mutations that are subclonal within a microbiopsy may go undetected"

## 能支持什麼

- 真值層級（單細胞衍生）證據：trunk 長短和「sweep 次數／driver 數」相關，和樹形（梳狀 vs 有大亞株）一起變〔論文〕。
- 機制：trunk 長度 = MRCA 出現前累積的突變；MRCA 越早（胚胎期）trunk 越短。

## 不能支持什麼

- 兒童腫瘤，樣本少（約 5 個 Wilms＋3 個 CRC 比較）；正文沒有逐腫瘤 truncal 比例與 clone 數的表格（在圖與 source data，本檔沒讀）。
- 「分支多」是細胞層級的分支，不等於 bulk 可分出的亞株群數。
- 作者的模型是解釋，不是統計檢定；相關，不是因果。
