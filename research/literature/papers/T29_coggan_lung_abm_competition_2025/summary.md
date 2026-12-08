# T29 Coggan, McGranahan et al. 2025 bioRxiv 預印本：肺癌 3D agent-based 模擬與細胞競爭

**結論：** 模擬中，truncal 突變數取決於競爭模型與選擇強度。只有「爭奪既有空間」的模型（Model 3）會反覆 sweep，truncal 數隨選擇強度幾乎線性增加；沒有競爭的模型 truncal 突變幾乎是 0。作者也說：真實腫瘤的 truncal 數含轉化前突變，不能和模擬直接比。這篇沒有報告 truncal 數和 subclone 數的關係。〔論文全文，預印本〕

- 真值來源：模擬（3D spatial ABM，多區域取樣，對照 TRACERx）；不是讀長層級模擬；生成程式公開狀況本次未查。
- 段落位置：fulltext.md 以空行分段（從 bioRxiv HTML 的 <p> 抽出），從 0 起算。

## 和問題相關的內容

1. 第 17 段：「Higher selection should drive more and later clonal sweeps, such that the MRCA has more mutations relative to the founding cell; thus Ntruncal should increase with s.」
2. 第 33 段：Model 1（無競爭）：truncal 數「fewer than 10 in all cases and no higher than 1 when more samples are taken」，「no clonal sweeps occur after tumour initiation.」
3. 第 37 段：Model 2：10–20 個 truncal 突變，只有很早出現的支系能成為 MRCA。
4. 第 39 段：Model 3：「can produce repeated clonal sweeps. The average number of truncal mutations … increases almost linearly with selection after s = 0.02」。
5. 第 32、79 段：「truncal mutations in real tumours may have occurred pre-transformation」，所以排除 truncal 後才和 TRACERx 比。

## 能支持什麼

- 成因候選「轉化後 sweep → truncal 比例變高」需要特定的競爭假設；沒有競爭時，轉化後幾乎不產生 truncal 突變，truncal 突變主要來自轉化前。〔論文全文；對 diplosim 的意涵是〔推論〕〕

## 不能支持什麼

- 沒有 clone 數 vs truncal 比例。預印本，未經同儕審查。
