# L02 Diaz 2026 J Transl Med：32 位 HGSOC 病人的原發＋復發腫瘤 WGS，5 個腫瘤加做 ultra-long ONT

**結論：** 作者報告「clone 數和 subclonal SV 百分比非常強相關」，方向和我們在 short read 看到的一致〔論文全文〕。但 clone 數與 clonal／subclonal 分類全部來自 Illumina 短讀（HATCHet＋DeCiFer＋ClonEvol；SV 用 SVclone），ONT 只用在 5 個腫瘤的 SV 驗證與 phasing〔論文全文〕。所以它**不是 long read 的 truncal 證據**，而且比的是 SV，不是 SNV。

## 逐字引句（〔論文全文〕）

- Results："We identified a cohort of 32 HGSOC patients for whom paired chemo-naive, chemoresistant tumors, and germline DNA were available"
- Methods（Clonality analysis）："To determine allele and clone specific copy number alterations along with clone proportions we utilized HATCHet ... DeCifER determined the clone that each variant belonged to and the descendant cell fraction (DCF) of each variant. Per DeCiFer's documentation, only mutations that appeared in both the primary and recurrent tumor were considered for clonal evolution."
- Methods："Resolving the clonal structure was not possible for 6/33 samples, which may be due in part to single site sampling."
- Methods（SV clonality）："Variants assigned to clone 1 were determined to be clonal while variants below a VAF of 80% or assigned to any other clones were designated as subclonal."
- Results："Tumors showed a very strong correlation between clone count and subclonal SV percentage, which likely drove the high subclonal percentages seen in HRP tumors (See Supplementary Fig. 7 C, E ...)."
- Results："there was weak correlation between clonal composition defined by SNV and SV, mostly driven by tumors with one clone ( R = 0.31, p = 0.012 ...)."
- Results："Five tumors were selected, based on available tissue, to perform high molecular weight DNA extraction and ultra-long ONT sequencing."

## 能支持什麼、不能支持什麼

- **能：** 另一個癌別（卵巢癌，原發＋復發）也報告 clone 越多、subclonal 比例越高，只是對象是 SV〔論文〕。
- **不能：**
  - 不能當 long read 證據：分群全用短讀〔論文〕。
  - SNV 的 clone 數（ST.13）是每位病人跨原發／復發聯合分群，而且只收兩時間點都有的突變〔論文〕；ST.13 只給每個 cluster 的突變數，沒有 DCF，看不出哪個 cluster 是 truncal〔再分析：讀表頭〕。所以不能從 ST.13 算 SNV truncal 比例。
  - SV 的「clonal」定義是 clone 1，clone 數與 subclonal 比例來自同一次分群，相關有部分是算術必然〔推論〕。
  - 作者沒報相關係數的數值（正文只寫 "very strong correlation"），數值在 Supplementary Fig. 7，未讀〔論文〕。

## 可取得性

- Additional File 1（xlsx）公開可下載：ST.13 每 cluster 突變數（SNV：每病人；SV：每腫瘤）、ST.17 ONT 指標（9 個腫瘤送 ONT，4 個標 "not used, coverage too low"，剩 5 個，和正文一致）。原始 WGS／ONT 在 SRA PRJNA1214483（狀態未核對）。
