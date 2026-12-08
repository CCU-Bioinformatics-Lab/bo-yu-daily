# S24 Bertrums 等 2024：兒童治療相關骨髓腫瘤（t-MN）單細胞 WGS 譜系樹（Nat Commun）

**結論：** 兒童 t-MN 病人，PTA 單細胞＋單細胞衍生 HSPC clone，short read WGS，配對 bulk。TP53 正常的病人（4 位）：樹是「長 clonal 分支＋短 subclonal 分支」，克隆在 platinum 治療結束**之後**才擴張。TP53 缺失的 Li-Fraumeni 病人：clonal 突變較少，subclonal 分支有「數百個」突變，治療**期間**就分支擴張。〔論文全文〕
**對本題：** 同一種腫瘤，擴張開始的時間與速度改變 trunk 和分支的相對長度：擴張晚又快 → trunk 長、分支短；擴張早 → trunk 短、分支長、分支點多〔論文描述＋推論〕。
讀取層級：全文（Europe PMC fullTextXML）。樹圖、Supplementary Data 沒看；沒有數字表。

## 逐字引句（位置）

- 定義（Results, retrospective lineage tracing 段）："Clonal mutations were shared between all the t-MN blasts and accumulated before expansion of the initial leukemic cell, subclonal mutations were shared between a subset of single t-MN blasts and accumulated during expansion of the leukemic clone, and private mutations were unique to single blasts"
- TP53 正常（同節）："all three patients showed long clonal branches and short subclonal branches"；UPN008：「only few platinum-related subclonal mutations (17), and no platinum-related private mutations」
- 未取樣克隆（同段）："a KRAS pG12V mutation was present in the bulk t-MN at high VAF, that was not present in the tree, indicating that a t-MN clone went unsampled"
- TP53 缺失（"The role of TP53" 節）："In the phylogeny of patient IBFM22 ..., fewer clonal mutations were present. ... In contrast to the TP53+/+ t-MN cases, the subclonal branches contained hundreds of mutations. Furthermore, we could observe two branching points that occurred during platinum exposure"
- bulk 對照（Methods）："Mutations from clonal branches were all found in the bulk t-MN and had a VAF distribution around 0.5 ... The majority of the mutations in subclonal branches were found at the bulk t-MN, but at a lower VAF ... Most private t-MN mutations were not found in the bulk t-MN blasts"

## 能支持什麼

- 單細胞真值中，trunk 長短由「擴張何時開始」決定；TP53 狀態與治療時間改變這個時間點〔論文〕。
- bulk 看得到 trunk 與多數 subclonal，看不到 private（和 S23 相同方向）〔論文〕。
- 單細胞樹可能漏掉 bulk 裡的高 VAF 克隆（取樣細胞少）〔論文〕。

## 不能支持什麼

- 每位病人只有 3–12 顆細胞／clone；沒有 truncal 比例數字或 clone 數。
- 兒童、治療相關、血液腫瘤；short read。

## 每腫瘤 truncal 比例與 clone 數是否可取得

- 文中沒有。Supplementary Data 2、3（細胞清單）與樹圖可能可推，未做。

## 可再分析的資料

- 原始 WGS：EGA EGAS00001005141（受控）。補充檔未下載。
