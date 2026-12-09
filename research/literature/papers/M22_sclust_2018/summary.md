# M22 Sclust（Cun, Yang, Achter, Lang, Peifer；Nature Protocols 2018）

閱讀日：2026-12-09。**只讀摘要**（付費論文，不在 PMC）。標記：〔論文〕＝摘要明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（摘要在 L.9）。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組關注有拷貝數時的 CCF、multiplicity、突變流失（對應問題 2）。

## 一句話

- 真值來源：摘要只說「先前以模擬與其他方法比較」，本文是操作手冊 [L.9]。輸入：腫瘤／正常定序資料的點突變與拷貝數（細節未讀）。單樣本：〔推論〕是單樣本流程（摘要沒提多樣本）。程式：摘要未給網址；`gh search` 沒找到官方 repo。
- 核心：一套「先做拷貝數分析與 purity 估計，再用點突變分群推 subclone」的流程；作者強調正確的 CN 與 purity 是可靠分群的前提 [L.9]。

## 方法與結果〔論文〕

- 拷貝數分析＋突變分群兩步，CN 分析與分群合計 < 10 分鐘 [L.9]。
- 先前研究（非本文）顯示 CN 狀態與 subclone 判定準確 [L.9]。
- 定位為非生物資訊專家也能操作的 Linux 命令列流程 [L.9]。

## 別篇對它的描述

- DeCiFer（M19）把 Cun et al. 2018 列為「constant mutation multiplicity」方法，且是逐個 SNV 各自算 CCF 的那類 [M19 L.16]——即同一 SNV 在所有帶突變的細胞中 multiplicity 相同，subclonal CN 下會失準。〔論文，M19〕

## 限制

- 〔推論〕沒讀全文，無法確認：subclonal CN 的處理方式、分群模型、群數選擇、是否處理突變流失、模擬設定。
- 〔推論〕依 M19 的歸類，它沒有解決問題 2 的機制；價值主要在當作「常見做法」的對照。

## 對本研究的意義〔推論〕

- **問題 2**：代表「先定 CN／purity、再對每個 SNV 套固定 m 公式算 CCF、再分群」的主流做法。haploclone 的多切若來自同一假設，換成 M19／M20 的作法才有效；Sclust 本身不提供解法。
- **問題 3**：摘要強調 CN 與 purity 品質決定分群成敗，和 CNAqc（M23）一起提醒：真實資料先檢查 CN 輸入。

## autoexp 可能方向

1. **（問題 2）量化「固定 m 假設」造成多少多切。** 做法：在含 subclonal CNA 的 diplosim 模擬上，用 constant multiplicity 公式算 CCF 後分群，對照 haploclone 現行做法與真值 m 的 oracle，三者比多切群數。需要：diplosim 真值 m、haploclone 分群；不需 Sclust 程式。第一步：只跑 5 棵含 subclonal CNA 的樹。

## 相關

- [M19](../M19_decifer_2021/summary.md) DeCiFer：把本文歸為 constant multiplicity 方法。
- [M23](../M23_cnaqc_2024/summary.md) CNAqc：檢查 CN／purity 輸入的品質。
- [T24](../T24_tarabichi_practical_guide_2021/summary.md)：subclonal reconstruction 實務指南（單樣本低估 subclone）。
- [T23](../T23_liu_pipeline_variability_2020/summary.md)：pipeline 差異改變 clone 數。
