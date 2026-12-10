# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、走哪一軌。
新機制試探：<個數、最近一個的時間>；試探時間 <…>；升級後時間 <…>

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料（逐筆、分類）：<類別：哪幾筆、為什麼卡>
- 中間量（便宜、可直接量）：<…>，目前值 <…>
- 對症但被擋住的做法：<需要什麼授權；準備到哪>

## 2026-12-10

### 14:05 開始
- 起點 tag `autoexp-start-20261210`（ffe09962），branch `autoexp/20261210`；截止 2026-12-11 13:00。負載約 31／112 核，記憶體可用 330 GB，/bip8_disk 剩 1.7 TB。
- 凍結 binary：`autoexp_20261210_data/bin/diplosim_base`（diplosim `site-overdispersion` 7011306＝main＋三個雜訊選項，預設關）、`haploclone_base`（haploclone_precluster 08a1628＝main a4fb55f＋研究旗標預設關；只跑不改）。

### 14:07 第一步：真實端萃取（兩個 subagent 平行）
- subagent bulk：5 株（HCC1395、HCC1937、HCC1954、H1437、H2009）逐位點 haplotag 真值 SNV → `autoexp_20261210_data/real/bulk/<株>.snv.tsv.gz`、germline normal 表、共現對；找出 HG008 既有 HP 表。腳本 `autoexp/20261210/bulk/`。
- subagent trees：TRACERx 421、Morita、Miles、TCGA、PCAWG（＋Williams、Kamizela 描述用）統一成 tumors／edges／clones 三張表 → `autoexp_20261210_data/real/trees/`；腳本 `autoexp/20261210/trees/`。
- 我同時寫模擬端：配對模擬產生器與 `eval_tree.py`。

### 14:45 真實樹表完成（subagent trees）
- `autoexp_20261210_data/real/trees/{tumors,edges,clones}.tsv`；腳本 `autoexp/20261210/trees/`（build.py、sanity.py、README 寫每個定義）。
- 通過篩選：TRACERx 401、TCGA 3,421、PCAWG consensus／CliPP 各 1,901、Morita 65、Miles 34（完美系統發生才有樹）；Williams、Kamizela 只描述。
- 三個已知數字重現：TCGA N＝3 直線 122／1,125；TRACERx N＝3 直線 5／18；TRACERx 5 clone 深度 22／7／1。
- **直線比例差很大（N＝3／4／5）**：TRACERx 0.28／0.13／0.03、TCGA 0.11／0.01／0.01、Morita 0.95／0.59／0.46。單細胞（Morita）幾乎全直線，bulk 幾乎全分支 → 先記成意外候選，等基線出來看 diplosim 落在哪。
- 注意：Morita 的 clone＝一個 driver 基因、Miles＝panel 突變組合，N 受 panel 大小限制，和 bulk 的 N 不同義。
- subagent 留下 `autoexp_20261210_data/real/trees/work/`（兩個小 R 匯出檔，刪除被擋），收尾時列給使用者。
- 評估腳本 `tree_eval/eval_tree.py` 寫好；模擬每個真實腫瘤配 5 棵（輸入 N＋0、1、2、3、5），選觀測後 N 等於真實 N 的最小偏移。基線 3 個 seed：`job run base_s{1,2,3} -- python3 autoexp/20261210/tree_eval/sim_trees.py $D/real/trees/tumors.tsv $D/sim/base_s$s --bin $D/bin/diplosim_base --seed $s --jobs 12 --datasets TRACERx421,Morita2020_AML,Miles2020_myeloid,TCGA_Raynaud2018,PCAWG_CliPP`（D＝/bip8_disk/boyu114/autoexp_20261210_data）。
