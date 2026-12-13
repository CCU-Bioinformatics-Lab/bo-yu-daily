# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、多樣性（群數、最大一群佔比、禁用清單）、走哪一軌。
新機制試探：<個數、最近一個的時間>；試探時間 <…>；升級後時間 <…>

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料（20261212b，調參組 50 棵基線 25 全對）：分群 13 棵（親子 CCF 太近被併，例 0.89／0.82）；排樹 12 棵（10 棵兄弟被排成父子：兄弟間沒有配對 read，直線／分支似然各半，haploclone 打平偏直線）。
- 競爭假設：(H1) 排樹缺的是「兄弟細胞不重疊」的直接證據 → 甲基化子樹混合、SV–SNV、長 read 多 SNV 連結能補；(H2) 排樹打平是先驗問題（偏直線），新資訊也只在少數樹有量 → 增益受限於有資訊的樹數；(H3) 分群失敗只有每個 SNV 的新標記能救（甲基化平移、SV 錨點），CCF 只差 0.07 時任何群層級訊號都不夠。
- 中間量：每棵失敗樹「有直接連結證據的 clone 對數」（兄弟對有幾條連結 read／甲基化 SE 對平移比）；真值分群下的樹形後驗比。
- 對症但被擋住的做法：無（haploclone／diplosim 新 branch 已授權）。

## 2026-12-13

### 19:26 開始
- 起點 tag `autoexp-start-20261213b`（0d4075d9，投影片先 commit），branch `autoexp/20261213b`；負載約 8、112 核、/bip8_disk 1.6 TB 空。
- bin：diplosim main d3e4d2c、haploclone main 4f85f67（8 chains），在 `/bip8_disk/boyu114/autoexp_20261213b_data/bin/`。
- 開場 EDA：`eda/reads_multi.py`（重跑：`python3 eda/reads_multi.py <bam> <label> eda/multi_<label>`），HG008 ONT／ONT-UL／PacBio → `eda/multi_*.txt`。
- 主流做法：`iid/REPORT.md`（5／5 甲基化子樹混合）。
- job：`base_noise` = `bash autoexp/20261213b/base/run.sh`（基線 seed 1／4／5 量雜訊 R）。
