# 現況（2026-12-09 04:22，已收尾）

- 重建：haploclone 預先分群改成 bootstrap 選群＋正確 EM＋看拷貝數＋外部 ρ＋群層級共現（Rust branch `precluster-pairs`）。5 clone 群對關係錯誤 36 → 15 對；有 CNA 時 3 clone 0–1 → 15–17／20；比 SNV 層級 HP 全程取樣快 100 倍以上且找回的 clone 一樣多。
- 弱點：拷貝數輸入錯（subclonal CNA）時多切；對 m 取邊際的原型能救回一部分（3 clone 9 → 15／20），5 clone 仍少切。
- 模擬：diplosim 加回 read 共現、新增 cis 聚集（預設關）；原本的 CCF 間距、主幹 CCF、樹形不用改。
- 真實資料：HG008／HCC1395 需要外部 ρ；HG008 兩個 p23 subclone 的關係證據不足。
- 需要你決定：見 REVIEW.md「需要使用者決定的事」（7 項，含 git 裡 175 MB 暫存檔、記憶更新）。
