（子代理原文摘要位置：diplosim branch `sitedisp-20261214` 0368d4b，binary /bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_sd md5 ba24cd0c；主代理記錄）
- `--site-error-disp R`：每個 SNV 位點錯誤倍數 m ~ Gamma(1/R, R)，套用在該位點所有 read 的 alt→ref／ref→alt（上限 0.5），stream 18。
- `--depth-disp V`＋`--depth-block B`（50 kb）：read 起點速率乘上分段 Gamma(1/V, V)，兩 HP 共用，stream 19。只在完整模式。關閉時逐位元等於 badreads-20261214；54 個測試全過。
- 校準（HG008 ONT，50 seed 平均）：R = 6、V = 0.2 → truncal 自己 HP 的 VAF 分散度 2.77（真實 2.75）、深度 變異數／平均 4.04（真實 4.0）。只開 V：VAF 分散度 1.01。
- 限制：上限 0.5 讓 truncal VAF 0.972 → 0.978；m 不分 read 品質；深度因子無 GC／mappability 結構；SV 不受影響；PacBio 12.3 倍未校準；只用 HG008 ONT 校準 → 預設關。
- 暫存（刪除被擋）：/bip8_disk/boyu114/autoexp_20261214_data/sd_tmp/；worktree /bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_sd。
