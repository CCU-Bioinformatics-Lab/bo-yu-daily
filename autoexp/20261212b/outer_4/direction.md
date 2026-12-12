# 子代理原文摘錄（外圈 4）
Bottom line: in error-free 1+1 data, phasing adds no Fisher information on CCF (haplotype-only Bin(20,c): 20/(c(1-c)); all reads Bin(40,c/2): 20/(c(1-c/2)) ≥); pairs are the only extra information.
1. Realistic read errors + haplotype filter (drop wrong-HP alt reads, reject SNVs with alt on both HPs) vs a simple VAF/strand filter control. Stop: within 3 exact trees /50.
2. Drop zero-alt SNVs and score against visible clones (≥ k called SNVs). Stop: < 5/50 five-clone trees relabelled.
3. Oracle bound (Bayes-optimal assignment accuracy and K-right chance at 40x); if the tool is within ~5%, stop the 1+1 VAF-only line.
If none move the numbers: error-free 1+1 single-sample is exhausted; the next gain needs noise, copy-number states or multiple samples.
