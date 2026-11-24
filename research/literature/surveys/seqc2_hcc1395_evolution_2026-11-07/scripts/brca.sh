V=/big8_disk/boyu114/benchmark_data/SEQC2/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz
bcftools query -r chr13:32315000-32400000 -f '%CHROM %POS %REF %ALT %FILTER %INFO/TVAF %INFO/NVAF\n' $V
echo TP53; bcftools query -r chr17:7668000-7688000 -f '%CHROM %POS %REF %ALT %FILTER %INFO/TVAF %INFO/NVAF\n' $V
