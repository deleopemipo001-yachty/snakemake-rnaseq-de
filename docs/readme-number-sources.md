# README number sources

Every number reported in `README.md`, with the file it comes from.

| Number(s) | README location | Source file(s) |
| --- | --- | --- |
| 19,257 genes tested; 3,906 DEGs; 1,590 up; 2,316 down; min count 10; min samples 6; padj < 0.05; \|log2FC\| ≥ 1 | Summary; Differential expression summary; volcano caption | `results/deseq2/summary.tsv` |
| PC1 56.3% | PCA caption | `docs/images/pca.png` (axis label) |
| 41 genes, p = 9.0 × 10⁻¹⁴ (KEGG cell cycle) | KEGG up caption | `results/enrichment/kegg_up.tsv` |
| 106 genes, p = 9.3 × 10⁻⁴³ (Hallmark E2F targets) | Hallmark up caption | `results/enrichment/hallmark_up.tsv` |
| KLK6 +8.58 (7.1 × 10⁻²¹); TCN1 +7.26 (1.6 × 10⁻¹⁴); MS4A12 −8.05 (2.5 × 10⁻²⁶); B4GALNT2 −4.99 (3.7 × 10⁻⁵) | Biology check | `.test/results/validation/expected_de.tsv` |
| 12 samples; 12,407 genes; 927 DEGs; 440 up; 487 down; 0 disagreeing calls; max \|ΔlogFC\| 6.7 × 10⁻¹⁵ | Reproduction table | `results/preprint_comparison/reproduction_check.tsv` |
| 896/927 = 96.7% | Summary; Venn caption; comparison table | `results/preprint_comparison/summary.tsv` (row `all_union`) |
| 896/899 = 99.7%; 11,882 shared genes | Venn caption; comparison table | `results/preprint_comparison/summary.tsv` (row `preprint_filtered_universe`) |
| Direction agreement 100%; Pearson 0.949; Spearman 0.973 | LFC caption; Validation | `results/preprint_comparison/summary.tsv` |
| 20 of 22 published pathways | Validation | `results/preprint_comparison/pathway_agreement.tsv` |
| 122 genes absent from Ensembl 116; 403 removed by count filter | Limitation 3 | `results/preprint_comparison/unmatched_breakdown.tsv` |
| 78,941 genes; max difference 0; 37,015,767 (RC3_N); 35,177,304 (RC3_T) | Summary; Cloud = laptop | `docs/cloud_validation/RC3_N_compare.tsv`; `docs/cloud_validation/RC3_T_compare.tsv` |
| Laptop medians: 19.7, 9.1, 26.6, 132.4, 44.0 min | Runtimes table | `docs/runtimes_laptop.tsv` (median across 12 samples; `prefetch_sra` across 11 logged samples) |
| Cloud medians: 2.0, 7.0, 7.0, 41.6, 1.3 min | Runtimes table | `docs/runtimes_cloud.tsv` (median across RC3_N and RC3_T) |
| ~2.5–3 h laptop vs ~50 min cloud (trimming + alignment) | Limitation 6 | Sum of `fastp` + `align` medians above (159.0 and 48.6 min) |
| ~50 GB peak disk per sample | Runtimes | `docs/cloud_validation/RC3_N_disk.log` (PEAK 90.5 GB used minus ~40 GB system and image) |
| 2 cores / 4 threads, 16 GB (laptop); 4 vCPU, 16 GB (cloud) | Runtimes | Laptop hardware; `.github/workflows/cloud-run.yaml` runner probe |
| Conda ≥ 24.7.1; Snakemake 9.27.1 | Quickstart | `Dockerfile` |
| Chromosomes 11, 17, 19 | Limitation 5 | `.test/scripts/make_real_test_data.sh` |
| 6 of 20 pairs; remaining 14 | Limitations; Future work | GSE142279 series matrix; `config/samples.tsv` |
