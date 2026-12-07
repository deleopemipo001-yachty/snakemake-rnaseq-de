# snakemake-rnaseq-de

**Reproducible, container-based RNA-seq differential expression from SRA to pathways**

[![CI](https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de/actions/workflows/main.yaml/badge.svg)](https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de/actions/workflows/main.yaml)
[![Container](https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de/actions/workflows/container.yaml/badge.svg)](https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de/actions/workflows/container.yaml)
[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/deleopemipo001-yachty/snakemake-rnaseq-de?quickstart=1)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24948921.svg)](https://doi.org/10.5281/zenodo.24948921)

**snakemake-rnaseq-de** is a reproducible Snakemake workflow that takes paired-end bulk RNA-seq data from raw SRA accessions to differential expression and pathway enrichment. It downloads and validates reads with the SRA Toolkit, trims them with fastp, aligns them to GRCh38 (Ensembl 116) with HISAT2, counts reads per gene with featureCounts, tests for differential expression with DESeq2 (paired design, apeglm shrinkage) and runs over-representation analysis against MSigDB KEGG and Hallmark gene sets, with quality control (QC) summarised in MultiQC. On six paired tumour/normal colorectal cancer samples from GEO series GSE142279 (RC1–RC6), it identified 3,906 differentially expressed genes (DEGs) and reproduced a published FPKM/limma analysis of the same samples, recovering 96.7% of its DEGs with 100% agreement in direction. Every step runs in pinned conda environments, packaged in a public container image tested under Docker and Apptainer, and continuous integration (CI) runs the full workflow on a real mini dataset with a built-in biology check on every change. Reprocessing one tumour/normal pair from raw data on a cloud runner gave gene counts identical to the local run for all 78,941 genes. The workflow runs on a 16 GB laptop, a cloud machine or an HPC cluster.

## Contents

- [Rule graph](#rule-graph)
- [Quickstart](#quickstart)
- [Data](#data)
- [Results on GSE142279 (RC1–RC6)](#results-on-gse142279-rc1rc6)
- [Validation](#validation)
- [Runtimes and resources](#runtimes-and-resources)
- [Design notes](#design-notes)
- [Limitations](#limitations)
- [Future work](#future-work)
- [Documentation](#documentation)
- [Citation](#citation)
- [License](#license)
- [Acknowledgements](#acknowledgements)

## Rule graph

<!-- source: `snakemake --rulegraph mermaid-js all preprint_comparison` -->

```mermaid
flowchart TB
    sensitivity_compare --> all
    deseq2 --> all
    pathway_enrichment --> all
    multiqc --> all
    counts_matrix --> all
    check_chrom_names --> all
    deseq2_sensitivity --> all
    featurecounts --> all
    de_figures --> all
    fastqc --> multiqc
    flagstat --> multiqc
    fastp --> multiqc
    multiqc_sample_name_map --> multiqc
    featurecounts --> multiqc
    align --> multiqc
    fasterq_dump --> fastqc
    validate_sra --> fasterq_dump
    prefetch_sra --> fasterq_dump
    prefetch_sra --> validate_sra
    fasterq_dump --> fastp
    fastp --> align
    download_hisat2_index --> align
    check_chrom_names --> align
    download_gtf --> check_chrom_names
    download_hisat2_index --> check_chrom_names
    align --> flagstat
    download_gtf --> featurecounts
    align --> featurecounts
    featurecounts --> counts_matrix
    counts_matrix --> deseq2
    gene_annotation --> deseq2
    download_gtf --> gene_annotation
    deseq2 --> de_figures
    deseq2 --> pathway_enrichment
    gene_annotation --> pathway_enrichment
    counts_matrix --> deseq2_sensitivity
    gene_annotation --> deseq2_sensitivity
    deseq2_sensitivity --> sensitivity_compare
    deseq2 --> sensitivity_compare
    preprint_limma --> preprint_comparison
    preprint_enrichment --> preprint_comparison
    preprint_compare --> preprint_comparison
    preprint_limma --> preprint_compare
    deseq2 --> preprint_compare
    gene_annotation --> preprint_compare
    deseq2 --> preprint_enrichment
    preprint_limma --> preprint_enrichment
    gene_annotation --> preprint_enrichment
```

## Quickstart

Each option runs the complete workflow on the bundled mini dataset (`.test/`: real reads from three tumour/normal pairs, cut to three genomic windows) in a few minutes, and finishes with the biology check described under [Validation](#biology-check). To run the workflow on full data, see [docs/usage.md](docs/usage.md).

### GitHub Codespaces (no installation)

Click the **Open in GitHub Codespaces** badge above. When the codespace has started, run:

```bash
snakemake --workflow-profile workflow/profiles/container --directory .test --cores 4 all preprint_comparison
```
<!-- source: `.devcontainer/devcontainer.json` -->

### Docker

From the repository root:

```bash
docker pull ghcr.io/deleopemipo001-yachty/snakemake-rnaseq-de:1.0.0
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" -w /work ghcr.io/deleopemipo001-yachty/snakemake-rnaseq-de:1.0.0 \
  snakemake --workflow-profile workflow/profiles/container --directory .test --cores 2 all preprint_comparison
```
<!-- source: `.github/workflows/container.yaml` (docker-test job) -->

### Apptainer (HPC)

From the repository root:

```bash
apptainer exec --bind "$PWD:/work" --pwd /work \
  docker://ghcr.io/deleopemipo001-yachty/snakemake-rnaseq-de:1.0.0 \
  snakemake --workflow-profile workflow/profiles/container --directory .test --cores 2 all preprint_comparison
```
<!-- source: `.github/workflows/container.yaml` (apptainer-test job) -->

### Local conda

From the repository root, with Conda (≥ 24.7.1) installed:

```bash
conda create -n snakemake -c conda-forge -c bioconda snakemake=9.27.1
conda activate snakemake
snakemake --directory .test --cores 2 --sdm conda all preprint_comparison
```
<!-- source: `workflow/profiles/default/config.yaml` -->

The biology-check results are written to `.test/results/validation/expected_de.tsv`.

## Data

The analysis uses six paired tumour/normal colorectal cancer samples (RC1–RC6; 12 samples in total) from GEO series [GSE142279](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142279), downloaded as raw reads from the Sequence Read Archive. The sample sheet is [config/samples.tsv](config/samples.tsv). The data were generated by Jiabo Di and Xiangqian Su (Peking University Cancer Hospital, Beijing) and obtained from the NCBI Gene Expression Omnibus (GEO); no associated publication is linked to the record. Dataset citation: Di J, Su X. RNA-seq data of 20 pairs of colorectal tumor with matched adjacent normal colorectal tissue. Gene Expression Omnibus, GSE142279 (submitted 2019; public 2022). BioProject PRJNA596460; SRA SRP238090.

## Results on GSE142279 (RC1–RC6)

<!-- source: `config/samples.tsv`; `config/config.yaml` -->

### Differential expression summary

| Genes tested | DEGs | Up in tumour | Down in tumour | Minimum count | Minimum samples | Adjusted p-value | \|log2 fold change\| |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 19,257 | 3,906 | 1,590 | 2,316 | 10 | 6 | < 0.05 | ≥ 1 |
<!-- source: `results/deseq2/summary.tsv` -->

### Figures

![PCA](docs/images/pca.png)

*Principal component analysis (PCA) of variance-stabilised counts for all 12 samples. PC1 (56.3% of variance) separates tumour from normal tissue, showing that disease state is the dominant source of variation in the data. Along PC2, the normal samples split into two subgroups (RC3/RC4/RC6 vs RC1/RC2/RC5). The same split appears in the original FPKM data, so it is not an artefact of this workflow; it may reflect biological or sampling differences between patients.*

![Volcano plot](docs/images/volcano.png)

*Differential expression between tumour and matched normal tissue (DESeq2, paired design; unshrunken log2 fold changes shown). Of 19,257 genes tested, 3,906 passed the thresholds (adjusted p < 0.05 and |log2 fold change| ≥ 1): 1,590 up and 2,316 down in tumours. The many strongly changed genes on both sides reflect the extensive transcriptional reprogramming of colorectal tumours compared with matched normal mucosa.*

![Top-50 heatmap](docs/images/heatmap_top50.png)

*Expression of the 50 most significant DEGs across all 12 samples (scaled variance-stabilised counts). Samples cluster by tissue type rather than by patient, showing that these genes give a consistent tumour-versus-normal signature across all six patients.*

![KEGG up enrichment](docs/images/enrichment_kegg_up.png)

*KEGG pathways over-represented among genes up-regulated in tumours. The strongest signals are cell cycle (41 genes, p = 9.0 × 10⁻¹⁴) and DNA replication, followed by p53 signalling and pyrimidine metabolism, which together describe a highly proliferative tumour state with increased nucleotide synthesis. Cytokine–cytokine receptor interaction is also enriched, driven by inflammatory and neutrophil-attracting chemokines and cytokines such as CXCL8, CXCL1/2/3/5, IL1B and IL6.*

![KEGG down enrichment](docs/images/enrichment_kegg_down.png)

*KEGG pathways over-represented among genes down-regulated in tumours. The top terms are neuroactive ligand–receptor interaction, haematopoietic cell lineage, cell adhesion molecules and calcium signalling, reflecting loss of normal tissue signalling, adhesion and immune-cell genes in tumour samples. Cytokine–cytokine receptor interaction appears here too, but through different genes: lymphoid-homing chemokines such as CCL19, CCL21, CXCL13 and CCR7. This suggests that tumours shift away from organised lymphoid signalling towards inflammatory signalling.*

![Hallmark up enrichment](docs/images/enrichment_hallmark_up.png)

*MSigDB Hallmark gene sets enriched among up-regulated genes. E2F targets dominate (106 genes, p = 9.3 × 10⁻⁴³), followed by G2/M checkpoint, mTORC1 signalling and both MYC target sets: a coherent proliferation and growth programme, consistent with the KEGG results and with the known role of MYC activation in colorectal cancer.*

![Hallmark down enrichment](docs/images/enrichment_hallmark_down.png)

*Hallmark gene sets enriched among down-regulated genes include allograft rejection (T- and B-cell genes such as CD3, CD8 and CD19 family members), KRAS signalling sets, bile acid metabolism and myogenesis. These point to fewer lymphocyte, smooth-muscle and differentiated colonic epithelial signals in tumour tissue. Part of this reflects differences in tissue composition between bulk tumour and normal samples, rather than changes within individual cells.*

![Preprint versus DESeq2 DEG overlap](docs/images/preprint_vs_deseq2_venn.png)

*Overlap between DEGs from the published FPKM/limma analysis (927 genes) and from this workflow's DESeq2 analysis (3,906 genes). 896 of the 927 published DEGs (96.7%) were recovered; within the 11,882 genes tested by both analyses, 896 of 899 (99.7%) were recovered. DESeq2 calls more genes overall, as expected from a count-based model that uses the paired design and has more statistical power at this sample size.*

![Preprint versus DESeq2 log fold changes](docs/images/preprint_vs_deseq2_lfc.png)

*Log2 fold changes from the published analysis plotted against this workflow's DESeq2 estimates for the 11,882 genes tested by both. Agreement is strong (Pearson r = 0.949, Spearman ρ = 0.973), and all 896 shared DEGs change in the same direction in both analyses, so the two pipelines agree on the biology despite different normalisation and statistical models.*

## Validation

The workflow is checked in three independent ways.

### Biology check

On every change, CI runs the full workflow on the mini dataset (inside the container, under both Docker and Apptainer) and fails unless four well-known colorectal cancer marker genes change in the expected direction:

| Gene | Expected in tumour | Observed log2 fold change | Adjusted p-value | Result |
| --- | --- | ---: | ---: | --- |
| KLK6 | up | +8.58 | 7.1 × 10⁻²¹ | PASS |
| TCN1 | up | +7.26 | 1.6 × 10⁻¹⁴ | PASS |
| MS4A12 | down | −8.05 | 2.5 × 10⁻²⁶ | PASS |
| B4GALNT2 | down | −4.99 | 3.7 × 10⁻⁵ | PASS |
<!-- source: `.test/results/validation/expected_de.tsv` (unshrunken log2FC); check enforced in `.github/workflows/container.yaml` -->

### Reproduction of the published analysis

First, the published FPKM/limma analysis of the same 12 samples was re-run from the GEO FPKM table and reproduced exactly:

| Samples | Genes | DEGs | Up | Down | Disagreeing DEG calls | Maximum \|logFC\| difference |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 12,407 | 927 | 440 | 487 | 0 | 6.7 × 10⁻¹⁵ |
<!-- source: `results/preprint_comparison/reproduction_check.tsv` -->

Then those results were compared with this workflow's count-based DESeq2 analysis:

| Comparison | Published DEGs | Recovered by DESeq2 | Recovered (%) |
| --- | ---: | ---: | ---: |
| All published DEGs | 927 | 896 | 96.7 |
| Within the 11,882 genes tested by both | 899 | 896 | 99.7 |
<!-- source: `results/preprint_comparison/summary.tsv` (rows `all_union` and `preprint_filtered_universe`) -->

- Direction agreement for the 896 shared DEGs: **100%**.
- Log2 fold-change correlation across the 11,882 shared genes: **Pearson r = 0.949, Spearman ρ = 0.973**.
- Pathways: **20 of the 22** pathways reported in the published analysis were also found with DESeq2.
<!-- source: `results/preprint_comparison/summary.tsv`; `results/preprint_comparison/pathway_agreement.tsv` -->

The full write-up is in [docs/preprint_comparison.md](docs/preprint_comparison.md).

### Cloud run = laptop run

One tumour/normal pair (RC3) was reprocessed from raw SRA data on a GitHub-hosted runner using the published container image, and its gene counts were compared with the local laptop run:

| Sample | Genes compared | Identical genes | Maximum absolute difference | Total counts (cloud = laptop) |
| --- | ---: | ---: | ---: | ---: |
| RC3_N | 78,941 | 78,941 | 0 | 37,015,767 |
| RC3_T | 78,941 | 78,941 | 0 | 35,177,304 |
<!-- source: `docs/cloud_validation/RC3_N_compare.tsv`; `docs/cloud_validation/RC3_T_compare.tsv` -->

## Runtimes and resources

| Machine | CPU | Memory |
| --- | --- | --- |
| Laptop (WSL2, local conda) | 2 cores / 4 threads | 16 GB |
| Cloud (GitHub-hosted runner, container image) | 4 vCPU | 16 GB |

Median minutes per sample (laptop: 12 samples; cloud: 2 samples):

| Step | Laptop | Cloud |
| --- | ---: | ---: |
| SRA download (`prefetch_sra`) | 19.7 | 2.0 |
| FASTQ extraction (`fasterq_dump`) | 9.1 | 7.0 |
| Trimming (`fastp`) | 26.6 | 7.0 |
| Alignment (`align`) | 132.4 | 41.6 |
| Counting (`featurecounts`) | 44.0 * | 1.3 |

\* On the laptop, featureCounts counted all 12 BAMs in a single job; in the cloud it counted one sample per job. Download times depend on the network connection. Peak disk use for one full sample in the cloud was about 50 GB. Per-rule tables: [laptop](docs/runtimes_laptop.tsv), [cloud](docs/runtimes_cloud.tsv).
<!-- source: `docs/runtimes_laptop.tsv`; `docs/runtimes_cloud.tsv`; `docs/cloud_validation/RC3_N_disk.log` -->

## Design notes

- **Rerun triggers.** Workflow profiles use `rerun-triggers: [mtime, input, params]`, so editing code never silently starts a multi-hour realignment. When a code change does affect outputs, the affected rules are rerun deliberately with `snakemake --forcerun <rules>`.
- **Pinned environments.** Every tool runs in a pinned conda environment in `workflow/envs/`.
- **Container.** The container image has all environments pre-created; the `workflow/profiles/container` profile uses them directly, so no packages are downloaded at run time.
- **Cloud mode.** `config/cloud_pair/` processes samples one at a time with per-sample targets, so a single machine never holds more than one sample's intermediate files.

## Limitations

1. **Sample size and selection.** The analysis uses 6 of the 20 tumour/normal pairs in GSE142279, restricted to the RC pairs by design to limit anatomical heterogeneity. Results may not generalise to the other sites in the series, and six pairs gives limited power for modest effects.
2. **Bulk tissue.** Expression differences mix changes within cells with differences in tissue composition (for example immune, stromal and smooth-muscle content); no cell-type deconvolution was done.
3. **Cross-method comparison.** The published analysis used FPKM values with limma, whereas this workflow uses raw counts with DESeq2 and a newer annotation (Ensembl 116). 122 published genes are absent from Ensembl 116 and 403 were removed by the count filter, so the comparison measures concordance between methods, not identical results.
4. **Enrichment method.** Over-representation analysis ignores effect sizes and depends on the background gene set; KEGG gene sets come from MSigDB 7.5.1 (msigdbr), which may lag behind the current KEGG database.
5. **Test dataset.** The CI mini dataset covers three genomic windows on chromosomes 11, 17 and 19. It verifies that the workflow runs end to end and that four marker genes change in the expected direction, not that genome-wide results are correct.
6. **Runtime on modest hardware.** The workflow was developed on a 2-core/4-thread laptop with 16 GB RAM, where trimming and aligning one full sample took about 2.5–3 hours, compared with about 50 minutes on a 4-vCPU cloud runner. A prebuilt HISAT2 index is downloaded rather than built locally, to stay within this memory.

## Future work

1. Extend the analysis to the remaining 14 pairs in GSE142279, with anatomical site as a covariate.
2. Add rank-based gene set enrichment (e.g. fgsea) alongside over-representation analysis.
3. Compare alignment-based counts with pseudo-alignment (Salmon) quantification.
4. Estimate cell-type composition (deconvolution) to separate composition effects from expression changes.
5. Add an HPC executor profile (e.g. SLURM) and list the workflow in the Snakemake Workflow Catalog.

## Documentation

- [docs/usage.md](docs/usage.md): running on full data, the one-pair cloud configuration and the manual cloud-run workflow, Apptainer on HPC
- [config/README.md](config/README.md): every configuration option
- [docs/software.md](docs/software.md): tools, pinned versions and citations
- [docs/preprint_comparison.md](docs/preprint_comparison.md): the comparison with the published analysis
- [docs/cloud_validation/](docs/cloud_validation/): cloud vs laptop comparison files, disk logs and runtimes
- [Preprint repository](https://github.com/deleopemipo001-yachty/Transcriptomic-Analysis-of-Colorectal-Adenocarcinoma-Using-Public-FPKM-Expression-Data): the original analysis and its v1.1 correction

## Citation

If you use this workflow, please cite it using the metadata in [CITATION.cff](CITATION.cff) (GitHub's **Cite this repository** button) or the Zenodo DOI [10.5281/zenodo.24948921](https://doi.org/10.5281/zenodo.24948921), which always points to the latest release, and cite the tools listed in [docs/software.md](docs/software.md).

## License

MIT; see [LICENSE](LICENSE).

## Acknowledgements

I thank Jiabo Di, Xiangqian Su and colleagues at Peking University Cancer Hospital for generating and depositing the GSE142279 dataset, and the authors of the [snakemake-workflows template](https://github.com/snakemake-workflows/snakemake-workflow-template) on which this repository was built. Development was assisted by AI tools (OpenAI Codex-- used as an extension in VS Code, and Anthropic Claude-- used for review and corrections); all analyses and results were checked and validated by the author.
