# Software and citations

Package pins are read from `workflow/envs/*.yaml`. Each environment uses the `conda-forge` and `bioconda` channels. Please cite the tools below if you use results from this workflow.

| Tool/package | Pinned version | Environment | Citation |
| --- | --- | --- | --- |
| `snakemake` | `9.27.1` | `Dockerfile` | Mölder et al. *Sustainable data analysis with Snakemake*. F1000Research (2021). [doi:10.12688/f1000research.29032.2](https://doi.org/10.12688/f1000research.29032.2) |
| `sra-tools` | `3.4.1` | `sra-tools.yaml` | SRA Toolkit, <https://github.com/ncbi/sra-tools>; Leinonen R, Sugawara H, Shumway M. *The Sequence Read Archive*. Nucleic Acids Research (2011). [doi:10.1093/nar/gkq1019](https://doi.org/10.1093/nar/gkq1019) |
| `fastqc` | `0.12.1` | `fastqc.yaml` | Andrews S. *FastQC: A Quality Control Tool for High Throughput Sequence Data* (2010). <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/> |
| `fastp` | `0.23.4` | `fastp.yaml` | Chen et al. *fastp: an ultra-fast all-in-one FASTQ preprocessor*. Bioinformatics (2018). [doi:10.1093/bioinformatics/bty560](https://doi.org/10.1093/bioinformatics/bty560) |
| `hisat2` | `2.2.1` | `alignment.yaml`, `hisat2.yaml` | Kim et al. *Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype*. Nature Biotechnology (2019). [doi:10.1038/s41587-019-0201-4](https://doi.org/10.1038/s41587-019-0201-4) |
| `samtools` | `1.21` | `alignment.yaml` | Danecek et al. *Twelve years of SAMtools and BCFtools*. GigaScience (2021). [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008) |
| `subread` (featureCounts) | `2.0.8` | `subread.yaml` | Liao, Smyth, and Shi. *featureCounts: an efficient general purpose program for assigning sequence reads to genomic features*. Bioinformatics (2014). [doi:10.1093/bioinformatics/btt656](https://doi.org/10.1093/bioinformatics/btt656) |
| `multiqc` | `1.25.1` | `multiqc.yaml` | Ewels et al. *MultiQC: summarize analysis results for multiple tools and samples in a single report*. Bioinformatics (2016). [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354) |
| `bioconductor-deseq2` | `1.42.0` | `deseq2.yaml` | Love, Huber, and Anders. *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2*. Genome Biology (2014). [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8) |
| `bioconductor-apeglm` | `1.24.0` | `deseq2.yaml` | Zhu, Ibrahim, and Love. *Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences*. Bioinformatics (2019). [doi:10.1093/bioinformatics/bty895](https://doi.org/10.1093/bioinformatics/bty895) |
| `bioconductor-limma` | `3.58.1`; `3.66.0` | `deseq2.yaml`; `limma.yaml` | Ritchie et al. *limma powers differential expression analyses for RNA-sequencing and microarray studies*. Nucleic Acids Research (2015). [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007) |
| `r-msigdbr` | `7.5.1` | `enrichment.yaml` | Dolgalev I. *msigdbr: MSigDB Gene Sets for Multiple Organisms in a Tidy Data Format*. <https://CRAN.R-project.org/package=msigdbr> |
| MSigDB | via `r-msigdbr` `7.5.1` | `enrichment.yaml` | Subramanian et al. *Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles*. PNAS (2005). [doi:10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102); Liberzon et al. *The Molecular Signatures Database Hallmark Gene Set Collection*. Cell Systems (2015). [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004) |
| KEGG gene sets | via MSigDB | `enrichment.yaml` | Kanehisa M, Goto S. *KEGG: Kyoto Encyclopedia of Genes and Genomes*. Nucleic Acids Research (2000). [doi:10.1093/nar/28.1.27](https://doi.org/10.1093/nar/28.1.27) |
| `r-base` | `4.3.3`; `4.5.3` | `deseq2.yaml`, `enrichment.yaml`; `limma.yaml` | R Core Team. *R: A language and environment for statistical computing*. R Foundation for Statistical Computing, Vienna, Austria. <https://www.R-project.org> |
| `r-ggplot2` | `3.5.1`; `4.0.4` | `deseq2.yaml`, `enrichment.yaml`; `limma.yaml` | Wickham H. *ggplot2: Elegant Graphics for Data Analysis*. Springer-Verlag New York (2016). |
| `r-ggrepel` | `0.9.6` | `deseq2.yaml` | Slowikowski K. *ggrepel*. <https://CRAN.R-project.org/package=ggrepel> |
| `r-pheatmap` | `1.0.13` | `deseq2.yaml` | Kolde R. *pheatmap: Pretty Heatmaps*. <https://CRAN.R-project.org/package=pheatmap> |
| `r-dplyr` | `1.1.4`; `1.2.1` | `enrichment.yaml`; `limma.yaml` | Wickham et al. *Welcome to the tidyverse*. Journal of Open Source Software (2019). [doi:10.21105/joss.01686](https://doi.org/10.21105/joss.01686) |
| `r-readr` | `2.2.0` | `limma.yaml` | Wickham et al. *Welcome to the tidyverse*. Journal of Open Source Software (2019). [doi:10.21105/joss.01686](https://doi.org/10.21105/joss.01686) |
| `r-stringr` | `1.6.0` | `limma.yaml` | Wickham et al. *Welcome to the tidyverse*. Journal of Open Source Software (2019). [doi:10.21105/joss.01686](https://doi.org/10.21105/joss.01686) |
| `r-tibble` | `3.3.1` | `limma.yaml` | Wickham et al. *Welcome to the tidyverse*. Journal of Open Source Software (2019). [doi:10.21105/joss.01686](https://doi.org/10.21105/joss.01686) |
| `python` | `3.11.11`; `3.14.10` | `alignment.yaml`, `hisat2.yaml`, `sra-tools.yaml`, `subread.yaml`; `Dockerfile` | Python Software Foundation. *Python Language Reference*. <https://www.python.org> |
| `curl` | `8.10.1` | `curl.yaml` | curl, <https://curl.se> |

## Data resources

| Resource | Use | Citation |
| --- | --- | --- |
| Gene Expression Omnibus (GEO) | Source of GSE142279 metadata and the published FPKM table | Edgar R, Domrachev M, Lash AE. *Gene Expression Omnibus: NCBI gene expression and hybridization array data repository*. Nucleic Acids Research (2002). [doi:10.1093/nar/30.1.207](https://doi.org/10.1093/nar/30.1.207) |
| Ensembl (release 116) | GRCh38 genome annotation (GTF) | Dyer SC et al. *Ensembl 2025*. Nucleic Acids Research (2025). [doi:10.1093/nar/gkae1071](https://doi.org/10.1093/nar/gkae1071) |
