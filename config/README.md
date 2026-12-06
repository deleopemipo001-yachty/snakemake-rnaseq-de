# Configuration reference

Defaults below are from `config/config.yaml`. `config/cloud_pair/config.yaml` overrides `sample_sheet` and `de.samples` to use `config/cloud_pair/samples.tsv`; the other values match the main config.

| Key | Default | Description |
| --- | --- | --- |
| `sample_sheet` | `config/samples.tsv` | Sample metadata and paired read sources. |
| `fastp.threads` | `2` | Threads used by fastp. |
| `ref.mode` | `download` | Selects remote reference downloads or configured local reference files. |
| `ref.hisat2_index_url` | `https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz` | HISAT2 index archive URL. |
| `ref.hisat2_index_prefix` | `grch38/genome` | Index prefix inside the working directory. |
| `ref.gtf_url` | `https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz` | Annotation URL used in download mode. |
| `ref.ensembl_release` | `116` | Ensembl release number used to name the downloaded GTF. |
| `ref.expected_chromosomes` | `1`–`22`, `X`, `Y` | Chromosome names checked in the index and annotation. |
| `ref.fasta` | unset | Local reference FASTA path required in local mode. |
| `ref.gtf` | unset | Local GTF path required in local mode. |
| `featurecounts.strandedness` | `0` | featureCounts strandedness mode. |
| `de.counts` | `results/counts/counts_matrix.tsv` | Count matrix input. |
| `de.samples` | `config/samples.tsv` | Sample metadata matched to count-matrix columns. |
| `de.gene_annotation` | `results/deseq2/gene_annotation.tsv` | Gene annotation input. |
| `de.patient_column` | `patient` | Sample-sheet column for paired patient identity. |
| `de.condition_column` | `condition` | Sample-sheet column for the condition factor. |
| `de.reference` | `normal` | Reference level for the condition factor. |
| `de.min_count` | `10` | Minimum count used by the low-count filter. |
| `de.min_samples` | `6` | Minimum number of samples meeting the count filter. |
| `de.padj` | `0.05` | Adjusted p-value cutoff. |
| `de.lfc` | `1` | Absolute unshrunken log2 fold-change cutoff. |
| `de.sensitivity_exclude_patients` | `[RC2]` | Patients excluded in the sensitivity analysis. An empty list disables its targets. |
| `enrichment.padj` | `0.05` | Adjusted p-value cutoff used for enrichment. |
| `enrichment.min_size` | `10` | Minimum gene-set size tested. |
| `enrichment.max_size` | `500` | Maximum gene-set size tested. |
| `validation.expected_de` | `[]` | Optional expected gene names and directions for a test dataset. |
| `preprint.fpkm` | `resources/preprint/GSE142279/GSE142279_FPKM.xls` | Local preprint FPKM matrix. |
| `preprint.series_matrix` | `resources/preprint/GSE142279/GSE142279_series_matrix.txt.gz` | Local GEO series metadata. |
| `preprint.original_degs` | `resources/preprint/DEGs_from_GEO_FPKM.csv` | Optional original DEG table used for reproduction checks. |
| `preprint.original_kegg` | `resources/preprint/KEGG_from_GEO_FPKM.csv` | Optional original KEGG table used for comparison. |
| `preprint.kegg_aliases` | `cell adhesion molecules: KEGG_CELL_ADHESION_MOLECULES_CAMS` | Maps a legacy pathway name to its pinned gene-set name. |
| `preprint.samples` | `RC1_N`, `RC1_T`, `RC2_N`, `RC2_T`, `RC3_N`, `RC3_T`, `RC4_N`, `RC4_T`, `RC5_N`, `RC5_T`, `RC6_N`, `RC6_T` | Explicit FPKM columns used in the preprint reproduction. |
| `preprint.min_mean_log2` | `1` | Minimum mean log2(FPKM + 1) before duplicate IDs are collapsed. |
| `preprint.padj` | `0.05` | Adjusted p-value cutoff for reproduced DEGs. |
| `preprint.lfc` | `1` | Absolute log fold-change cutoff for reproduced DEGs. |
| `preprint.expected_genes` | `12407` | Expected filtered gene count checked during reproduction. |
| `preprint.expected_degs` | `927` | Expected reproduced DEG count. |
| `preprint.expected_up` | `440` | Expected reproduced up-regulated DEG count. |
| `preprint.expected_down` | `487` | Expected reproduced down-regulated DEG count. |

The sample sheet must contain `sample`, `patient`, and `condition`; each row also needs either `run` or both `fq1` and `fq2`. Set both FASTQ fields or leave both empty for an SRA-backed sample. See `samples.tsv` and `cloud_pair/samples.tsv` for the column layout.
