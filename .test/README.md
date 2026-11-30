# Real mini test dataset

The workflow test uses six paired libraries from patients RC3, RC4, and RC6.
The read files and local reference are generated from indexed BAMs and the same
Ensembl 116 GTF used by the main workflow. The preprint expression fixture is
synthetic, reproducible, and uses gene IDs from the mini-reference GTF so its
genes overlap the DESeq2 analysis.

## Inputs

Before generating the test files, provide these local project files:

- `results/bam/RC3_N.bam` and its `.bai`, likewise `RC3_T`, `RC4_N`, `RC4_T`,
  `RC6_N`, and `RC6_T`.
- `resources/Homo_sapiens.GRCh38.116.gtf.gz`.
- The existing alignment conda environment, which contains the pinned samtools
  version from `workflow/envs/alignment.yaml`.
- The existing curl conda environment from `workflow/envs/curl.yaml`.

The script selects proper pairs with MAPQ at least 10 from these GRCh38 windows:

- `11:59800000-61000000`
- `19:50400000-51100000`
- `17:48700000-49250000`

It uses a fixed samtools subsampling seed and retains no more than 25,000 pairs
per sample. FASTQ compression omits timestamps so identical inputs and tool
versions produce reproducible files.

## Generate

From the repository root, run:

```bash
bash .test/scripts/make_real_test_data.sh
```

The script reads BAMs and the GTF locally, downloads only the three requested
sequence windows plus the Ensembl release metadata from REST, and writes:

- `.test/data/real/{sample}_R1.fastq.gz` and `_R2.fastq.gz`
- `.test/data/real/summary.tsv` with each source BAM, region record count,
  candidate and final pair counts, and the first R1 read name
- `.test/ref/real_windows.fa`
- `.test/ref/real_windows.gtf.gz`

It prints the summary table, output file sizes, and gene count. The workflow
decompresses the mini GTF to a rebuildable `temp()` file for its GTF-consuming
tools. It also records the REST release in the line below.

Ensembl REST data release: 116

The test workflow itself does not download the full reference. Run it from the
repository root with `snakemake --directory .test` after generating the files.

## Regenerate the preprint fixtures

From the repository root, with the pinned limma environment active, run:

```bash
Rscript .test/scripts/make_preprint_fixture.R
```

The generator reads the configured samples and thresholds, uses a fixed seed,
and writes the FPKM, original limma output, and KEGG comparison fixtures.
