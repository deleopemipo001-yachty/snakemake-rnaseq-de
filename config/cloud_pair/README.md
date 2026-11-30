# One-pair cloud run

This config uses the RC3 normal/tumor pair. Run each sample command separately,
in the order shown, so only one sample's SRA conversion, FASTQs, and BAM are
being produced at a time. Each command targets the BAM, its individual
featureCounts table, and the strandedness check; it does not target `all` or
DESeq2.

From the repository root, run RC3_N first:

```bash
snakemake --workflow-profile workflow/profiles/container \
  --configfile config/cloud_pair/config.yaml \
  --cores 4 \
  results/bam/RC3_N.bam \
  results/counts/per_sample/RC3_N.txt \
  results/qc/strandedness/RC3_N.tsv
```

After it finishes, run RC3_T:

```bash
snakemake --workflow-profile workflow/profiles/container \
  --configfile config/cloud_pair/config.yaml \
  --cores 4 \
  results/bam/RC3_T.bam \
  results/counts/per_sample/RC3_T.txt \
  results/qc/strandedness/RC3_T.tsv
```

Snakemake removes the raw SRA-converted FASTQs and trimmed FASTQs as their
last consuming rules finish: raw FASTQs after trimming, and trimmed FASTQs
after alignment has produced the BAM. The protected `.sra` inputs, reference
index, GTF, BAMs, and output tables remain. Their sizes depend on the source
data, so check available storage before starting; sequential targets avoid
holding both samples' temporary FASTQs at once.
