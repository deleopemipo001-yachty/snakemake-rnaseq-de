# Usage

## Configure real data

Edit `config/config.yaml` and `config/samples.tsv` for a full run. Each sample row supplies the sample, patient, condition, and either an SRA run accession or both paired FASTQ paths. The default reference mode downloads the configured HISAT2 index and Ensembl GTF on the first run. The workflow writes outputs under `results/` and logs under `logs/` in the selected working directory.

Run the full configured workflow from the repository root:

```bash
snakemake --cores 4 --sdm conda all
```

To run the preprint comparison branch as well, provide its configured local source files and add the target:

```bash
snakemake --cores 4 --sdm conda all preprint_comparison
```

## `config/cloud_pair`

`config/cloud_pair/config.yaml` selects `config/cloud_pair/samples.tsv`, containing the RC3 normal/tumor pair. Run its sample targets sequentially from the repository root.

```bash
snakemake --workflow-profile workflow/profiles/container \
  --configfile config/cloud_pair/config.yaml \
  --cores 4 \
  results/bam/RC3_N.bam \
  results/counts/per_sample/RC3_N.txt \
  results/qc/strandedness/RC3_N.tsv
```

After the first command finishes:

```bash
snakemake --workflow-profile workflow/profiles/container \
  --configfile config/cloud_pair/config.yaml \
  --cores 4 \
  results/bam/RC3_T.bam \
  results/counts/per_sample/RC3_T.txt \
  results/qc/strandedness/RC3_T.tsv
```

These targets run the selected sample's reference checks, SRA download and conversion, QC/trimming, alignment, counting, and strandedness check. The config retains the SRA file, reference index, GTF, BAM, and per-sample count outputs. Temporary converted and trimmed FASTQs are removed after their consumers finish.

## Cloud GitHub Actions dispatch

Run `.github/workflows/cloud-run.yaml` with **Actions → Cloud one-sample run → Run workflow**. The workflow is manual-only. Inputs:

| Input | Options/default | Description |
| --- | --- | --- |
| `sample` | `RC3_N` or `RC3_T`; default `RC3_N` | Selects the sample processed with `config/cloud_pair/config.yaml`. |
| `probe_only` | `false` | Checks runner resources without restoring data or running Snakemake. |
| `min_work_gib` | `80` | Minimum free GiB required on the selected work disk. |
| `min_total_gib` | `80` | Minimum free GiB required across the work disk and Docker data disk. |

Set `probe_only` to `true` to run only the resource probe. A processing dispatch runs the selected sample's BAM, per-sample count table, and strandedness target, then requests flagstat and uploads reports/logs as an artifact.

## Apptainer on HPC

From the repository root on a cluster with Apptainer, mount the repository and invoke Snakemake through the workflow container profile. The configured image environment is used; no host Conda setup is needed.

```bash
apptainer exec --bind "$PWD:/work" --pwd /work \
  docker://ghcr.io/deleopemipo001-yachty/snakemake-rnaseq-de:dev \
  snakemake --workflow-profile workflow/profiles/container \
    --cores 4 all
```

To process the cloud pair sequentially, use the `config/cloud_pair` sample target commands above inside the Apptainer command. Replace the targets only with paths declared by the selected sample sheet.

The explicit RC3 pair invocation for the first sample is:

```bash
apptainer exec --bind "$PWD:/work" --pwd /work \
  docker://ghcr.io/deleopemipo001-yachty/snakemake-rnaseq-de:dev \
  snakemake --workflow-profile workflow/profiles/container \
    --configfile config/cloud_pair/config.yaml --cores 4 \
    results/bam/RC3_N.bam \
    results/counts/per_sample/RC3_N.txt \
    results/qc/strandedness/RC3_N.tsv
```

After it completes, run the second sample:

```bash
apptainer exec --bind "$PWD:/work" --pwd /work \
  docker://ghcr.io/deleopemipo001-yachty/snakemake-rnaseq-de:dev \
  snakemake --workflow-profile workflow/profiles/container \
    --configfile config/cloud_pair/config.yaml --cores 4 \
    results/bam/RC3_T.bam \
    results/counts/per_sample/RC3_T.txt \
    results/qc/strandedness/RC3_T.tsv
```

## Re-run rules after code changes

Profiles use `rerun-triggers: [mtime, input, params]`. When a script or rule change can affect an output, explicitly force the affected rule and its requested downstream targets:

```bash
snakemake --forcerun <rules> <targets>
```

Use the specific rule names reported by `snakemake --list-rules` for `<rules>`.
