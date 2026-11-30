import csv
from pathlib import Path


def fastq_stem(path):
    """Return a FASTQ basename without compression or sequence extensions."""
    name = Path(path).name
    for suffix in (".gz", ".bz2", ".xz"):
        if name.lower().endswith(suffix):
            name = name[: -len(suffix)]
            break
    for suffix in (".fastq", ".fq"):
        if name.lower().endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name


with open(snakemake.input[0], newline="") as sample_sheet:
    rows = csv.DictReader(sample_sheet, delimiter="\t")
    with open(snakemake.output[0], "w", newline="") as name_map:
        writer = csv.writer(name_map, delimiter="\t", lineterminator="\n")
        for row in rows:
            sample = (row.get("sample") or "").strip()
            if not sample:
                continue

            fq1 = (row.get("fq1") or "").strip()
            fq2 = (row.get("fq2") or "").strip()
            run = (row.get("run") or "").strip()
            if fq1 and fq2:
                writer.writerow([sample, sample])
                writer.writerow([fastq_stem(fq1), f"{sample}_R1"])
                writer.writerow([fastq_stem(fq2), f"{sample}_R2"])
            elif run:
                writer.writerow([run, sample])
                writer.writerow([f"{run}_1", f"{sample}_R1"])
                writer.writerow([f"{run}_2", f"{sample}_R2"])
            else:
                writer.writerow([sample, sample])
                writer.writerow([f"{sample}_R1", f"{sample}_R1"])
                writer.writerow([f"{sample}_R2", f"{sample}_R2"])
