import gzip
import shutil
from pathlib import Path


with gzip.open(snakemake.input[0], "rb") as compressed_gtf:
    with Path(snakemake.output[0]).open("wb") as plain_gtf:
        shutil.copyfileobj(compressed_gtf, plain_gtf)

Path(snakemake.log[0]).write_text(
    f"Decompressed {snakemake.input[0]} to temporary local GTF {snakemake.output[0]}.\n"
)
