#!/usr/bin/env bash
set -euo pipefail

# Create a deterministic paired-read mini dataset and matching local reference.
test_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo_dir="$(cd "$test_dir/.." && pwd)"
source_gtf="$repo_dir/resources/Homo_sapiens.GRCh38.116.gtf.gz"
output_data="$test_dir/data/real"
output_ref="$test_dir/ref"
seed=8137
pair_limit=25000
windows=("11:59800000-61000000" "19:50400000-51100000" "17:48700000-49250000")
samples=(RC3_N RC3_T RC4_N RC4_T RC6_N RC6_T)

if [[ ! -f "$source_gtf" ]]; then
    echo "Missing required local annotation: $source_gtf" >&2
    exit 1
fi

# Locate the already-built alignment environment without creating or solving one.
samtools_meta="$(find "$repo_dir/.snakemake/conda" -path '*/conda-meta/samtools-*.json' -print -quit 2>/dev/null || true)"
if [[ -z "$samtools_meta" ]]; then
    echo "No built alignment environment with samtools was found under .snakemake/conda." >&2
    echo "Build the existing alignment.yaml environment before running this generator." >&2
    exit 1
fi
samtools_prefix="$(dirname "$(dirname "$samtools_meta")")"
samtools() { conda run --no-capture-output -p "$samtools_prefix" samtools "$@"; }
curl_meta="$(find "$repo_dir/.snakemake/conda" -path '*/conda-meta/curl-*.json' -print -quit 2>/dev/null || true)"
if [[ -z "$curl_meta" ]]; then
    echo "No built curl environment was found under .snakemake/conda." >&2
    echo "Build the existing curl.yaml environment before running this generator." >&2
    exit 1
fi
curl_prefix="$(dirname "$(dirname "$curl_meta")")"
curl_cmd() { conda run --no-capture-output -p "$curl_prefix" curl "$@"; }

mkdir -p "$output_data" "$output_ref"
tmp_dir="$(mktemp -d)"
trap 'rm -rf "$tmp_dir"' EXIT
summary="$tmp_dir/summary.tsv"
summary_output="$output_data/summary.tsv"
printf 'sample\tbam_path\tregion_record_count\tcandidate_pair_count\tfinal_pair_count\tfirst_read_name\n' > "$summary"

for sample in "${samples[@]}"; do
    bam="$repo_dir/results/bam/${sample}.bam"
    if [[ ! -s "$bam" || ! -s "$bam.bai" ]]; then
        echo "Missing indexed BAM: $bam (and $bam.bai)" >&2
        exit 1
    fi
    regions=()
    for window in "${windows[@]}"; do
        regions+=("$window")
    done
    region_record_count="$(samtools view -M -c -f 2 -F 0x900 -q 10 "$bam" "${regions[@]}")"
    candidate="$tmp_dir/${sample}.candidate.bam"
    samtools view --fetch-pairs -M -b -f 2 -F 0x900 -q 10 \
        -o "$candidate" "$bam" "${regions[@]}"
    record_count="$(samtools view -c "$candidate")"
    pairs=$((record_count / 2))
    fraction=1
    if (( pairs > pair_limit )); then
        fraction="$(awk -v cap="$pair_limit" -v count="$pairs" 'BEGIN { printf "%.12f", cap/count }')"
    fi

    sampled="$tmp_dir/${sample}.sampled.bam"
    selected_pairs=0
    for attempt in {1..12}; do
        samtools view --subsample "$fraction" --subsample-seed "$seed" -b \
            -o "$sampled" "$candidate"
        selected_records="$(samtools view -c "$sampled")"
        selected_pairs=$((selected_records / 2))
        (( selected_pairs <= pair_limit )) && break
        fraction="$(awk -v f="$fraction" -v cap="$pair_limit" -v count="$selected_pairs" \
            'BEGIN { printf "%.12f", f * cap/count * 0.98 }')"
    done
    if (( selected_pairs > pair_limit )); then
        echo "Could not subsample $sample to at most $pair_limit pairs." >&2
        exit 1
    fi
    raw_r1="$tmp_dir/${sample}_R1.fastq"
    raw_r2="$tmp_dir/${sample}_R2.fastq"
    samtools collate -u -O "$sampled" | \
        samtools fastq -n -1 "$raw_r1" -2 "$raw_r2" -0 /dev/null -s /dev/null -
    final_r1_pairs="$(awk 'END { print int(NR / 4) }' "$raw_r1")"
    final_r2_pairs="$(awk 'END { print int(NR / 4) }' "$raw_r2")"
    if [[ "$final_r1_pairs" != "$final_r2_pairs" ]]; then
        echo "Mismatched FASTQ mate counts for $sample: R1=$final_r1_pairs R2=$final_r2_pairs" >&2
        exit 1
    fi
    if (( final_r1_pairs > pair_limit )); then
        echo "Final FASTQs for $sample exceed the $pair_limit-pair limit." >&2
        exit 1
    fi
    selected_pairs="$final_r1_pairs"
    first_read_name=""
    IFS= read -r first_read_name < "$raw_r1" || true
    gzip -n -c "$raw_r1" > "$output_data/${sample}_R1.fastq.gz"
    gzip -n -c "$raw_r2" > "$output_data/${sample}_R2.fastq.gz"
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$sample" "$bam" "$region_record_count" "$pairs" "$selected_pairs" "$first_read_name" >> "$summary"
done

# Fetch the three small sequence windows and give each a stable contig name.
release_json="$tmp_dir/ensembl_release.json"
curl_cmd --fail --location --retry 5 --retry-all-errors --retry-delay 2 \
    'https://rest.ensembl.org/info/data?content-type=application/json' \
    --output "$release_json"
release="$(python3 - "$release_json" <<'PY'
import json, sys
info = json.load(open(sys.argv[1], encoding="utf-8"))
print(",".join(map(str, info.get("releases", []))))
PY
)"
if [[ -z "$release" ]]; then
    echo "Could not read Ensembl release from REST response." >&2
    exit 1
fi
fasta="$output_ref/real_windows.fa"
: > "$fasta"
for window in "${windows[@]}"; do
    chrom="${window%%:*}"
    coordinates="${window#*:}"
    start="${coordinates%-*}"
    end="${coordinates#*-}"
    contig="${chrom}_${start}_${end}"
    response="$tmp_dir/${contig}.fa"
    curl_cmd --fail --location --retry 5 --retry-all-errors --retry-delay 2 \
        "https://rest.ensembl.org/sequence/region/human/${chrom}:${start}..${end}:1?content-type=text/x-fasta" \
        --output "$response"
    python3 - "$response" "$fasta" "$contig" <<'PY'
import sys
source, destination, name = sys.argv[1:]
with open(source, encoding="utf-8") as handle:
    lines = [line.strip() for line in handle if line.strip() and not line.startswith(">")]
sequence = "".join(lines)
with open(destination, "a", encoding="utf-8") as handle:
    handle.write(f">{name}\n")
    for offset in range(0, len(sequence), 60):
        handle.write(sequence[offset:offset + 60] + "\n")
PY
done

# Keep complete genes and their fully contained child features, using relative coordinates.
gtf_plain="$tmp_dir/real_windows.gtf"
gene_count="$(python3 - "$source_gtf" "$gtf_plain" <<'PY'
import gzip, re, sys
source, destination = sys.argv[1:]
windows = {
    "11": (59800000, 61000000, "11_59800000_61000000"),
    "19": (50400000, 51100000, "19_50400000_51100000"),
    "17": (48700000, 49250000, "17_48700000_49250000"),
}
attribute = re.compile(r'(?:^|;\s*)(gene_id) "([^"]+)"')
gene_windows = {}
with gzip.open(source, "rt", encoding="utf-8") as handle:
    for line in handle:
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[2] != "gene" or fields[0] not in windows:
            continue
        start, end = int(fields[3]), int(fields[4])
        win_start, win_end, contig = windows[fields[0]]
        match = attribute.search(fields[8])
        if match and start >= win_start and end <= win_end:
            gene_windows[match.group(2)] = (fields[0], win_start, win_end, contig)

with gzip.open(source, "rt", encoding="utf-8") as handle, open(destination, "w", encoding="utf-8") as output:
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[0] not in windows:
            continue
        match = attribute.search(fields[8])
        if not match or match.group(2) not in gene_windows:
            continue
        source_chrom, win_start, win_end, contig = gene_windows[match.group(2)]
        start, end = int(fields[3]), int(fields[4])
        if fields[0] != source_chrom or start < win_start or end > win_end:
            continue
        fields[0] = contig
        fields[3] = str(start - win_start + 1)
        fields[4] = str(end - win_start + 1)
        output.write("\t".join(fields) + "\n")
print(len(gene_windows))
PY
)"
gzip -n -c "$gtf_plain" > "$output_ref/real_windows.gtf.gz"
rm -f "$output_ref/real_windows.gtf"
cp "$summary" "$summary_output"

python3 - "$test_dir/README.md" "$release" <<'PY'
from pathlib import Path
import re
import sys
path = Path(sys.argv[1])
text = path.read_text(encoding="utf-8")
text, matches = re.subn(
    r"(?m)^Ensembl REST data release:.*$",
    f"Ensembl REST data release: {sys.argv[2]}",
    text,
)
if matches != 1:
    raise SystemExit("README must contain exactly one Ensembl release line.")
path.write_text(text, encoding="utf-8")
PY

echo "Ensembl REST data release: $release"
echo "Per-sample read provenance: $summary_output"
cat "$summary_output"
echo "Generated file sizes:"
du -h "$output_data"/*.fastq.gz "$summary_output" "$fasta" "$output_ref/real_windows.gtf.gz"
echo "Genes in mini GTF: $gene_count"
