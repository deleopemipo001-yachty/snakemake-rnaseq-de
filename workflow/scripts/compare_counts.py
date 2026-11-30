#!/usr/bin/env python3
"""Compare featureCounts gene counts from two files or selected columns."""

import argparse
import csv
import sys
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Optional


ANNOTATION_COLUMNS = {"geneid", "chr", "start", "end", "strand", "length"}


def choose_count_column(
    headers: list[str], requested: Optional[str], path: Path
) -> str:
    candidates = [header for header in headers if header.lower() not in ANNOTATION_COLUMNS]
    if requested is None:
        if len(candidates) != 1:
            choices = ", ".join(candidates) or "none"
            raise ValueError(
                f"{path} has {len(candidates)} count columns ({choices}); "
                "select one with --column-a or --column-b."
            )
        return candidates[0]

    matches = [
        header
        for header in candidates
        if header == requested or Path(header).name == requested
    ]
    if len(matches) != 1:
        choices = ", ".join(candidates) or "none"
        raise ValueError(
            f"Could not uniquely select {requested!r} in {path}. "
            f"Available count columns: {choices}"
        )
    return matches[0]


def read_counts(path: Path, requested_column: Optional[str]) -> tuple[str, dict[str, Decimal]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        headers = None
        data_rows = []
        for row in rows:
            if not row or row[0].startswith("#"):
                continue
            if headers is None:
                headers = row
            else:
                data_rows.append(row)

    if headers is None or "Geneid" not in headers:
        raise ValueError(f"{path} does not contain a featureCounts Geneid header")
    gene_column = headers.index("Geneid")
    count_column_name = choose_count_column(headers, requested_column, path)
    count_column = headers.index(count_column_name)
    counts: dict[str, Decimal] = {}
    for row_number, row in enumerate(data_rows, start=2):
        if len(row) != len(headers):
            raise ValueError(
                f"{path}:{row_number}: expected {len(headers)} fields, found {len(row)}"
            )
        gene_id = row[gene_column].strip()
        if not gene_id:
            continue
        if gene_id in counts:
            raise ValueError(f"{path}:{row_number}: duplicate gene ID {gene_id!r}")
        try:
            counts[gene_id] = Decimal(row[count_column])
        except InvalidOperation as error:
            raise ValueError(
                f"{path}:{row_number}: invalid count {row[count_column]!r}"
            ) from error
    return count_column_name, counts


def decimal_text(value: Decimal) -> str:
    if value == value.to_integral_value():
        return str(value.quantize(Decimal(1)))
    return format(value.normalize(), "f")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts_a", type=Path)
    parser.add_argument("counts_b", type=Path)
    parser.add_argument("--column-a", help="Count-column name or BAM basename in the first file")
    parser.add_argument("--column-b", help="Count-column name or BAM basename in the second file")
    args = parser.parse_args()

    try:
        column_a, counts_a = read_counts(args.counts_a, args.column_a)
        column_b, counts_b = read_counts(args.counts_b, args.column_b)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    shared_genes = sorted(counts_a.keys() & counts_b.keys())
    differences = [abs(counts_a[gene] - counts_b[gene]) for gene in shared_genes]
    identical = sum(difference == 0 for difference in differences)
    maximum_difference = max(differences) if differences else None
    total_a = sum((counts_a[gene] for gene in shared_genes), Decimal(0))
    total_b = sum((counts_b[gene] for gene in shared_genes), Decimal(0))
    total_a_all = sum(counts_a.values(), Decimal(0))
    total_b_all = sum(counts_b.values(), Decimal(0))

    report = (
        ("column_a", column_a),
        ("column_b", column_b),
        ("genes_in_a", str(len(counts_a))),
        ("genes_in_b", str(len(counts_b))),
        ("genes_compared", str(len(shared_genes))),
        ("identical_genes", str(identical)),
        (
            "max_absolute_difference",
            decimal_text(maximum_difference) if maximum_difference is not None else "NA",
        ),
        ("total_counts_a_all_genes", decimal_text(total_a_all)),
        ("total_counts_b_all_genes", decimal_text(total_b_all)),
        ("total_counts_a_shared_genes", decimal_text(total_a)),
        ("total_counts_b_shared_genes", decimal_text(total_b)),
        ("genes_only_in_a", str(len(counts_a.keys() - counts_b.keys()))),
        ("genes_only_in_b", str(len(counts_b.keys() - counts_a.keys()))),
    )
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("metric", "value"))
    writer.writerows(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
