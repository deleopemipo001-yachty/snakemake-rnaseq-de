#!/usr/bin/env python3
"""Print job start/end times and durations from a Snakemake text log."""

import argparse
import csv
import re
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Optional


TIMESTAMP_LINE = re.compile(r"^\[([^\]]+)\]\s*$")
RULE_LINE = re.compile(r"^(?:local)?rule\s+([^:]+):\s*$")
JOB_ID_LINE = re.compile(r"^\s*jobid:\s*(\d+)\s*$")
WILDCARDS_LINE = re.compile(r"^\s*wildcards:\s*(.*?)\s*$")
FINISHED_LINE = re.compile(r"^Finished job(?:id)?\s*:?\s*(\d+)(?:\.|\s|$)")
ANSI_ESCAPE = re.compile(r"\x1b\[[0-9;]*m")
TIMESTAMP_FORMATS = (
    "%a %b %d %H:%M:%S %Y",
    "%Y-%m-%d %H:%M:%S",
    "%Y-%m-%dT%H:%M:%S",
)


@dataclass
class Event:
    timestamp: Optional[datetime]
    rule: Optional[str] = None
    job_id: Optional[str] = None
    wildcards: str = "-"
    finished_job_id: Optional[str] = None


@dataclass
class Job:
    rule: str
    wildcards: str
    start: Optional[datetime]
    end: Optional[datetime] = None


def parse_timestamp(value: str) -> Optional[datetime]:
    value = ANSI_ESCAPE.sub("", value).strip()
    for timestamp_format in TIMESTAMP_FORMATS:
        try:
            return datetime.strptime(value, timestamp_format)
        except ValueError:
            continue
    try:
        return datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None


def parse_log(path: Path) -> list[Job]:
    jobs: dict[str, Job] = {}
    current: Optional[Event] = None
    unnamed_job_number = 0

    def finish_event(event: Optional[Event]) -> None:
        nonlocal unnamed_job_number
        if event is None:
            return
        # A Snakemake timestamp block may contain both the job description and
        # its completion line, so register the job before applying completion.
        if event.rule is not None:
            unnamed_job_number += 1
            job_id = event.job_id or f"unnamed-{unnamed_job_number}"
            jobs[job_id] = Job(event.rule, event.wildcards, event.timestamp)
        if event.finished_job_id is not None and event.finished_job_id in jobs:
            jobs[event.finished_job_id].end = event.timestamp

    with path.open(encoding="utf-8", errors="replace") as log_file:
        for raw_line in log_file:
            line = ANSI_ESCAPE.sub("", raw_line.rstrip("\n"))
            timestamp_match = TIMESTAMP_LINE.match(line)
            if timestamp_match:
                finish_event(current)
                current = Event(parse_timestamp(timestamp_match.group(1)))
                continue
            if current is None:
                continue
            rule_match = RULE_LINE.match(line)
            if rule_match:
                current.rule = rule_match.group(1).strip()
                continue
            job_id_match = JOB_ID_LINE.match(line)
            if job_id_match:
                current.job_id = job_id_match.group(1)
                continue
            wildcards_match = WILDCARDS_LINE.match(line)
            if wildcards_match:
                current.wildcards = wildcards_match.group(1) or "-"
                continue
            finished_match = FINISHED_LINE.match(line)
            if finished_match:
                current.finished_job_id = finished_match.group(1)

    finish_event(current)
    if not jobs:
        raise ValueError(f"No Snakemake job records were found in {path}")
    return sorted(jobs.values(), key=lambda job: job.start or datetime.min)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path, help="Snakemake console log to parse")
    args = parser.parse_args()

    try:
        jobs = parse_log(args.log)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("rule", "wildcards", "start", "end", "minutes"))
    for job in jobs:
        start = job.start.isoformat(sep=" ") if job.start else "NA"
        end = job.end.isoformat(sep=" ") if job.end else "NA"
        minutes = "NA"
        if job.start and job.end:
            minutes = f"{(job.end - job.start).total_seconds() / 60:.2f}"
        writer.writerow((job.rule, job.wildcards, start, end, minutes))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
