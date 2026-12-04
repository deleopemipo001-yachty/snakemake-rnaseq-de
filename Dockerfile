FROM condaforge/miniforge3:26.9.4-2

ARG IMAGE_VERSION=dev

LABEL org.opencontainers.image.source="https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de" \
    org.opencontainers.image.version="${IMAGE_VERSION}" \
    org.opencontainers.image.description="Containerized Snakemake workflow for paired-end bulk RNA-seq analysis" \
    org.opencontainers.image.licenses="MIT"

ENV HOME=/tmp
ENV TZ=UTC
ENV USER=snakemake
ENV LOGNAME=snakemake
ENV XDG_CACHE_HOME=/tmp/.cache-snakemake-user
ENV PATH="/opt/conda/envs/snakemake/bin:/opt/conda/bin:${PATH}"

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

RUN apt-get update && \
    apt-get install --yes --no-install-recommends tzdata && \
    ln -snf /usr/share/zoneinfo/Etc/UTC /etc/localtime && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /opt/workflow-source

RUN conda create --yes --strict-channel-priority --name snakemake \
        --channel conda-forge \
        --channel bioconda \
        python=3.14.10 \
        snakemake=9.27.1

# Catch a base Conda downgrade before resolving any workflow environments.
RUN set -euo pipefail; \
    conda --version; \
    snakemake --version; \
    python --version; \
    conda_version="$(conda --version | awk '{print $2}')"; \
    oldest_version="$(printf '%s\n' 24.7.1 "${conda_version}" | sort -V | head -n 1)"; \
    if [[ "${oldest_version}" != "24.7.1" ]]; then \
        echo "ERROR: Conda 24.7.1 or later is required; found ${conda_version}." >&2; \
        exit 1; \
    fi

COPY workflow/ workflow/
COPY .test/config/ .test/config/
COPY .test/data/ .test/data/
COPY .test/ref/ .test/ref/

# Pre-create every environment needed by the full test DAG, including preprint_comparison.
RUN snakemake \
        --snakefile workflow/Snakefile \
        --directory .test \
        --workflow-profile workflow/profiles/container \
        --sdm conda \
        --conda-prefix /opt/conda-envs \
        --conda-create-envs-only \
        --cores 2 \
        all preprint_comparison

# The local-FASTQ test DAG does not use the SRA or reference-download environments.
# Add an environment-only audit DAG so every workflow/envs YAML is explicitly resolved.
RUN mkdir -p /tmp/conda-env-audit && \
    python - <<'PY'
from pathlib import Path
import re

env_files = sorted(Path("workflow/envs").glob("*.yaml"))
if not env_files:
    raise SystemExit("No workflow environment YAML files were found")

audit_dir = Path("/tmp/conda-env-audit")
lines = ["rule all:", "    input:"]
lines.extend(
    f'        "{audit_dir}/markers/{env_file.stem}.done",'
    for env_file in env_files
)
for env_file in env_files:
    rule_name = re.sub(r"[^A-Za-z0-9_]", "_", env_file.stem)
    marker = audit_dir / "markers" / f"{env_file.stem}.done"
    absolute_env = Path("/opt/workflow-source") / env_file
    lines.extend(
        [
            "",
            "# Resolve this declared environment without running the rule command.",
            f"rule audit_env_{rule_name}:",
            f'    output: "{marker}"',
            f'    log: "{audit_dir}/logs/{env_file.stem}.log"',
            "    threads: 1",
            "    resources:",
            "        mem_mb=100",
            f'    conda: "{absolute_env}"',
            '    shell: "touch {output:q}"',
        ]
    )
(audit_dir / "Snakefile").write_text("\n".join(lines) + "\n")
PY
RUN snakemake \
        --snakefile /tmp/conda-env-audit/Snakefile \
        --directory /tmp/conda-env-audit \
        --sdm conda \
        --conda-prefix /opt/conda-envs \
        --conda-create-envs-only \
        --cores 2 all && \
    expected_envs="$(find workflow/envs -maxdepth 1 -type f -name '*.yaml' | wc -l)" && \
    created_envs="$(find /opt/conda-envs -mindepth 3 -maxdepth 3 -type f -path '*/conda-meta/history' | wc -l)" && \
    if [[ "${created_envs}" -lt "${expected_envs}" ]]; then \
        echo "Expected environments for ${expected_envs} YAML files; found ${created_envs}." >&2; \
        exit 1; \
    fi

RUN conda clean -afy && \
    find /opt/workflow-source -type d -name .snakemake -prune -exec rm -rf -- {} + && \
    rm -rf /opt/workflow-source/.test /tmp/.cache /tmp/.cache-snakemake-user /tmp/conda-env-audit && \
    find /tmp -mindepth 1 -maxdepth 1 -exec rm -rf -- {} + && \
    chmod 1777 /tmp && \
    chmod -R u+w,a+rX /opt/conda-envs && \
    missing_write="$(find /opt/conda-envs \( -type f -o -type d \) ! -perm -u+w -print -quit)" && \
    if [[ -n "${missing_write}" ]]; then \
        echo "Conda environment path lacks owner-write permission: ${missing_write}" >&2; \
        exit 1; \
    fi
