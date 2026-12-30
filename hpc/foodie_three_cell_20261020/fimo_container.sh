#!/usr/bin/env bash
set -euo pipefail
exec /usr/bin/singularity exec --cleanenv --bind /__vartfbridge__/mount:/__vartfbridge__/mount \
    /__vartfbridge__/shared/TFBS_calling_benchmarking/docker_images/biotools_docker.sif \
    fimo "$@"
