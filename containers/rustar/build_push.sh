#!/bin/bash
# Build, check and push BRAKER4's rustar image (rnaseq_aligner = rustar).
# Needs Docker and `docker login` for the gaiusaugustus account.
#
#   containers/rustar/build_push.sh          build and check only
#   containers/rustar/build_push.sh --push   build, check and push
#
# A tag is never reused: a new rustar commit or samtools version gets a new
# TAG here, a new ARG in the Dockerfile, and a new default rustar_image in
# the Snakefile (_container_defaults) and rules/common.smk (RUSTAR_CONTAINER).

set -euo pipefail

IMAGE=gaiusaugustus/rustar
TAG=0.2.0-32fbbc1
COMMIT_SHORT=32fbbc1

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

echo "[$(date)] Building $IMAGE:$TAG"
docker build -t "$IMAGE:$TAG" "$SCRIPT_DIR"

echo "[$(date)] Checking $IMAGE:$TAG"
docker run --rm "$IMAGE:$TAG" rustar-aligner --version | tee /dev/stderr | grep -q "$COMMIT_SHORT"
docker run --rm "$IMAGE:$TAG" samtools --version | head -1
docker run --rm "$IMAGE:$TAG" ls /usr/share/doc/rustar-aligner/THIRD_PARTY_LICENSES.md

if [ "${1:-}" = "--push" ]; then
    echo "[$(date)] Pushing $IMAGE:$TAG"
    docker push "$IMAGE:$TAG"
    echo "[$(date)] Done. Singularity: singularity pull rustar.sif docker://$IMAGE:$TAG"
else
    echo "[$(date)] Built and checked; not pushed (use --push)."
fi
