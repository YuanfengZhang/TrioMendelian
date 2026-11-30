#!/usr/bin/env bash
# Build the overlay only; neither pulls nor retags the running baseline.
set -euo pipefail
root=$(dirname "$(dirname "$(realpath "$0")")")
cd "$root/.."
tag=${1:?supply a fresh triomendelian:py2c-candidate-* tag}
[[ $tag =~ ^triomendelian:py2c-candidate-[a-zA-Z0-9_.-]+$ ]] || exit 2
if docker image inspect "$tag" >/dev/null 2>&1; then echo "Tag exists: $tag" >&2; exit 2; fi
base=triomendelian:vbt-barrier-stratify-c
happy=ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha
verify() { [[ $(docker image inspect "$1" --format '{{.Id}}') == "sha256:$2" ]] || { echo "Unexpected local image: $1" >&2; exit 1; }; }
verify "$base" d3520ce0cf6d563c882baf6f36b2b9f7367e8f79f83abcf1f916572f3e7a2512
verify "$happy" 264846dd08b307836a43a7e54ebb30760f3c6a30fab9d5238087ca8dcba679a6
# Use the builtin frontend and the identical overlay stages from the release
# Dockerfile. No external Dockerfile frontend or original apt stages needed.
{ printf 'ARG HAPPY_BASE\nARG NATIVE_RUNTIME\n'; sed -n '/^FROM ${HAPPY_BASE} AS py2c-builder/,$p' docker/xy-tools/Dockerfile; } |
    docker buildx build --load --pull=false --network=none -f - \
        --build-context evaluate-src=tools/trio-evaluate --build-context prepare-src=tools/stratify-prepare \
        --build-arg HAPPY_BASE="$happy" --build-arg NATIVE_RUNTIME="$base" \
        --build-arg SOURCE_DATE_EPOCH="$(git log -1 --format=%ct)" \
        --label "org.opencontainers.image.revision=$(git rev-parse HEAD)" -t "$tag" docker/xy-tools
