#!/usr/bin/env bash
# Build the per-tool images locally from envs/*.yml. Pushes nothing.
# Usage: [BUILDER=<buildx builder>] [PLATFORM=<platform>] containers/build_images.sh [registry] [env ...]
#   (default: all envs; builder desktop-linux; linux/arm64 + linux/amd64)
# On Linux without Docker Desktop: BUILDER=default PLATFORM=linux/amd64 (one native platform,
# so no QEMU emulation and no multi-platform image store are needed).
# Tags must match the container lines in modules/local/*.nf.
set -euo pipefail
cd "$(dirname "$0")/.."
reg=${1:-ghcr.io/cyril-kuma}; shift || true
SOURCE=https://github.com/cyril-kuma/ampliresist
declare_tag() {   # env -> tag (primary tool version)
  case $1 in
    bedtools) echo 2.31.1 ;;  clair3) echo 2.0.6 ;;  freebayes) echo 1.3.10 ;;
    htslib) echo 1.25 ;;  medaka) echo 1.11.3 ;;  minimap2_samtools) echo 2.31-1.25 ;;
    nanoplot) echo 1.48.0 ;;  pycoqc) echo 2.5.2 ;;  python) echo 3.14.10 ;;  r_analysis) echo 4.5.3 ;;
    *) echo "unknown env $1" >&2; exit 1 ;;
  esac
}
platforms() {     # medaka 1.11.3 and pycoQC 2.5.2 exist for linux-64 only
  case $1 in medaka|pycoqc) echo linux/amd64 ;; *) echo "${PLATFORM:-linux/arm64,linux/amd64}" ;; esac
}
envs=("$@"); [ ${#envs[@]} -gt 0 ] || envs=(bedtools clair3 freebayes htslib medaka minimap2_samtools nanoplot pycoqc python r_analysis)
for e in "${envs[@]}"; do
  img="$reg/ampliresist-${e//_/-}:$(declare_tag "$e")"
  echo "== $img ($(platforms "$e"))"
  # Index annotations: on GHCR the per-platform LABELs in Dockerfile.tool alone did
  # not link the multi-platform packages to the repository. Multi-platform builds only:
  # a single-platform build may have no index (no attestations), and BuildKit then fails
  # with "index annotations not supported for single platform export".
  annotations=()
  case $(platforms "$e") in *,*) annotations=(
    --annotation "index:org.opencontainers.image.source=$SOURCE"
    --annotation "index:org.opencontainers.image.description=ampliresist: $e environment (envs/$e.yml)") ;;
  esac
  # ${a[@]+...}: an empty array is an "unbound variable" under set -u in macOS bash 3.2
  docker buildx build --builder "${BUILDER:-desktop-linux}" --platform "$(platforms "$e")" --build-arg ENV="$e" \
    ${annotations[@]+"${annotations[@]}"} \
    -f containers/Dockerfile.tool -t "$img" --load .
done
