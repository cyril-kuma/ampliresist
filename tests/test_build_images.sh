#!/usr/bin/env bash
# Tests for containers/build_images.sh with a stub `docker` on PATH: no Docker,
# no network, nothing built or pushed. Checks the tag, platforms, index
# annotations (repository link on GHCR) and that the script only loads locally.
#   tests/test_build_images.sh
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }

mkdir -p "$TMP/bin"
cat > "$TMP/bin/docker" <<'STUB'
#!/usr/bin/env bash
# One line per call, one argument per field, so values with spaces stay whole.
printf '%s\t' "$@" >> "$DOCKER_LOG"; printf '\n' >> "$DOCKER_LOG"
STUB
chmod +x "$TMP/bin/docker"
export DOCKER_LOG="$TMP/calls.log"

run(){ : > "$DOCKER_LOG"; PATH="$TMP/bin:$PATH" "$HERE/containers/build_images.sh" "$@" > "$TMP/out" 2>&1; }
has(){ grep -qF -- "$1" "$DOCKER_LOG"; }   # literal match against the logged arguments
TAB=$'\t'

if run ghcr.io/cyril-kuma bedtools; then
  [ "$(wc -l < "$DOCKER_LOG")" -eq 1 ] && ok "one docker call for one env" || no "expected 1 docker call, got $(wc -l < "$DOCKER_LOG")"
  has "buildx${TAB}build${TAB}" && ok "uses docker buildx build" || no "not a buildx build: $(cat "$DOCKER_LOG")"
  has "-t${TAB}ghcr.io/cyril-kuma/ampliresist-bedtools:2.31.1${TAB}" && ok "tag matches the module container line" || no "wrong tag"
  has "--platform${TAB}linux/arm64,linux/amd64${TAB}" && ok "bedtools builds arm64 and amd64" || no "wrong bedtools platforms"
  has "--annotation${TAB}index:org.opencontainers.image.source=https://github.com/cyril-kuma/ampliresist${TAB}" \
    && ok "index annotation links the package to the repository" || no "missing index source annotation"
  has "--annotation${TAB}index:org.opencontainers.image.description=ampliresist: bedtools environment (envs/bedtools.yml)${TAB}" \
    && ok "index annotation carries the description" || no "missing index description annotation"
  has "--build-arg${TAB}ENV=bedtools${TAB}" && ok "passes the env name as ENV" || no "missing ENV build arg"
  has "${TAB}--load${TAB}" && ok "loads into the local engine" || no "missing --load"
  if has "--push" || has "${TAB}push${TAB}"; then no "script pushes"; else ok "pushes nothing"; fi
else no "build_images.sh bedtools failed: $(cat "$TMP/out")"; fi

if run ghcr.io/cyril-kuma medaka minimap2_samtools; then
  has "-t${TAB}ghcr.io/cyril-kuma/ampliresist-medaka:1.11.3${TAB}" && grep -qF -- "--platform${TAB}linux/amd64${TAB}" <<<"$(grep -F -- "ampliresist-medaka:" "$DOCKER_LOG")" \
    && ok "medaka is amd64 only" || no "medaka platform wrong"
  has "-t${TAB}ghcr.io/cyril-kuma/ampliresist-minimap2-samtools:2.31-1.25${TAB}" \
    && ok "underscore env name becomes a hyphenated image name" || no "minimap2_samtools tag wrong"
else no "build_images.sh medaka minimap2_samtools failed: $(cat "$TMP/out")"; fi

if run example.org/mirror python; then
  has "-t${TAB}example.org/mirror/ampliresist-python:3.14.10${TAB}" && ok "registry argument prefixes the tag" || no "registry prefix ignored"
  has "image.source=https://github.com/cyril-kuma/ampliresist${TAB}" && ok "source annotation kept for another registry" || no "source annotation lost"
else no "build_images.sh with another registry failed: $(cat "$TMP/out")"; fi

if run ghcr.io/cyril-kuma not_an_env; then no "unknown env accepted"
else [ ! -s "$DOCKER_LOG" ] && ok "unknown env stops before any docker call" || no "unknown env still called docker"; fi

echo "build_images: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
