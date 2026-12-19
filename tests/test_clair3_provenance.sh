#!/usr/bin/env bash
# Checks that the Clair3 model provenance matches what the pipeline loads.
#   tests/test_clair3_provenance.sh
# Static: reads PROVENANCE.md and PROVENANCE.sha256, the two tracked provenance files.
# If a model folder has been downloaded, its files are also checked against the
# sums; a missing folder is skipped (the weights are not in the repository).
set -uo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
DIR="$HERE/assets/references/clair3_models"
MD="$DIR/PROVENANCE.md"; SUMS="$DIR/PROVENANCE.sha256"
pass=0; fail=0
ok(){ echo "  PASS: $1"; pass=$((pass+1)); }
no(){ echo "  FAIL: $1"; fail=$((fail+1)); }
if command -v shasum >/dev/null 2>&1; then sha256(){ shasum -a 256 "$@"; }; else sha256(){ sha256sum "$@"; }; fi

# Oracle: a Clair3 2.x model folder holds two PyTorch networks, pileup.pt and
# full_alignment.pt (the layout Clair3 2.x loads and HKU publishes per model).
# A Clair3 1.x TensorFlow layout (.index / .data-*) would be the wrong answer.
required="full_alignment.pt pileup.pt"

# The models PROVENANCE.md documents (one download folder per model).
models=$(grep -oE 'clair3_models_rerio_pytorch/r1041_[a-z0-9_]+/' "$MD" \
           | sed -e 's#.*/\(r1041_[a-z0-9_]*\)/#\1#' | sort -u)
for m in r1041_e82_400bps_sup_v430 r1041_e82_400bps_sup_g615; do
  grep -qx "$m" <<<"$models" && ok "PROVENANCE.md has a download for $m" \
    || no "PROVENANCE.md has no download for $m"
done

# Every line of the checksum file is a 64-hex sum and a model/file path.
bad=$(grep -vE '^[0-9a-f]{64}  r1041_[a-z0-9_]+/[A-Za-z0-9_.]+$' "$SUMS" || true)
[ -z "$bad" ] && ok "every checksum line is '<sha256>  <model>/<file>'" \
  || no "malformed checksum lines: $bad"

# Exactly the two Clair3 2.x files for each documented model, nothing else.
expected=$(for m in $models; do for f in $required; do echo "$m/$f"; done; done | sort)
listed=$(awk '{print $2}' "$SUMS" | sort)
[ -n "$expected" ] && [ "$expected" = "$listed" ] \
  && ok "checksum file lists exactly the required files of each documented model" \
  || no "checksum file lists: $(echo $listed); expected: $(echo $expected)"

# No Clair3 1.x TensorFlow files remain (Clair3 2.x cannot load them).
grep -qE '\.index$|\.data-[0-9]+-of-[0-9]+$' "$SUMS" \
  && no "checksum file still lists TensorFlow files" \
  || ok "no TensorFlow files in the checksum file"

# Each documented URL points at a file the checksum file covers.
urls=$(grep -oE 'https://[^ )]*clair3_models_rerio_pytorch/r1041_[a-z0-9_]+/[A-Za-z0-9_.]+' "$MD" \
         | sed -e 's#.*/\(r1041_[a-z0-9_]*/[^/]*\)$#\1#' | sort -u)
[ "$urls" = "$listed" ] && ok "download commands fetch exactly the files in the checksum file" \
  || no "download commands fetch: $(echo $urls); checksum file lists: $(echo $listed)"

# The sums quoted in PROVENANCE.md agree with the checksum file.
drift=0
while read -r sum path; do
  grep -qE "^${sum}  ${path}\$" "$MD" || { no "PROVENANCE.md does not quote '$sum  $path'"; drift=1; }
done < "$SUMS"
quoted=$(grep -oE '^[0-9a-f]{64}  [^ ]+$' "$MD" | sort)
[ "$quoted" = "$(sort "$SUMS")" ] || { no "PROVENANCE.md quotes sums the checksum file does not have"; drift=1; }
[ "$drift" -eq 0 ] && ok "PROVENANCE.md and PROVENANCE.sha256 carry the same sums"

# Downloaded models, if present: verify the files against the sums.
for m in $models; do
  if [ ! -d "$DIR/$m" ]; then echo "  SKIP: $m not downloaded"; continue; fi
  if ( cd "$DIR" && grep " $m/" "$SUMS" | sha256 -c - >/dev/null 2>&1 ); then
    ok "downloaded $m matches its sums"
  else no "downloaded $m does not match PROVENANCE.sha256"; fi
done

echo "TOTAL: $pass passed, $fail failed"; [ "$fail" -eq 0 ]
