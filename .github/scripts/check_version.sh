#!/usr/bin/env bash
# Checks that the version in CITATION.cff matches the latest release in
# CHANGELOG.md and (optionally) a release tag such as v0.2.0.
#   bash .github/scripts/check_version.sh            # consistency only
#   bash .github/scripts/check_version.sh v0.2.0     # also compare with the tag
set -euo pipefail
cd "$(dirname "$0")/../.."

cff_ver=$(sed -n 's/^version: *//p' CITATION.cff | tr -d '"' | sed 's/^v//')
log_ver=$(sed -n 's/^## \[\([0-9][^]]*\)\].*/\1/p' CHANGELOG.md | head -n 1)

printf '%-30s %s\n' "CITATION.cff" "$cff_ver" "CHANGELOG.md (latest release)" "$log_ver"

status=0
[[ -n "$cff_ver" && "$cff_ver" == "$log_ver" ]] || status=1
if [[ $# -gt 0 ]]; then
  printf '%-30s %s\n' "Release tag" "$1"
  [[ "${1#v}" == "$cff_ver" ]] || status=1
fi

if [[ $status -ne 0 ]]; then
  echo "::error::Version numbers do not match. Update them all to the same value."
  exit 1
fi
echo "Version $cff_ver is consistent."
