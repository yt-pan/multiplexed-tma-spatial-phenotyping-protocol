#!/usr/bin/env bash
# Run inside the locked Linux R environment.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cache="${XDG_CACHE_HOME:-$HOME/.cache}/comet-tma/R-sources"
mkdir -p "$cache"
test "$(Rscript --vanilla -e 'cat(as.character(getRversion()))')" = 4.5.3
export MAKEFLAGS="${MAKEFLAGS:--j3}"
while IFS=, read -r package version url digest; do
  [[ "$package" == package ]] && continue
  archive="$cache/${package}_${version}.tar.gz"
  if [[ ! -f "$archive" ]]; then
    curl -fLsS --retry 3 "$url" -o "$archive.part" ||
      curl -fLsS --retry 3 "https://cloud.r-project.org/src/contrib/Archive/$package/$(basename "$archive")" -o "$archive.part"
    mv "$archive.part" "$archive"
  fi
  echo "$digest  $archive" | sha256sum --check
  if ! Rscript --vanilla -e "quit(status=as.integer(!requireNamespace('$package',quietly=TRUE) || as.character(packageVersion('$package')) != as.character(package_version('$version'))))"; then
    R CMD INSTALL --no-multiarch --no-docs "$archive" </dev/null
  fi
done < "$root/docs/R-linux-sources.csv"
Rscript --vanilla -e 'library(CELESTA); library(Rmixmod); print(sessionInfo())'
