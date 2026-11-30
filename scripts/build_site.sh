#!/usr/bin/env bash
# Assemble the GitHub Pages site (bilinear scheme gallery) into a directory, default _site:
# site/index.html plus a copy of every results/*/data/*.scheme.txt and an index data/index.json.
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:-_site}
rm -rf -- "$out"
mkdir -p -- "$out/data"
cp site/index.html "$out/"
touch "$out/.nojekyll"
first=1
{
  echo '['
  for f in results/*/data/*.scheme.txt; do
    paper=${f#results/}; paper=${paper%%/*}
    mkdir -p -- "$out/data/$paper"
    cp -- "$f" "$out/data/$paper/"
    shape=$(sed -n 's/^shape=//p' "$f" | head -n1)
    rank=$(sed -n 's/^# rank=//p' "$f" | head -n1)
    [ -n "$rank" ] || rank=$(grep -cE '^[0-9]+:' "$f")
    field=$(sed -n 's/^# field=\([^ ]*\).*/\1/p' "$f" | head -n1)
    [ $first = 1 ] || echo ','
    first=0
    printf '{"paper":"%s","file":"%s","shape":"%s","rank":%d,"field":"%s"}' \
      "$paper" "$(basename "$f")" "$shape" "$rank" "${field:-?}"
  done
  echo
  echo ']'
} > "$out/data/index.json"
echo "built $out: $(grep -c '"file"' "$out/data/index.json") schemes"
