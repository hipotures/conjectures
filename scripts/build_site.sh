#!/usr/bin/env bash
# Assemble the GitHub Pages site into a directory, default _site. The scheme gallery moved to
# https://hipotures.github.io/machina-visualis/; site/index.html only redirects there, keeping
# links of the form https://hipotures.github.io/conjectures/#<paper>/<scheme> working.
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:-_site}
rm -rf -- "$out"
mkdir -p -- "$out"
cp site/index.html "$out/"
touch "$out/.nojekyll"
echo "built $out (redirect to machina-visualis)"
