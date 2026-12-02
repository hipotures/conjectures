#!/usr/bin/env bash
# Derive the exact isomorphic twin of a structured scheme file: uu <-> ut, ug <-> gt.
#
# Tensor conventions (verify.py build_tensor, identical in fmm verify-struct), indices 0-based,
# triangular entries indexed by sym_idx, general entries row-major:
#   uu: A=(i,j)  B=(j,k)  C=(i,k)          for i <= j <= k
#   ut: A=(i,k)  B=(j,k)  C=(i,j)          for i <= j <= k   (ut = triu(U1 U2^T))
#   ug: A=(i,j)  B=(j,k)  C=(i,k)          for i <= j, any k
#   gt: A=(i,k)  B=(j,k)  C=(i,j)          for i <= j, any k (gt = triu(X Z^T))
# In both pairs the tensors coincide after swapping modes A and C (same index maps, no signs), so
# every rank-one term a (x) b (x) c maps to c (x) b (x) a. Rank, ring and nnz are preserved exactly.
#
# Usage: src/scripts/iso_twin.sh <in.scheme.txt> <out.scheme.txt>
# Works on both fmm body formats ("k: tokA tokB tokC" ternary and "k: a | b | c" rational).
# Always verify the output: fmm verify-struct <op> <n> <out> and python3 verify.py <op> <n> <out>.
set -euo pipefail
in=${1:?input scheme}; out=${2:?output scheme}
[[ -e $out ]] && { echo "refusing to overwrite $out" >&2; exit 1; }
shape=$(grep -m1 '^shape=' "$in" | cut -d= -f2)
op=${shape:0:2}; n=${shape:2}
case $op in uu) twin=ut ;; ut) twin=uu ;; ug) twin=gt ;; gt) twin=ug ;;
  *) echo "no isomorphic twin defined for $op" >&2; exit 1 ;; esac
awk -v op="$op" -v twin="$twin" -v n="$n" -v src="$in" '
  /^# name=/ { sub("^# name=" op, "# name=" twin); print $0 "_isotwin"; next }
  /^# source=/ { print "# source=isomorphic twin (modes A<->C swapped, src/scripts/iso_twin.sh) of " src " [original " substr($0, 10) "]"; seen = 1; next }
  /^shape=/ {
    if (!seen) print "# source=isomorphic twin (modes A<->C swapped, src/scripts/iso_twin.sh) of " src
    print "shape=" twin n; next }
  /^[0-9]+:/ {
    k = substr($0, 1, index($0, ":")); rest = substr($0, index($0, ":") + 1)
    if (index(rest, "|") > 0) {
      m = split(rest, p, "|"); if (m != 3) { print "bad term line: " $0 > "/dev/stderr"; exit 2 }
      for (t = 1; t <= 3; t++) gsub(/^ +| +$/, "", p[t])
      print k " " p[3] " | " p[2] " | " p[1]
    } else {
      m = split(rest, p, " "); if (m != 3) { print "bad term line: " $0 > "/dev/stderr"; exit 2 }
      print k " " p[3] " " p[2] " " p[1]
    }
    next }
  { print }
' "$in" > "$out"
echo "$in ($op$n) -> $out ($twin$n)"
