#!/usr/bin/env bash
# Restrict a scheme of a packed-symmetric format (st, wt, ut, uu: all three modes indexed by the pairs
# i <= j of an N x N matrix) to size N-1 by deleting index M.
#
# usage: src/scripts/restrict_index.sh OP N M SCHEME > OUT.scheme.txt
#        fmm verify-struct OP $((N-1)) OUT.scheme.txt
#
# Coordinates (i, j) with i == M or j == M are dropped in every mode, the remaining ones are re-packed
# for size N-1, and terms with a zero factor are removed. Setting those input variables to zero and
# dropping those outputs maps the OP(N) tensor onto the OP(N-1) tensor, so the result is a valid
# OP(N-1) scheme whose rank is the number of surviving terms. A scheme whose rank drops to the best
# known OP(N-1) rank at every step is a "tower" (example: st6_r56_q.scheme.txt -> 35, 20, 10, 4).
# Accepts fmm ZT text (+,-,0 strings) and fmm rational text (comma-separated, factors split by '|').
set -euo pipefail
[ $# -eq 4 ] || { echo "usage: $0 OP N M SCHEME" >&2; exit 2; }
op=$1 n=$2 m=$3 f=$4
case "$op" in st|wt|ut|uu) ;; *) echo "$0: OP must be st, wt, ut or uu" >&2; exit 2 ;; esac
[ "$n" -ge 2 ] && [ "$m" -ge 0 ] && [ "$m" -lt "$n" ] || { echo "$0: need N >= 2 and 0 <= M < N" >&2; exit 2; }
awk -v op="$op" -v n="$n" -v m="$m" -v src="$(basename "$f")" '
function sym(lo, hi, N) { return lo * (2 * N - lo - 1) / 2 + hi }
BEGIN {
  for (lo = 0; lo < n; lo++) for (hi = lo; hi < n; hi++) {
    p = sym(lo, hi, n)
    if (lo == m || hi == m) newpos[p] = -1
    else newpos[p] = sym(lo - (lo > m), hi - (hi > m), n - 1)
  }
  s2 = (n - 1) * n / 2; out = 0
}
/^# (name|rank|source)=/ { next }
/^shape=/ { print "# source=restriction of " src " (index " m " of " n " deleted, src/scripts/restrict_index.sh)"; print "shape=" op (n - 1); next }
/^[0-9]+: / {
  line = $0; sub(/^[0-9]+: */, "", line)
  rational = (line ~ /\|/)
  if (rational) nf = split(line, F, /\|/); else nf = split(line, F, " ")
  if (nf != 3) { print "bad term line: " $0 > "/dev/stderr"; exit 1 }
  ok = 1; res = ""
  for (d = 1; d <= 3; d++) {
    for (q = 0; q < s2; q++) V[q] = "0"
    if (rational) k = split(F[d], C, ","); else { k = length(F[d]); for (p = 1; p <= k; p++) C[p] = substr(F[d], p, 1) }
    alive = 0
    for (p = 1; p <= k; p++) {
      c = C[p]; gsub(/ /, "", c); np = newpos[p - 1]
      if (np >= 0) { V[np] = c; if (c != "0") alive = 1 }
    }
    if (!alive) ok = 0
    fs = V[0]; for (q = 1; q < s2; q++) fs = fs (rational ? "," : "") V[q]
    res = res (d > 1 ? (rational ? " | " : " ") : "") fs
  }
  if (ok) print out++ ": " res
  next
}
{ print }
' "$f"
