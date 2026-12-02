#!/usr/bin/env python3
"""Emit the data block of lean/OctonionMM/OctR24.lean from the certificate.

The block between the lines `-- BEGIN DATA` and `-- END DATA` of the Lean module holds the
representative triples, the zero triples and the class table of the 512 -> 88 reduction
(computed by ../verify.py) and the certificate (x0, the free coordinates, packed lookup
tables and the packed rows of Y).

Usage:  python3 src/emit_lean_data.py            print the block
        python3 src/emit_lean_data.py --check    compare it with the Lean module
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import verify as V  # noqa: E402

CERT = os.path.join(HERE, '..', 'data', 'oct_r24_s3_krawczyk.cert.txt')
LEAN = os.path.join(HERE, '..', '..', '..', 'lean', 'OctonionMM', 'OctR24.lean')


def block(cert):
    S = V.load_system(cert, log=lambda *a: None)
    assert S.canonical
    reps = S.reps
    idx = {abc: k for k, abc in enumerate(reps)}
    classes = sorted((abc, k, s) for abc, (k, s) in S.cls.items())
    mask, x0num, Ynum, meta = V.read_cert(cert)
    L = []
    w = L.append
    w('/-- The 88 representative index triples (first triple of each class, in lexicographic order). -/')
    w('def reps : List (Nat × Nat × Nat) := [')
    for i in range(0, 88, 8):
        w('  ' + ', '.join('(%d, %d, %d)' % t for t in reps[i:i + 8]) + (',' if i + 8 < 88 else ']'))
    w('')
    w('/-- The 96 triples whose Brent polynomial vanishes identically. -/')
    w('def zeroTriples : List (Nat × Nat × Nat) := [')
    z = S.zero
    for i in range(0, len(z), 8):
        w('  ' + ', '.join('(%d, %d, %d)' % t for t in z[i:i + 8]) + (',' if i + 8 < len(z) else ']'))
    w('')
    w('/-- `(a, b, c, i, s)`: the Brent polynomial of `(a, b, c)` is `s` times that of `reps[i]`. -/')
    w('def classTable : List (Nat × Nat × Nat × Nat × Int) := [')
    for i in range(0, len(classes), 6):
        chunk = classes[i:i + 6]
        w('  ' + ', '.join('(%d, %d, %d, %d, %d)' % (a, b, c, k, s) for (a, b, c), k, s in chunk)
          + (',' if i + 6 < len(classes) else ']'))
    w('')
    w('/-- Certificate: `x0 = x0num / 2^26` (108 coordinates; the 20 pinned ones are exactly 0 or 1). -/')
    w('def x0num : List Int := [')
    for i in range(0, 108, 9):
        w('  ' + ', '.join(str(v) for v in x0num[i:i + 9]) + (',' if i + 9 < 108 else ']'))
    w('')
    w('/-- The 88 free coordinates (indices into the 108 parameters). -/')
    w('def freeVars : List Nat := [')
    fv = S.free
    for i in range(0, 88, 22):
        w('  ' + ', '.join(str(v) for v in fv[i:i + 22]) + (',' if i + 22 < 88 else ']'))
    w('')
    assert all(-2 ** 31 <= v < 2 ** 31 for v in x0num)
    xp = sum((v + 2 ** 31) << (32 * k) for k, v in enumerate(x0num))
    fv = list(S.free)
    pos = [fv.index(k) if k in fv else 88 for k in range(108)]
    pp = sum(p << (8 * k) for k, p in enumerate(pos))
    w('/-- `x0num` packed for constant-time lookup: digit `v` (base `2^32`) is `x0num[v] + 2^31`. -/')
    w('def x0packed : Nat :=')
    w('  ' + str(xp))
    w('')
    w('/-- Digit `v` (base `2^8`) is the position of parameter `v` in `freeVars`, `88` if pinned. -/')
    w('def posPacked : Nat :=')
    w('  ' + str(pp))
    w('')
    W, B = 24, 2 ** 23
    assert all(-B <= v < B for row in Ynum for v in row)
    def pack(row):
        N = 0
        for k, v in enumerate(row):
            N += (v + B) << (W * k)
        return N
    def unpack(N, n):
        out = []
        for _ in range(n):
            out.append((N % 2 ** W) - B)
            N //= 2 ** W
        return out
    packed = [pack(row) for row in Ynum]
    assert all(unpack(p, 88) == row for p, row in zip(packed, Ynum))
    w('/-- Row `i` of `Ynum`, packed: entry `k` is digit `k` (base `2^24`, least significant')
    w('first) minus `2^23`. -/')
    w('def Ypacked : List Nat := [')
    for i, p in enumerate(packed):
        w('  ' + str(p) + (',' if i < 87 else ']'))
    w('')
    w('/-- The `n` digits of `N` in base `2^w`, least significant first, each minus `B`. -/')
    w('def unpack (w : Nat) (B : Int) : Nat → Nat → List Int')
    w('  | 0, _ => []')
    w('  | n + 1, N => (((N % 2 ^ w : Nat) : Int) - B) :: unpack w B n (N / 2 ^ w)')
    w('')
    w('/-- Certificate: the approximate inverse `Y = Ynum / 2^16`; row `i` belongs to free')
    w('coordinate `i` (`freeVars[i]`), column `k` to equation `k`. -/')
    w('def Ynum : List (List Int) := Ypacked.map (unpack 24 (2 ^ 23) 88)')
    return '\n'.join(L) + '\n'


def main():
    text = block(CERT)
    if sys.argv[1:] == ['--check']:
        src = open(LEAN, encoding='utf-8').read()
        begin = src.index('\n', src.index('-- BEGIN DATA')) + 2
        end = src.index('\n-- END DATA')
        if src[begin:end] != text:
            sys.exit('the data block of %s differs from the certificate' % LEAN)
        print('OK: the data block of OctR24.lean is generated from the certificate')
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
