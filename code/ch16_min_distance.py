"""Chapter 16 lab: minimum distance, error capability and the packing bounds.

Standard library only.  Run:  python3 ch16_min_distance.py
"""
import itertools
from math import comb, floor


def ball(n, t):
    return sum(comb(n, i) for i in range(t + 1))


# ---- 1. What d_min buys ----
print("d_min  detect  correct  correct erasures  (t errors and e erasures need 2t + e <= d_min - 1)")
for d in range(1, 8):
    print(f"{d:4d}  {d - 1:6d}  {floor((d - 1) / 2):7d}  {d - 1:16d}")

# ---- 2. Sphere-packing (Hamming) bound ----
print("sphere-packing bound: 2^k * V(n,t) <= 2^n")
for n, k, t in [(5, 2, 1), (7, 4, 1), (8, 4, 1), (15, 11, 1), (23, 12, 3), (10, 6, 1), (10, 7, 1)]:
    lhs, rhs = 2 ** k * ball(n, t), 2 ** n
    tag = "equality: perfect" if lhs == rhs else ("ok" if lhs < rhs else "IMPOSSIBLE")
    print(f"  (n,k,t) = ({n},{k},{t}): V = {ball(n, t)}, 2^k V = {lhs}, 2^n = {rhs}  {tag}")

print("largest k allowed by the packing bound")
print("   n   t=1   t=2   t=3")
for n in (7, 10, 15, 23):
    row = []
    for t in (1, 2, 3):
        k = 0
        while 2 ** (k + 1) * ball(n, t) <= 2 ** n:
            k += 1
        row.append(k)
    print(f"  {n:2d}  " + "  ".join(f"{k:4d}" for k in row))

# ---- 3. Singleton bound ----
print("Singleton bound d_min <= n - k + 1")
for n, k, d in [(7, 4, 3), (5, 2, 3), (8, 4, 4), (7, 1, 7), (7, 6, 2)]:
    print(f"  (n,k) = ({n},{k}), d_min = {d}: bound {n - k + 1}, {'meets it (MDS)' if d == n - k + 1 else 'below it'}")

# ---- 4. A perfect code checked by brute force ----
rows = [(1, 0, 0, 0, 1, 1, 0), (0, 1, 0, 0, 0, 1, 1), (0, 0, 1, 0, 1, 1, 1), (0, 0, 0, 1, 1, 0, 1)]
code = set()
for m in itertools.product((0, 1), repeat=4):
    w = tuple(sum(m[i] * rows[i][j] for i in range(4)) % 2 for j in range(7))
    code.add(w)
dmin = min(sum(a != b for a, b in zip(x, y)) for x, y in itertools.combinations(code, 2))
print(f"(7,4) code: {len(code)} words, d_min = {dmin}")
cover = {}
for c in code:
    for pos in [None] + list(range(7)):
        r = list(c)
        if pos is not None:
            r[pos] ^= 1
        cover.setdefault(tuple(r), []).append(c)
print(f"radius-1 balls cover {len(cover)} of {2 ** 7} words; "
      f"words claimed twice: {sum(1 for v in cover.values() if len(v) > 1)}")

# ---- 5. Block error probability with bounded-distance decoding ----
def pblock(n, t, p):
    return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(t + 1, n + 1))


print("block error probability = P(more than t errors) on BSC(p)")
print("  code          rate      p=0.01        p=0.001")
for name, n, k, t in [("uncoded 4 bits", 4, 4, 0), ("(7,4) t=1", 7, 4, 1), ("(15,11) t=1", 15, 11, 1),
                      ("(23,12) t=3", 23, 12, 3)]:
    print(f"  {name:<14s}{k / n:7.4f}  {pblock(n, t, 0.01):.6e}  {pblock(n, t, 0.001):.6e}")
