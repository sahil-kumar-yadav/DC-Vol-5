"""Chapter 14 lab: redundancy, parity checks and error detection.

Standard library only.  Run:  python3 ch14_redundancy.py
"""
import itertools
import math
import random
from math import comb


def pe_rep(n, p):
    """Majority-vote error probability of the n-fold repetition code, n odd."""
    return sum(comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range((n + 1) // 2, n + 1))


# ---- 1. Repetition code: reliability costs rate ----
p = 0.1
print("repetition code on BSC(0.1)")
for n in (1, 3, 5, 7, 9):
    print(f"  n = {n}  rate = {1 / n:.4f}  Pe = {pe_rep(n, p):.6f}")

# ---- 2. One parity bit: detect, do not correct ----
n = 8
p = 0.01
undetected = sum(comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range(2, n + 1, 2))
uncoded = 1 - (1 - p) ** 7
print("single parity check, 7 data bits + 1 parity bit, p = 0.01")
print(f"  P(word has an error, uncoded 7 bits) = {uncoded:.6f}")
print(f"  P(error NOT detected, 8-bit word)    = {undetected:.6f}")
random.seed(14)
trials, missed, flagged = 200000, 0, 0
for _ in range(trials):
    flips = sum(1 for _ in range(n) if random.random() < p)
    if flips:
        if flips % 2:
            flagged += 1
        else:
            missed += 1
print(f"  simulated: detected {flagged / trials:.6f}, missed {missed / trials:.6f}")

# ---- 3. Two-dimensional parity: 3 x 3 data bits, 16 coded bits ----
def encode2d(d):
    """d is a list of 9 bits (row by row); returns 16 bits as a 4 x 4 grid."""
    g = [[d[3 * r + c] for c in range(3)] for r in range(3)]
    for r in range(3):
        g[r].append(sum(g[r]) % 2)
    g.append([sum(g[r][c] for r in range(3)) % 2 for c in range(4)])
    return g


def flat(g):
    return [b for row in g for b in row]


data = [1, 1, 0, 0, 1, 1, 1, 0, 0]
g = encode2d(data)
print("2D parity of data 110 011 100:")
for row in g:
    print("  " + " ".join(map(str, row)))
r = [row[:] for row in g]
r[1][2] ^= 1
bad_rows = [i for i in range(4) if sum(r[i]) % 2]
bad_cols = [j for j in range(4) if sum(r[i][j] for i in range(4)) % 2]
print(f"  flip bit (row 1, col 2): failing rows {bad_rows}, failing columns {bad_cols} -> corrected")

words = [flat(encode2d(list(b))) for b in itertools.product((0, 1), repeat=9)]
dmin = min(sum(w) for w in words if any(w))
print(f"  codewords: {len(words)}, rate = 9/16 = {9 / 16:.4f}, minimum weight (= d_min) = {dmin}")


def check(rcv):
    gg = [rcv[4 * i:4 * i + 4] for i in range(4)]
    return [i for i in range(4) if sum(gg[i]) % 2], [j for j in range(4) if sum(gg[i][j] for i in range(4)) % 2]


base = words[37]
res = {}
for k in (1, 2, 3, 4):
    ok = 0
    tot = 0
    for pos in itertools.combinations(range(16), k):
        w = base[:]
        for q in pos:
            w[q] ^= 1
        rows, cols = check(w)
        tot += 1
        if rows or cols:
            ok += 1
    res[k] = (ok, tot)
for k, (ok, tot) in res.items():
    print(f"  {k} errors: {ok} of {tot} patterns detected")

# ---- 4. Detection plus retransmission (ARQ) ----
pbit, L = 1e-3, 1000
ok = (1 - pbit) ** L
print(f"packet of {L} bits, bit error probability {pbit}: P(no error) = {ok:.4f}")
print(f"  expected transmissions per packet with perfect error detection = {1 / ok:.3f}")
