"""Chapter 37 lab: a block interleaver in front of a burst-error channel, with the (7,4) Hamming code.

Channel: two-state (good/bad) Markov model.  In the good state a bit is never flipped; in the bad state it is flipped
with probability 1/2.  Standard library only.  Run:  python3 ch37_interleaving.py
"""
import random

# ---- the (7,4) Hamming code: positions 1..7, parity bits at 1, 2, 4 ----
def h_encode(d):
    c = [0] * 8
    c[3], c[5], c[6], c[7] = d
    c[1] = c[3] ^ c[5] ^ c[7]
    c[2] = c[3] ^ c[6] ^ c[7]
    c[4] = c[5] ^ c[6] ^ c[7]
    return c[1:]


def h_decode(r):
    c = [0] + list(r)
    syn = (c[1] ^ c[3] ^ c[5] ^ c[7]) + 2 * (c[2] ^ c[3] ^ c[6] ^ c[7]) + 4 * (c[4] ^ c[5] ^ c[6] ^ c[7])
    if syn:
        c[syn] ^= 1
    return [c[3], c[5], c[6], c[7]]


def s(v):
    return "".join(map(str, v))


# ---- 1. A burst of 4 consecutive channel errors, by hand ----
print("Four codewords of the (7,4) Hamming code, sent as rows of a 4 x 7 array")
data = [[1, 0, 1, 1], [0, 1, 1, 0], [1, 1, 0, 0], [0, 0, 0, 1]]
rows = [h_encode(d) for d in data]
for d, r in zip(data, rows):
    print("  data", s(d), " codeword", s(r))
# no interleaving: rows are sent one after the other; a burst hits positions 2..5 of row 1 (0-based)
seq = [b for r in rows for b in r]
rx = seq[:]
for pos in range(9, 13):
    rx[pos] ^= 1
rrows = [rx[7 * i:7 * i + 7] for i in range(4)]
print("no interleaver: burst flips channel bits 9..12 (all inside the 2nd codeword):")
for i, (d, r) in enumerate(zip(data, rrows)):
    print("  row", i, "received", s(r), " decoded", s(h_decode(r)), " correct" if h_decode(r) == d else " WRONG")
# with a 4 x 7 block interleaver: write rows, send columns
seq = [rows[i][j] for j in range(7) for i in range(4)]
rx = seq[:]
for pos in range(9, 13):
    rx[pos] ^= 1
back = [[rx[4 * j + i] for j in range(7)] for i in range(4)]
print("4 x 7 interleaver (rows written, columns sent): the same burst flips channel bits 9..12:")
for i, (d, r) in enumerate(zip(data, back)):
    print("  row", i, "received", s(r), " decoded", s(h_decode(r)), " correct" if h_decode(r) == d else " WRONG")

# ---- 2. Simulation over a burst channel ----
P_GB, P_BG, P_ERR_BAD = 0.02, 0.2, 0.5
pi_bad = P_GB / (P_GB + P_BG)
print("burst channel: P(good->bad) = %.2f, P(bad->good) = %.2f, bit flip prob in bad state = %.1f" % (P_GB, P_BG, P_ERR_BAD))
print("  fraction of time in the bad state = %.4f, mean burst length = %.1f bits, average bit error rate = %.4f"
      % (pi_bad, 1 / P_BG, pi_bad * P_ERR_BAD))
p_avg = pi_bad * P_ERR_BAD
ref = 1 - ((1 - p_avg) ** 7 + 7 * p_avg * (1 - p_avg) ** 6)
print("  for independent errors at this average rate a Hamming block would fail with probability %.4f" % ref)


def channel(nbits, rnd):
    state = 0
    flips = []
    for _ in range(nbits):
        if state == 0:
            if rnd.random() < P_GB:
                state = 1
        else:
            if rnd.random() < P_BG:
                state = 0
        flips.append(1 if state == 1 and rnd.random() < P_ERR_BAD else 0)
    return flips


rnd = random.Random(37)
NCW = 40000
print("simulation: %d codewords per row below (seed 37)" % NCW)
print("  depth D   codeword error rate   (D = 1 means no interleaver; D rows of 7 bits, sent column by column)")
for D in (1, 2, 4, 7, 14, 28):
    errs = 0
    nblocks = NCW // D
    for _ in range(nblocks):
        dat = [[rnd.randrange(2) for _ in range(4)] for _ in range(D)]
        cws = [h_encode(d) for d in dat]
        tx = [cws[i][j] for j in range(7) for i in range(D)]
        fl = channel(len(tx), rnd)
        rx = [a ^ b for a, b in zip(tx, fl)]
        for i in range(D):
            r = [rx[D * j + i] for j in range(7)]
            if h_decode(r) != dat[i]:
                errs += 1
    print(f"  {D:5d}         {errs / (nblocks * D):.4f}")
