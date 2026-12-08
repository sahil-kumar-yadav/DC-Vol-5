"""Chapter 8 lab: arithmetic coding with exact fractions.

Standard library only.  Run:  python3 ch08_arithmetic.py
"""
import math
import random
from fractions import Fraction as F


def cum_table(probs):
    """Map symbol -> (low, high) cumulative interval."""
    table, low = {}, F(0)
    for s, p in probs.items():
        table[s] = (low, low + p)
        low += p
    return table


def encode_interval(msg, table, verbose=False):
    low, high = F(0), F(1)
    for ch in msg:
        width = high - low
        lo_s, hi_s = table[ch]
        low, high = low + width * lo_s, low + width * hi_s
        if verbose:
            print(f"  after {ch}: [{float(low):.6f}, {float(high):.6f})  width {float(high - low):.6f}")
    return low, high


def codeword(low, high):
    """Binary fraction k/2^m whose whole dyadic cell [k/2^m, (k+1)/2^m) lies in [low, high).

    m = ceil(log2(1/width)) + 1 is enough, so the code is prefix-free.
    """
    width = high - low
    m = 1
    while F(1, 2 ** m) > width / 2:
        m += 1
    k = math.ceil(low * 2 ** m)
    assert F(k + 1, 2 ** m) <= high
    return format(k, f"0{m}b"), m


def to_value(bits):
    return sum(F(int(b), 2 ** (i + 1)) for i, b in enumerate(bits))


def decode(bits, n, table):
    v = to_value(bits)
    out = []
    low, high = F(0), F(1)
    for _ in range(n):
        width = high - low
        for s, (a, b) in table.items():
            if low + width * a <= v < low + width * b:
                out.append(s)
                low, high = low + width * a, low + width * b
                break
    return "".join(out)


# ---- 1. A three-symbol model --------------------------------------------------------
probs = {"A": F(1, 2), "B": F(3, 10), "C": F(1, 5)}
table = cum_table(probs)
for s, (a, b) in table.items():
    print(f"{s}: p = {float(b - a):.2f}, interval [{float(a):.2f}, {float(b):.2f})")

# ---- 2. Step-by-step encoding of short messages --------------------------------------
for msg in ("ACB", "BAC", "AAAAA", "CCCCC"):
    print(f"message {msg}:")
    low, high = encode_interval(msg, table, verbose=True)
    code, m = codeword(low, high)
    info = -math.log2(float(high - low))
    back = decode(code, len(msg), table)
    print(f"  information {info:.3f} bit; ceil(info)+1 = {math.ceil(info) + 1}; "
          f"codeword {code} ({m} bits); decoded {back}")

# ---- 3. A skewed binary source: Huffman needs 1 bit per symbol ----------------------------
random.seed(8)
n = 200
p1 = F(1, 10)
bt = cum_table({"0": 1 - p1, "1": p1})
seq = "".join("1" if random.random() < 0.1 else "0" for _ in range(n))
low, high = encode_interval(seq, bt)
code, m = codeword(low, high)
ones = seq.count("1")
info = -(ones * math.log2(0.1) + (n - ones) * math.log2(0.9))
ent = -(0.1 * math.log2(0.1) + 0.9 * math.log2(0.9))
print(f"n = {n}, ones = {ones}")
print(f"information of this sequence: {info:.2f} bit; n H = {n * ent:.2f} bit")
print(f"arithmetic code: {m} bits ({m / n:.4f} bit/symbol); round trip ok: "
      f"{decode(code, n, bt) == seq}")
print(f"symbol-by-symbol Huffman: {n} bits (1.0000 bit/symbol)")
