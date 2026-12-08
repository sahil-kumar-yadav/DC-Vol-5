"""Chapter 15 lab: Hamming distance, weight, and the distance structure of a small code.

Standard library only.  Run:  python3 ch15_hamming_distance.py
"""
import itertools



def dist(a, b):
    return sum(x != y for x, y in zip(a, b))


def weight(a):
    return sum(a)


def xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def s(a):
    return "".join(map(str, a))


# ---- 1. Distance between words ----
pairs = [("10110", "11100"), ("0000000", "1111111"), ("1010", "1010"), ("0110", "1001")]
for a, b in pairs:
    A = tuple(int(c) for c in a)
    B = tuple(int(c) for c in b)
    print(f"d({a}, {b}) = {dist(A, B)}   (weight of the XOR {s(xor(A, B))} is {weight(xor(A, B))})")

# ---- 2. The metric properties, checked on all 4-bit words ----
words = list(itertools.product((0, 1), repeat=4))
sym = all(dist(a, b) == dist(b, a) for a in words for b in words)
zero = all((dist(a, b) == 0) == (a == b) for a in words for b in words)
tri = all(dist(a, c) <= dist(a, b) + dist(b, c) for a in words for b in words for c in words)
print(f"all 4-bit words: symmetric {sym}, zero only for equal words {zero}, triangle inequality {tri}")
print("number of 4-bit words at distance k from 0000:",
      [sum(1 for w in words if dist(w, (0,) * 4) == k) for k in range(5)])

# ---- 3. A small code: the (5,2) code ----
code = [(0, 0, 0, 0, 0), (1, 0, 1, 1, 0), (0, 1, 0, 1, 1), (1, 1, 1, 0, 1)]
print("code words:", " ".join(s(c) for c in code))
print("distance table:")
print("        " + "  ".join(s(c) for c in code))
for a in code:
    print(s(a) + "   " + "  ".join(f"{dist(a, b):5d}" for b in code))
dmin = min(dist(a, b) for a, b in itertools.combinations(code, 2))
print(f"minimum distance d_min = {dmin}")

# ---- 4. Nearest-codeword decoding ----
print("nearest-codeword decoding of every received word that is a single error from 10110:")
sent = code[1]
for i in range(5):
    r = list(sent)
    r[i] ^= 1
    r = tuple(r)
    ds = [dist(r, c) for c in code]
    best = [s(c) for c, d in zip(code, ds) if d == min(ds)]
    print(f"  flip position {i}: received {s(r)}, distances {ds}, nearest {best}")
print("two errors: bits 0 and 2 of 10110 flipped")
r = (0, 0, 0, 1, 0)
ds = [dist(r, c) for c in code]
print(f"  received {s(r)}: distances {ds}; nearest {[s(c) for c, d in zip(code, ds) if d == min(ds)]}")
print("  the decoder picks the wrong word: two errors exceed what d_min = 3 can correct")
print("two errors that a distance-3 code can still detect: bits 0 and 1 of 10110 flipped")
r = (0, 1, 1, 1, 0)
print(f"  received {s(r)} is a codeword: {r in code}; distances {[dist(r, c) for c in code]}")

# ---- 5. Balls ----
from math import comb
print("size of the Hamming ball of radius t in 7-bit space:")
for t in range(4):
    print(f"  t = {t}: {sum(comb(7, k) for k in range(t + 1))} words")
