"""Chapter 17 lab: linear block codes over GF(2).

Standard library only.  Run:  python3 ch17_linear_codes.py
"""
import itertools


def s(v):
    return "".join(map(str, v))


def add(a, b):
    return tuple((x + y) % 2 for x, y in zip(a, b))


def wt(a):
    return sum(a)


# ---- 1. Arithmetic in GF(2) ----
print("GF(2): addition is XOR, multiplication is AND")
for a in (0, 1):
    print("  " + "  ".join(f"{a}+{b}={(a + b) % 2}  {a}x{b}={a * b}" for b in (0, 1)))
print("  vector example: 1011 + 0110 =", s(add((1, 0, 1, 1), (0, 1, 1, 0))))

# ---- 2. A (6,3) code from three generator rows ----
G = [(1, 0, 0, 1, 1, 0), (0, 1, 0, 0, 1, 1), (0, 0, 1, 1, 0, 1)]
code = {}
for m in itertools.product((0, 1), repeat=3):
    w = tuple(sum(m[i] * G[i][j] for i in range(3)) % 2 for j in range(6))
    code[m] = w
print("message -> codeword (6,3) code")
for m, w in code.items():
    print(f"  {s(m)} -> {s(w)}   weight {wt(w)}")
words = set(code.values())
closed = all(add(a, b) in words for a in words for b in words)
print(f"closed under addition: {closed}; contains the all-zero word: {(0,) * 6 in words}")
dmin_pairs = min(sum(x != y for x, y in zip(a, b)) for a, b in itertools.combinations(words, 2))
dmin_wt = min(wt(w) for w in words if any(w))
print(f"d_min from all {len(words) * (len(words) - 1) // 2} pairs = {dmin_pairs}; "
      f"smallest non-zero weight = {dmin_wt}")
spec = {}
for w in words:
    spec[wt(w)] = spec.get(wt(w), 0) + 1
print("weight distribution:", dict(sorted(spec.items())))

# ---- 3. A set that is not linear ----
bad = {(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 1)}
for a, b in itertools.combinations(sorted(bad), 2):
    if add(a, b) not in bad:
        print(f"set {{000,011,101,111}} is not linear: {s(a)} + {s(b)} = {s(add(a, b))} is not in it")
        break
pair_d = min(sum(x != y for x, y in zip(a, b)) for a, b in itertools.combinations(bad, 2))
print(f"  its minimum weight is {min(wt(w) for w in bad if any(w))} but its minimum distance is {pair_d}")

# ---- 4. Cost of describing a code ----
print("bits needed to store the code")
for n, k in [(6, 3), (7, 4), (15, 11), (23, 12)]:
    print(f"  (n,k) = ({n},{k}): table of all words {2 ** k * n} bit, generator matrix {k * n} bit")

# ---- 5. Systematic form ----
m = (1, 0, 1)
print(f"systematic encoding of message {s(m)}: codeword {s(code[m])}, message appears in the first 3 positions: "
      f"{code[m][:3] == m}")
