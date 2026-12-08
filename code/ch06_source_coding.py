"""Chapter 6 lab: Kraft inequality, the entropy bound and typical sequences.

Standard library only.  Run:  python3 ch06_source_coding.py
"""
import math


def H(probs):
    return 0.0 - sum(p * math.log2(p) for p in probs if p > 0)


# ---- 1. Kraft sums -----------------------------------------------------
for lengths in ([1, 2, 3, 3], [1, 1, 2], [2, 2, 2, 3, 3], [2, 2, 3, 4]):
    k = sum(2.0 ** -l for l in lengths)
    verdict = "a prefix code exists" if k <= 1 else "no prefix code exists"
    print(f"lengths {lengths}: Kraft sum = {k:.4f}  -> {verdict}")

# ---- 2. Shannon code lengths for a four-symbol source ------------------
for probs in ([0.5, 0.25, 0.125, 0.125], [0.4, 0.3, 0.2, 0.1]):
    lengths = [math.ceil(-math.log2(p) - 1e-12) for p in probs]
    L = sum(p * l for p, l in zip(probs, lengths))
    h = H(probs)
    print(f"p = {probs}")
    print(f"  lengths {lengths}, Kraft sum {sum(2.0 ** -l for l in lengths):.4f}")
    print(f"  H = {h:.4f}, L = {L:.4f}, H <= L < H+1: {h <= L < h + 1}")

# ---- 3. Blocks of n symbols from P(1) = 0.1 ----------------------------
p = 0.1
h = H([p, 1 - p])
print(f"single-symbol entropy H = {h:.4f}")
print("n   L_n/n    H + 1/n")
for n in (1, 2, 3, 4, 6, 8, 12, 16, 20):
    ln = 0.0
    for k in range(n + 1):
        pr = p ** k * (1 - p) ** (n - k)
        ln += math.comb(n, k) * pr * math.ceil(-math.log2(pr) - 1e-12)
    print(f"{n:<3d} {ln / n:.4f}   {h + 1 / n:.4f}")

# ---- 4. Typical sequences: P(1) = 0.1, window of two standard deviations
def log2_comb(n, k):
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) / math.log(2)


print("n      k window      mass     log2(count)/n   (H = %.4f)" % h)
for n in (100, 1000, 10000):
    sd = math.sqrt(n * p * (1 - p))
    lo, hi = round(n * p - 2 * sd), round(n * p + 2 * sd)
    mass, count = 0.0, 0.0
    for k in range(lo, hi + 1):
        lp = log2_comb(n, k) + k * math.log2(p) + (n - k) * math.log2(1 - p)
        mass += 2.0 ** lp
        count += 2.0 ** (log2_comb(n, k) - n * h)  # count measured in units of 2^(n H)
    print(f"{n:<6d} {lo:>5d}..{hi:<5d}   {mass:.4f}   {(n * h + math.log2(count)) / n:.4f}")
n = 100
print(f"n = {n}: n H = {n * h:.2f} bit, so about 2^{n * h:.1f} typical sequences of 2^{n}")
print(f"one sequence with k = 10 ones has probability 2^-{-math.log2(p ** 10 * (1 - p) ** 90):.2f}")
print(f"all-zero sequence: probability 2^-{-math.log2((1 - p) ** n):.2f},"
      f" total probability of k = 0 is {(1 - p) ** n:.2e}")

# ---- 5. Savings on 1000 weather reports (Chapter 1 source) -------------
hw = H([0.5, 0.25, 0.125, 0.125])
print(f"1000 weather reports: fixed code 2000 bit; entropy bound {1000 * hw:.0f} bit")
