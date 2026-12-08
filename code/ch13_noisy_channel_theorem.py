"""Chapter 13 lab: the noisy channel coding theorem on a binary symmetric channel.

Standard library only.  Run:  python3 ch13_noisy_channel_theorem.py
"""
import math
import random
from fractions import Fraction
from math import comb


def log2(x):
    return math.log(x, 2)


def Hb(p):
    return -p * log2(p) - (1 - p) * log2(1 - p)


P = Fraction(1, 10)       # BSC crossover probability 0.1
C = 1 - Hb(0.1)
print(f"BSC(0.1): C = {C:.4f} bit per use")


def sci(f):
    """Format a Fraction in scientific notation, even below the float range."""
    if f == 0:
        return "0"
    num, den = f.numerator, f.denominator
    e = len(str(num)) - len(str(den))
    m = Fraction(num, den) / Fraction(10) ** e if abs(e) < 300 else None
    if m is None:
        lg = (math.log10(num) if num < 10 ** 300 else len(str(num)) - 1) - \
             (math.log10(den) if den < 10 ** 300 else len(str(den)) - 1)
        e = math.floor(lg)
        return f"1e{e}"
    if m >= 10:
        m, e = m / 10, e + 1
    if m < 1:
        m, e = m * 10, e - 1
    return f"{float(m):.1f}e{e:+d}"


# ---- 1. Random-coding bound ------------------------------------------------------
def rc_bound(n, R):
    """Union bound for a random code with M = 2^(round(nR)) words, minimum-distance
    decoding with a threshold r: Pe <= P(noise weight > r) + (M-1) V(r) / 2^n."""
    M = 2 ** round(n * R)
    num = [comb(n, k) * 9 ** (n - k) for k in range(n + 1)]   # times 1/10^n
    tail = sum(num)
    v = 0
    best = Fraction(1)
    for r in range(n + 1):
        tail -= num[r]
        v += comb(n, r)
        b = Fraction(tail, 10 ** n) + Fraction((M - 1) * v, 2 ** n)
        if b < best:
            best = b
    return best


print("Random-coding union bound on the error probability (BSC 0.1, C = 0.531)")
print("   n      R=0.3        R=0.5        R=0.6")
for n in (50, 100, 200, 400, 800):
    print(f"  {n:<4}  " + "   ".join(f"{sci(rc_bound(n, R)):<11}" for R in (0.3, 0.5, 0.6)))

# ---- 2. A real random code, simulated ----------------------------------------------
print("Simulated random codes, BSC(0.05), R = 1/3, minimum-distance decoding")
random.seed(13)
p = 0.05
trials = 3000
for n in (6, 12, 18, 24, 30):
    k = n // 3
    M = 2 ** k
    wrong = 0.0
    for _ in range(trials):
        words = [random.getrandbits(n) for _ in range(M)]
        sent = random.randrange(M)
        noise = sum(1 << i for i in range(n) if random.random() < p)
        y = words[sent] ^ noise
        d = [bin(w ^ y).count("1") for w in words]
        dmin = min(d)
        ties = d.count(dmin)
        if d[sent] == dmin:
            wrong += 1 - 1 / ties
        else:
            wrong += 1
    print(f"  n = {n:<3} M = {M:<5} block error rate = {wrong / trials:.4f}")

# ---- 3. Why it works: sphere sizes against 2^(n Hb(p)) ------------------------------
print("Noise sphere of radius np (p = 0.1): (1/n) log2 V against Hb(0.1) = %.4f" % Hb(0.1))
for n in (20, 50, 100, 200, 500, 1000):
    r = n // 10
    v = sum(comb(n, k) for k in range(r + 1))
    print(f"  n = {n:<5} (1/n) log2 V = {log2(v) / n:.4f}")

# ---- 4. The converse: Fano's bound ---------------------------------------------------
print("Fano converse: Pe >= 1 - C/R - 1/(nR)   (C = %.4f)" % C)
print("   n      R=0.6    R=0.8    R=1.0")
for n in (50, 100, 200, 400, 800):
    row = []
    for R in (0.6, 0.8, 1.0):
        row.append(max(0.0, 1 - C / R - 1 / (n * R)))
    print(f"  {n:<4}  " + "   ".join(f"{v:.4f}" for v in row))

# ---- 5. Separation: weather source over a noisy channel --------------------------------
H_src = 1.75
print(f"weather source: {H_src} bit/report; BSC(0.1) carries {C:.4f} bit/use")
print(f"  at least {H_src / C:.2f} channel uses per report (a fixed 2-bit code needs "
      f"{2 / C:.2f})")
