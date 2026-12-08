"""Chapter 1 lab: why information theory is needed.

Two questions: how few bits describe a source, and how reliably can bits
cross a noisy channel?  Standard library only.  Run:  python3 ch01_why_info_theory.py
"""
import math
import random


def h2(p):
    """Binary entropy in bits."""
    if p in (0.0, 1.0):
        return 0.0
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)


# ---- 1. Efficiency: a four-state weather source ------------------------
probs = [1 / 2, 1 / 4, 1 / 8, 1 / 8]
H = -sum(p * math.log2(p) for p in probs)
print(f"entropy of the weather source = {H:.3f} bit/report; fixed code = 2 bit/report")
print(f"1000 reports: fixed code {2 * 1000} bit, entropy limit {H * 1000:.0f} bit")

# ---- 2. Reliability: a binary symmetric channel with p = 0.1 -----------
p = 0.1
random.seed(1)
n_bits = 1000
flips = sum(1 for _ in range(n_bits) if random.random() < p)
print(f"BSC p = {p}: {n_bits} bits sent uncoded, expected errors {p * n_bits:.0f}, "
      f"simulated {flips}")

# ---- 3. Repetition codes: reliability bought with rate -----------------
def rep_error(n, p):
    """Exact error probability of an n-fold repetition code, majority vote (n odd)."""
    return sum(math.comb(n, k) * p ** k * (1 - p) ** (n - k)
               for k in range((n + 1) // 2, n + 1))


random.seed(2)
trials = 200000
print("n  rate=1/n  exact Pe     simulated Pe")
for n in (1, 3, 5, 7, 9, 11):
    errs = 0
    for _ in range(trials):
        wrong = sum(1 for _ in range(n) if random.random() < p)
        if wrong > n // 2:
            errs += 1
    print(f"{n:<2d} {1 / n:8.4f}  {rep_error(n, p):.6f}   {errs / trials:.6f}")

# ---- 4. The limit Shannon proved: capacity of the BSC ------------------
C = 1 - h2(p)
print(f"capacity of BSC(0.1) = 1 - H(0.1) = {C:.4f} bit per channel use")
n_needed = next(n for n in range(1, 100, 2) if rep_error(n, p) < 1e-3)
print(f"smallest odd n with Pe < 1e-3: n = {n_needed}, rate {1 / n_needed:.4f}, "
      f"Pe = {rep_error(n_needed, p):.6f}")
print(f"capacity is {C / (1 / n_needed):.2f} times that rate")
print(f"1000 message bits need {int(1000 / (1 / n_needed))} channel uses with repetition,")
print(f"but about {1000 / C:.0f} uses at the best possible rate")

# ---- 5. What a given p means in decibels (Volume 2: BER = Q(sqrt(SNR))) ------
def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


def Q_inverse(y):
    lo, hi = 0.0, 10.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if Q(mid) > y else (lo, mid)
    return (lo + hi) / 2


for target in (0.1, 1e-3):
    x = Q_inverse(target)
    print(f"BER {target:g}: Q argument {x:.3f}, SNR {x * x:.3f} = "
          f"{10 * math.log10(x * x):.2f} dB")
