"""Chapter 3 lab: entropy, its maximum, the extended source and grouping.

Standard library only.  Run:  python3 ch03_entropy.py
"""
import math
import random
from collections import Counter


def entropy(probs):
    """Entropy in bits; terms with p = 0 contribute 0."""
    return 0.0 - sum(p * math.log2(p) for p in probs if p > 0)


# ---- 1. Entropies of familiar sources ----------------------------------
print("fair coin           :", f"{entropy([0.5, 0.5]):.4f}")
print("coin, P(heads)=0.1  :", f"{entropy([0.1, 0.9]):.4f}")
print("fair die            :", f"{entropy([1 / 6] * 6):.4f}", " log2(6) =", f"{math.log2(6):.4f}")
loaded = [0.5] + [0.1] * 5
print("loaded die (0.5, 5 x 0.1):", f"{entropy(loaded):.4f}")
print("weather source      :", f"{entropy([1 / 2, 1 / 4, 1 / 8, 1 / 8]):.4f}")
print("certain outcome     :", f"{entropy([1.0]):.4f}")

# ---- 2. The binary entropy function ------------------------------------
print("p      H(p)")
for p in (0.01, 0.05, 0.1, 0.2, 0.3, 0.5):
    print(f"{p:<5g}  {entropy([p, 1 - p]):.4f}")

lo, hi = 1e-9, 0.5
for _ in range(60):
    mid = (lo + hi) / 2
    if entropy([mid, 1 - mid]) < 0.5:
        lo = mid
    else:
        hi = mid
print(f"H(p) = 0.5 bit at p = {lo:.4f}")
print("slope log2((1-p)/p) at p = 0.1, 0.5, 0.9:",
      ", ".join(f"{math.log2((1 - p) / p):+.3f}" for p in (0.1, 0.5, 0.9)))

# ---- 3. Entropy never exceeds log2(M) ----------------------------------
random.seed(3)
best = 0.0
for _ in range(20000):
    w = [random.random() for _ in range(4)]
    s = sum(w)
    best = max(best, entropy([x / s for x in w]))
print(f"20000 random 4-outcome distributions: largest entropy {best:.4f} (limit 2)")

# ---- 4. The extended source: H(X^n) = n H(X) ---------------------------
q = [0.1, 0.9]
for n in (1, 2, 3):
    probs = [1.0]
    for _ in range(n):
        probs = [a * b for a in probs for b in q]
    print(f"n = {n}: {len(probs)} sequences, H = {entropy(probs):.4f}, n H(X) = {n * entropy(q):.4f}")
print("pair probabilities for n = 2:", ", ".join(f"{a * b:.2f}" for a in q for b in q))

# ---- 5. Grouping -------------------------------------------------------
three = [1 / 2, 1 / 3, 1 / 6]
two_step = entropy([1 / 2, 1 / 2]) + 0.5 * entropy([2 / 3, 1 / 3])
print(f"H(1/2, 1/3, 1/6) = {entropy(three):.4f}; grouped: 1 + 0.5 H(2/3,1/3) = {two_step:.4f}")

# ---- 6. Entropy of letters in a sample of English ----------------------
text = ("information theory measures how much surprise a message carries and "
        "how many bits are needed to describe it. a source that is predictable "
        "needs few bits, while a source whose symbols are all equally likely "
        "needs the most. noise on a channel corrupts some of the bits, and "
        "error correcting codes add a little structure so that the receiver "
        "can repair the damage and recover the original message exactly.")
letters = [c for c in text if c.isalpha()]
cnt = Counter(letters)
freq = [v / len(letters) for v in cnt.values()]
print(f"{len(letters)} letters, {len(cnt)} distinct; H(letters) = {entropy(freq):.3f} bit;"
      f" log2(26) = {math.log2(26):.3f}")
top = cnt.most_common(3)
print("most common:", ", ".join(f"{c} {v / len(letters):.3f}" for c, v in top))

# ---- 7. Units ----------------------------------------------------------
h = entropy([0.1, 0.9])
print(f"H = {h:.4f} bit = {h * math.log(2):.4f} nat")
