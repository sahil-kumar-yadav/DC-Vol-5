"""Chapter 2 lab: self-information, units, and pointwise mutual information.

Standard library only.  Run:  python3 ch02_self_information.py
"""
import math


def info(p):
    """Self-information of an outcome of probability p, in bits."""
    return 0.0 - math.log2(p)


# ---- 1. Self-information of familiar events ----------------------------
print("event                         p            I (bit)")
events = [
    ("certain event", 1.0),
    ("fair coin shows heads", 1 / 2),
    ("fair die shows a 2", 1 / 6),
    ("one named card from 52", 1 / 52),
    ("one named 8-bit pattern", 1 / 2 ** 8),
    ("6-from-49 lottery jackpot", 1 / math.comb(49, 6)),
    ("biased coin: heads, p=0.1", 0.1),
    ("biased coin: tails, p=0.9", 0.9),
]
for name, p in events:
    print(f"{name:<28s} {p:<12.4g} {info(p):8.3f}")
print("C(49,6) =", math.comb(49, 6))

# ---- 2. Additivity for independent events ------------------------------
print("two dice both show a 2: I =", f"{info(1 / 36):.3f}",
      " 2 x I(one die) =", f"{2 * info(1 / 6):.3f}")

# ---- 3. Units ----------------------------------------------------------
x = info(0.1)
print(f"I(0.1) = {x:.4f} bit = {x * math.log(2):.4f} nat = {x * math.log10(2):.4f} hartley")
print(f"1 nat = {1 / math.log(2):.4f} bit; 1 hartley = {math.log2(10):.4f} bit")

# ---- 4. Twenty questions -----------------------------------------------
for m in (8, 1000):
    print(f"1 of {m} equally likely: I = {math.log2(m):.3f} bit,"
          f" yes/no questions needed = {math.ceil(math.log2(m))}")

# ---- 5. Information in the noise: errors on a BSC with p = 0.1 ---------
p, n = 0.1, 8
for k in (0, 1, 2, 8):
    pk = math.comb(n, k) * p ** k * (1 - p) ** (n - k)
    print(f"k = {k} errors in {n} bits: P = {pk:.4g}, I = {info(pk):.3f} bit")

# ---- 6. Conditional self-information and pointwise mutual information --
# BSC, p = 0.1, equiprobable input: P(y=1) = 0.5
print("received 1 after sending 1: I(y|x) =", f"{info(0.9):.3f}",
      " I(y) =", f"{info(0.5):.3f}", " i(x;y) =", f"{math.log2(0.9 / 0.5):.3f}")
print("received 1 after sending 0: I(y|x) =", f"{info(0.1):.3f}",
      " I(y) =", f"{info(0.5):.3f}", " i(x;y) =", f"{math.log2(0.1 / 0.5):.3f}")

# ---- 7. The weather source from Chapter 1 ------------------------------
for name, p in (("sunny", 1 / 2), ("cloudy", 1 / 4), ("rainy", 1 / 8), ("stormy", 1 / 8)):
    print(f"{name:<7s} p = {p:<6g} I = {info(p):.0f} bit")
