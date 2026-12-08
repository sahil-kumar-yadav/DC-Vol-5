"""Chapter 5 lab: mutual information.

Standard library only.  Run:  python3 ch05_mutual_information.py
"""
import math
import random


def H(probs):
    return 0.0 - sum(p * math.log2(p) for p in probs if p > 0)


def marginals(joint):
    px = [sum(row) for row in joint]
    py = [sum(joint[x][y] for x in range(len(joint))) for y in range(len(joint[0]))]
    return px, py


def mutual_info(joint):
    """I(X;Y) = sum p(x,y) log2( p(x,y) / (p(x) p(y)) )."""
    px, py = marginals(joint)
    total = 0.0
    for x, row in enumerate(joint):
        for y, pxy in enumerate(row):
            if pxy > 0:
                total += pxy * math.log2(pxy / (px[x] * py[y]))
    return total


def bsc_joint(q, p):
    """Joint of a BSC(p) whose input has P(X=1) = q."""
    return [[(1 - q) * (1 - p), (1 - q) * p], [q * p, q * (1 - p)]]


# ---- 1. The 2 x 2 table of Chapter 4, three ways -----------------------
table = [[0.30, 0.10], [0.20, 0.40]]
px, py = marginals(table)
hxy = H([c for r in table for c in r])
hx, hy = H(px), H(py)
print(f"H(X) = {hx:.4f}  H(Y) = {hy:.4f}  H(X,Y) = {hxy:.4f}")
print(f"H(X|Y) = {hxy - hy:.4f}  H(Y|X) = {hxy - hx:.4f}")
print(f"I = H(X) - H(X|Y) = {hx - (hxy - hy):.4f}")
print(f"I = H(Y) - H(Y|X) = {hy - (hxy - hx):.4f}")
print(f"I = H(X) + H(Y) - H(X,Y) = {hx + hy - hxy:.4f}")
print(f"I = sum p log2(p/(p p)) = {mutual_info(table):.4f}")

# ---- 2. Relative entropy is never negative -----------------------------
def kl(p, q):
    return sum(a * math.log2(a / b) for a, b in zip(p, q) if a > 0)


random.seed(5)
worst = 1e9
for _ in range(20000):
    a = [random.random() for _ in range(4)]
    b = [random.random() for _ in range(4)]
    sa, sb = sum(a), sum(b)
    worst = min(worst, kl([v / sa for v in a], [v / sb for v in b]))
print(f"D(p||q) example: D((0.5,0.5)||(0.25,0.75)) = {kl([0.5, 0.5], [0.25, 0.75]):.4f}")
print(f"smallest D in 20000 random pairs = {worst:.5f} (never below 0)")

# ---- 3. BSC with uniform input: I = 1 - H(p) ---------------------------
print("p      I(X;Y)   1-H(p)")
for p in (0.0, 0.05, 0.1, 0.2, 0.5):
    hp = H([p, 1 - p])
    print(f"{p:<5g}  {mutual_info(bsc_joint(0.5, p)):.4f}   {1 - hp:.4f}")

# ---- 4. BSC(0.1) with non-uniform input --------------------------------
print("P(X=1)  I(X;Y)")
for q in (0.1, 0.3, 0.5, 0.7, 0.9):
    print(f"{q:<6g}  {mutual_info(bsc_joint(q, 0.1)):.4f}")

# ---- 5. Binary erasure channel, erasure probability e = 0.2, uniform inp
e = 0.2
bec = [[0.5 * (1 - e), 0.5 * e, 0.0], [0.0, 0.5 * e, 0.5 * (1 - e)]]  # y = 0, erasure, 1
print(f"BEC({e}): I = {mutual_info(bec):.4f}; 1 - e = {1 - e:.4f}")

# ---- 6. Data processing: two BSCs in a row -----------------------------
p = 0.1
p2 = 2 * p * (1 - p)
print(f"two BSC(0.1) in cascade = BSC({p2:.2f}); I = {mutual_info(bsc_joint(0.5, p2)):.4f}"
      f" < single link {mutual_info(bsc_joint(0.5, p)):.4f}")

# ---- 7. Independence gives zero ----------------------------------------
indep = [[a * b for b in (0.5, 0.5)] for a in (0.4, 0.6)]
print(f"independent X, Y: I = {mutual_info(indep):.4f}")
