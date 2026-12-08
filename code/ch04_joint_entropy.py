"""Chapter 4 lab: joint and conditional entropy.

Standard library only.  Run:  python3 ch04_joint_entropy.py
"""
import math
from itertools import product


def H(probs):
    """Entropy in bits of a list of probabilities."""
    return 0.0 - sum(p * math.log2(p) for p in probs if p > 0)


def analyse(name, joint):
    """joint[x][y]: print marginals and all entropies."""
    px = [sum(row) for row in joint]
    py = [sum(joint[x][y] for x in range(len(joint))) for y in range(len(joint[0]))]
    hxy = H([p for row in joint for p in row])
    hx, hy = H(px), H(py)
    # conditional entropy as a weighted average of row/column entropies
    hy_given_x = sum(px[x] * H([c / px[x] for c in joint[x]]) for x in range(len(px)))
    hx_given_y = sum(
        py[y] * H([joint[x][y] / py[y] for x in range(len(px))]) for y in range(len(py))
    )
    print(f"{name}: p(x) = {[round(v, 4) for v in px]}, p(y) = {[round(v, 4) for v in py]}")
    print(f"  H(X) = {hx:.4f}  H(Y) = {hy:.4f}  H(X,Y) = {hxy:.4f}")
    print(f"  H(Y|X) = {hy_given_x:.4f}  H(X|Y) = {hx_given_y:.4f}")
    print(f"  chain rule: H(X)+H(Y|X) = {hx + hy_given_x:.4f}  H(Y)+H(X|Y) = {hy + hx_given_y:.4f}")
    return hx, hy, hxy, hx_given_y, hy_given_x


# ---- 1. A 2 x 2 table --------------------------------------------------
table = [[0.30, 0.10], [0.20, 0.40]]
analyse("table", table)
for y in (0, 1):
    py = table[0][y] + table[1][y]
    col = [table[0][y] / py, table[1][y] / py]
    print(f"  H(X | Y={y}) = H{tuple(round(c, 3) for c in col)} = {H(col):.4f}")

# ---- 2. A binary symmetric channel with uniform input ------------------
p = 0.1
bsc = [[0.5 * (1 - p), 0.5 * p], [0.5 * p, 0.5 * (1 - p)]]
analyse("BSC(0.1), uniform input", bsc)
print(f"  H(0.1) = {H([0.1, 0.9]):.4f}, so H(X,Y) = 1 + H(0.1) = {1 + H([0.1, 0.9]):.4f}")

# ---- 3. Extremes: independent and identical ----------------------------
px, py = [0.4, 0.6], [0.5, 0.5]
indep = [[a * b for b in py] for a in px]
analyse("independent", indep)
same = [[0.4, 0.0], [0.0, 0.6]]
analyse("Y = X", same)

# ---- 4. Conditioning on one value can raise entropy, on average never --
mix = [[0.10, 0.80], [0.10, 0.00]]  # columns y = a, b
hx, _, _, hxy_, _ = analyse("mixed example", mix)
pa = mix[0][0] + mix[1][0]
print(f"  P(y=a) = {pa:.2f}; H(X | Y=a) = {H([mix[0][0] / pa, mix[1][0] / pa]):.4f}; "
      f"H(X | Y=b) = {H([1.0]):.4f}")

# ---- 5. Two dice: X = first die, S = sum -------------------------------
pairs = list(product(range(1, 7), repeat=2))
ps = {}
for a, b in pairs:
    ps[a + b] = ps.get(a + b, 0) + 1 / 36
h_s = H(list(ps.values()))
h_xs = H([1 / 36] * 36)
print(f"dice: H(X) = {H([1 / 6] * 6):.4f}  H(S) = {h_s:.4f}  H(X,S) = {h_xs:.4f}")
print(f"  H(S|X) = {h_xs - H([1 / 6] * 6):.4f}  H(X|S) = {h_xs - h_s:.4f}")
