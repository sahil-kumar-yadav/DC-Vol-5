"""Chapter 11 lab: discrete memoryless channels as stochastic matrices.

Standard library only.  Run:  python3 ch11_dmc.py
"""
import math


def log2(x):
    return math.log(x, 2)


def H(ps):
    return -sum(p * log2(p) for p in ps if p > 0)


def output_dist(px, W):
    ny = len(W[0])
    return [sum(px[x] * W[x][y] for x in range(len(px))) for y in range(ny)]


def mutual_info(px, W):
    py = output_dist(px, W)
    hy_given_x = sum(px[x] * H(W[x]) for x in range(len(px)))
    return H(py) - hy_given_x


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


def pr(name, M):
    print(name)
    for row in M:
        print("   " + "  ".join(f"{v:.4f}" for v in row))


bsc = lambda p: [[1 - p, p], [p, 1 - p]]
bec = lambda e: [[1 - e, e, 0.0], [0.0, e, 1 - e]]
zch = [[1.0, 0.0], [0.5, 0.5]]
tern = [[0.8, 0.1, 0.1], [0.1, 0.8, 0.1], [0.1, 0.1, 0.8]]

# ---- 1. I(X;Y) for the four standard channels -----------------------------------
print("I(X;Y) in bit per channel use")
print(f"BSC(0.1), uniform input      : {mutual_info([0.5, 0.5], bsc(0.1)):.4f}")
print(f"BEC(0.2), uniform input      : {mutual_info([0.5, 0.5], bec(0.2)):.4f}")
print(f"Z channel, P(x=1) = 0.5      : {mutual_info([0.5, 0.5], zch):.4f}")
print(f"ternary symmetric, uniform   : {mutual_info([1 / 3] * 3, tern):.4f}")

# ---- 2. The same channel, different inputs: I depends on P(x) --------------------
print("Z channel: I(X;Y) against q = P(x=1)")
for q in (0.1, 0.3, 0.4, 0.5, 0.7, 0.9):
    print(f"  q = {q:.1f}   I = {mutual_info([1 - q, q], zch):.4f}")

# ---- 3. Backward channel by Bayes ------------------------------------------------
px = [0.9, 0.1]
W = bsc(0.1)
py = output_dist(px, W)
print(f"BSC(0.1), P(x=1) = 0.1: P(y=0) = {py[0]:.4f}, P(y=1) = {py[1]:.4f}")
for y in (0, 1):
    post = [px[x] * W[x][y] / py[y] for x in (0, 1)]
    print(f"  P(x|y={y}) = [{post[0]:.4f}, {post[1]:.4f}]")

# ---- 4. Cascade of two BSCs --------------------------------------------------------
C2 = matmul(bsc(0.1), bsc(0.1))
pr("BSC(0.1) followed by BSC(0.1):", C2)
print(f"  equals BSC(2p(1-p)) with 2*0.1*0.9 = {2 * 0.1 * 0.9:.4f}")
print(f"  I after one stage = {mutual_info([0.5, 0.5], bsc(0.1)):.4f}, "
      f"after two = {mutual_info([0.5, 0.5], C2):.4f}")

# ---- 5. Second extension: two uses of the channel ---------------------------------------
W = bsc(0.1)
W2 = [[W[a][c] * W[b][d] for c in (0, 1) for d in (0, 1)] for a in (0, 1) for b in (0, 1)]
pr("BSC(0.1), second extension (rows 00 01 10 11):", W2)
print(f"  I over two uses (uniform pairs) = {mutual_info([0.25] * 4, W2):.4f} "
      f"= 2 x {mutual_info([0.5, 0.5], W):.4f}")

# ---- 6. Three special channels -------------------------------------------------------
noiseless = [[1.0, 0.0], [0.0, 1.0]]
useless = [[0.5, 0.5], [0.5, 0.5]]
deterministic = [[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]]
print(f"noiseless      : I = {mutual_info([0.5, 0.5], noiseless):.4f}")
print(f"useless        : I = {mutual_info([0.5, 0.5], useless):.4f}")
print(f"many-to-one    : I = {mutual_info([1 / 3] * 3, deterministic):.4f} "
      f"(= H(Y) = {H(output_dist([1 / 3] * 3, deterministic)):.4f})")
