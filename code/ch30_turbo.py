"""Chapter 30 lab: a rate-1/3 turbo code (two recursive systematic (7,5) encoders, random interleaver)
with iterative log-MAP decoding.

LLR convention (as in Chapter 10): L = ln P(bit = 0) / P(bit = 1); BPSK maps bit 0 to +1, bit 1 to -1.
Standard library only.  Run:  python3 ch30_turbo.py
"""
import math
import random

NEG = -1e30


def lse(a, b):
    if a < b:
        a, b = b, a
    if b <= NEG / 2:
        return a
    return a + math.log1p(math.exp(b - a))


def rsc_step(state, u):
    s1, s2 = state
    a = u ^ s1 ^ s2        # feedback 1 + D + D^2  (octal 7)
    p = a ^ s2             # feedforward 1 + D^2   (octal 5)
    return (a, s1), p


STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]
IDX = {s: i for i, s in enumerate(STATES)}
TRANS = [[(IDX[rsc_step(st, u)[0]], u, rsc_step(st, u)[1]) for u in (0, 1)] for st in STATES]


def rsc_encode(bits):
    st = (0, 0)
    par = []
    for u in bits:
        st, p = rsc_step(st, u)
        par.append(p)
    return par


def sgn(b):
    return 1 - 2 * b


def siso(Ls, La, Lp):
    """Soft-in soft-out log-MAP decoder.  Returns the a posteriori LLR of every input bit."""
    N = len(Ls)
    A = [[NEG] * 4 for _ in range(N + 1)]
    B = [[0.0] * 4 for _ in range(N + 1)]
    A[0][0] = 0.0
    g = []
    for t in range(N):
        row = []
        for sidx in range(4):
            for (ns, u, p) in TRANS[sidx]:
                row.append((sidx, ns, u, 0.5 * (sgn(u) * (Ls[t] + La[t]) + sgn(p) * Lp[t])))
        g.append(row)
    for t in range(N):
        new = [NEG] * 4
        for sidx, ns, u, gm in g[t]:
            if A[t][sidx] > NEG / 2:
                new[ns] = lse(new[ns], A[t][sidx] + gm)
        m = max(new)
        A[t + 1] = [x - m for x in new]
    for t in range(N - 1, -1, -1):
        new = [NEG] * 4
        for sidx, ns, u, gm in g[t]:
            new[sidx] = lse(new[sidx], B[t + 1][ns] + gm)
        m = max(new)
        B[t] = [x - m for x in new]
    out = []
    for t in range(N):
        n0 = n1 = NEG
        for sidx, ns, u, gm in g[t]:
            if A[t][sidx] <= NEG / 2:
                continue
            v = A[t][sidx] + gm + B[t + 1][ns]
            if u == 0:
                n0 = lse(n0, v)
            else:
                n1 = lse(n1, v)
        out.append(n0 - n1)
    return out


def turbo_decode(ys, yp1, yp2, perm, sigma2, iters):
    """Returns the list of hard-decision words after each iteration."""
    N = len(ys)
    c = 2 / sigma2
    Ls = [c * y for y in ys]
    Lp1 = [c * y for y in yp1]
    Lp2 = [c * y for y in yp2]
    Ls_i = [Ls[perm[i]] for i in range(N)]
    La1 = [0.0] * N
    hist = []
    for _ in range(iters):
        app1 = siso(Ls, La1, Lp1)
        Le1 = [app1[t] - Ls[t] - La1[t] for t in range(N)]
        La2 = [Le1[perm[i]] for i in range(N)]
        app2 = siso(Ls_i, La2, Lp2)
        Le2 = [app2[i] - Ls_i[i] - La2[i] for i in range(N)]
        La1 = [0.0] * N
        for i in range(N):
            La1[perm[i]] = Le2[i]
        final = [Ls[t] + Le1[t] + La1[t] for t in range(N)]
        hist.append([0 if x > 0 else 1 for x in final])
    return hist, (Ls, Le1, La1, final)


def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


# ---- 1. The encoder ----
print("RSC encoder: a_t = u_t + s1 + s2, parity p_t = a_t + s2, next state (a_t, s1)   [feedback 7, feedforward 5 octal]")
u = [1, 0, 0, 0, 0, 0, 0, 0]
print("impulse response (u = 1 0 0 0 0 0 0 0), parity:", "".join(map(str, rsc_encode(u))), "-- never ends: recursive")

# ---- 2. A tiny block, iteration by iteration ----
random.seed(30)
N = 12
perm = list(range(N))
random.shuffle(perm)
print("interleaver for N = 12:", perm)
msg = [random.randrange(2) for _ in range(N)]
par1 = rsc_encode(msg)
par2 = rsc_encode([msg[perm[i]] for i in range(N)])
sigma2 = 1 / (2 * (1 / 3) * 10 ** (1.0 / 10))
sigma = math.sqrt(sigma2)
ys = [sgn(b) + random.gauss(0, sigma) for b in msg]
y1 = [sgn(b) + random.gauss(0, sigma) for b in par1]
y2 = [sgn(b) + random.gauss(0, sigma) for b in par2]
print("message  :", "".join(map(str, msg)))
hist, (Ls, Le1, La1, final) = turbo_decode(ys, y1, y2, perm, sigma2, 4)
print("hard decision on the systematic channel LLR alone:", "".join("0" if x > 0 else "1" for x in Ls))
for i, h in enumerate(hist, 1):
    err = sum(a != b for a, b in zip(h, msg))
    print(f"after iteration {i}: {''.join(map(str, h))}   bit errors {err}")
print("LLRs after iteration 4 (positive = bit 0):")
print("  channel :", " ".join(f"{x:+6.1f}" for x in Ls))
print("  extrinsic from decoder 1:", " ".join(f"{x:+6.1f}" for x in Le1))
print("  extrinsic from decoder 2:", " ".join(f"{x:+6.1f}" for x in La1))
print("  total   :", " ".join(f"{x:+6.1f}" for x in final))

# ---- 3. Simulation ----
random.seed(3030)
N = 400
perm = list(range(N))
random.shuffle(perm)
NB = 100
print(f"simulation: N = {N}, {NB} blocks per point, rate 1/3, 8 iterations (seed 3030)")
print("Eb/N0  uncoded    iter 1    iter 2    iter 4    iter 8")
for db in (0.0, 0.5, 1.0, 1.5, 2.0):
    ebn0 = 10 ** (db / 10)
    sigma2 = 1 / (2 * (1 / 3) * ebn0)
    sigma = math.sqrt(sigma2)
    errs = {1: 0, 2: 0, 4: 0, 8: 0}
    for _ in range(NB):
        m = [random.randrange(2) for _ in range(N)]
        p1 = rsc_encode(m)
        p2 = rsc_encode([m[perm[i]] for i in range(N)])
        ys = [sgn(b) + random.gauss(0, sigma) for b in m]
        y1 = [sgn(b) + random.gauss(0, sigma) for b in p1]
        y2 = [sgn(b) + random.gauss(0, sigma) for b in p2]
        hist, _ = turbo_decode(ys, y1, y2, perm, sigma2, 8)
        for it in errs:
            errs[it] += sum(a != b for a, b in zip(hist[it - 1], m))
    tot = NB * N
    print(f"{db:4.1f}   {Q(math.sqrt(2 * ebn0)):.4f}   " + "   ".join(f"{errs[it] / tot:.5f}" for it in (1, 2, 4, 8)))
