"""Chapter 29 lab: the BCJR (forward-backward) algorithm on the (7,5) trellis.

Standard library only.  Run:  python3 ch29_bcjr.py
"""
import math
import random

STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]
IDX = {s: i for i, s in enumerate(STATES)}
NAME = "abcd"


def step(state, u):
    u1, u2 = state
    return (u, u1), ((u ^ u1 ^ u2), (u ^ u2))


def encode(msg):
    st = (0, 0)
    out = []
    for u in list(msg) + [0, 0]:
        st, v = step(st, u)
        out.append(v)
    return out


def s(v):
    return "".join(map(str, v))


def bcjr(gamma_fn, T, nmsg):
    """gamma_fn(t, v) = likelihood of observation at stage t given branch label v.
    Input bits after nmsg are forced to 0.  Returns (alpha, beta, app) with app[t] = P(u_t = 1 | r)."""
    alpha = [[0.0] * 4 for _ in range(T + 1)]
    alpha[0][0] = 1.0
    for t in range(1, T + 1):
        for st in STATES:
            for u in ((0, 1) if t <= nmsg else (0,)):
                ns, v = step(st, u)
                alpha[t][IDX[ns]] += alpha[t - 1][IDX[st]] * gamma_fn(t - 1, v) * 0.5
        z = sum(alpha[t])
        alpha[t] = [a / z for a in alpha[t]]
    beta = [[0.0] * 4 for _ in range(T + 1)]
    beta[T][0] = 1.0
    for t in range(T - 1, -1, -1):
        for st in STATES:
            for u in ((0, 1) if t < nmsg else (0,)):
                ns, v = step(st, u)
                beta[t][IDX[st]] += beta[t + 1][IDX[ns]] * gamma_fn(t, v) * 0.5
        z = sum(beta[t])
        beta[t] = [b / z for b in beta[t]]
    app = []
    for t in range(nmsg):
        num = [0.0, 0.0]
        for st in STATES:
            for u in (0, 1):
                ns, v = step(st, u)
                num[u] += alpha[t][IDX[st]] * gamma_fn(t, v) * beta[t + 1][IDX[ns]]
        app.append(num[1] / (num[0] + num[1]))
    return alpha, beta, app


# ---- 1. Worked example: BSC with p = 0.1 ----
p = 0.1
msg = [1, 0, 1, 1]
sent = encode(msg)
rec = [list(v) for v in sent]
rec[1][1] ^= 1
rec[4][1] ^= 1
print("sent  :", " ".join(s(v) for v in sent))
print("recvd :", " ".join(s(v) for v in rec))
gam = lambda t, v: math.prod((1 - p) if a == b else p for a, b in zip(v, rec[t]))
alpha, beta, app = bcjr(gam, 6, 4)
print("forward metrics alpha_t(state), normalised to sum 1   (a b c d)")
for t, a in enumerate(alpha):
    print(f"  t={t}: " + "  ".join(f"{x:.4f}" for x in a))
print("backward metrics beta_t(state), normalised to sum 1")
for t, b in enumerate(beta):
    print(f"  t={t}: " + "  ".join(f"{x:.4f}" for x in b))
print("a posteriori probability that each message bit is 1, and the log-likelihood ratio ln P(0)/P(1) (positive means 0):")
for t, q in enumerate(app):
    print(f"  u_{t + 1}: P(1) = {q:.4f}  LLR = {math.log((1 - q) / q):+.3f}  -> decision {int(q > 0.5)}")
print("decisions:", s([int(q > 0.5) for q in app]), " (sent 1011)")

# ---- 2. Soft input: AWGN, BPSK ----
def viterbi_soft(y, nmsg):
    INF = float("inf")
    pm = {st: (0 if st == (0, 0) else INF) for st in STATES}
    surv = []
    for t, obs in enumerate(y):
        new = {st: INF for st in STATES}
        back = {}
        for st in STATES:
            if pm[st] == INF:
                continue
            for u in (0, 1):
                ns, v = step(st, u)
                c = pm[st] + sum((a - (1 - 2 * b)) ** 2 for a, b in zip(obs, v))
                if c < new[ns]:
                    new[ns] = c
                    back[ns] = (st, u)
        surv.append(back)
        pm = new
    st = (0, 0)
    bits = []
    for back in reversed(surv):
        st, u = back[st]
        bits.append(u)
    bits.reverse()
    return bits[:nmsg]


random.seed(29)
NB, L = 3000, 20
print(f"AWGN comparison: {NB} blocks of {L} bits, rate 1/2, seed 29")
print("Eb/N0   Viterbi (best sequence) BER   BCJR (best bit) BER   blocks where bit decisions differ")
for db in (0.0, 2.0, 4.0):
    sigma2 = 1 / (2 * 0.5 * 10 ** (db / 10))
    sigma = math.sqrt(sigma2)
    ev = eb = diff = 0
    for _ in range(NB):
        m = [random.randrange(2) for _ in range(L)]
        cw = encode(m)
        y = [[(1 - 2 * b) + random.gauss(0, sigma) for b in v] for v in cw]
        g = lambda t, v: math.exp(-sum((a - (1 - 2 * b)) ** 2 for a, b in zip(y[t], v)) / (2 * sigma2))
        _, _, ap = bcjr(g, L + 2, L)
        db_ = [int(q > 0.5) for q in ap]
        dv = viterbi_soft(y, L)
        ev += sum(a != b for a, b in zip(dv, m))
        eb += sum(a != b for a, b in zip(db_, m))
        diff += dv != db_
    tot = NB * L
    print(f"{db:4.1f} dB   {ev / tot:.5f}                    {eb / tot:.5f}              {diff}")
