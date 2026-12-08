"""Chapter 34 lab: successive cancellation (SC) decoding of polar codes.

LLR convention (Chapter 10): L = ln P(bit = 0) / P(bit = 1); BPSK maps 0 -> +1, 1 -> -1.
Codeword x = (enc(u_a + u_b), enc(u_b)).  Standard library only.  Run:  python3 ch34_sc_decoding.py
"""
import math
import random


def enc(u):
    n = len(u)
    if n == 1:
        return list(u)
    h = n // 2
    return enc([x ^ y for x, y in zip(u[:h], u[h:])]) + enc(u[h:])


def polarise(eps, n):
    z = [eps]
    for _ in range(n):
        nz = []
        for e in z:
            nz.append(2 * e - e * e)
            nz.append(e * e)
        z = nz
    return z


def f_fun(a, b):
    """Exact check-node rule."""
    p = math.tanh(a / 2) * math.tanh(b / 2)
    p = max(min(p, 1 - 1e-12), -1 + 1e-12)
    return 2 * math.atanh(p)


def g_fun(a, b, w):
    return b + (1 - 2 * w) * a


def sc(llr, frozen, offset, trace):
    """Return (u_hat, x_hat) for this subproblem.  frozen[i] = True means u_i = 0 is known."""
    n = len(llr)
    if n == 1:
        i = offset
        bit = 0 if frozen[i] or llr[0] >= 0 else 1
        trace.append((i, llr[0], bit, frozen[i]))
        return [bit], [bit]
    h = n // 2
    left = [f_fun(llr[i], llr[i + h]) for i in range(h)]
    ua, wa = sc(left, frozen, offset, trace)
    right = [g_fun(llr[i], llr[i + h], wa[i]) for i in range(h)]
    ub, wb = sc(right, frozen, offset + h, trace)
    return ua + ub, [p ^ q for p, q in zip(wa, wb)] + wb


def s(v):
    return "".join(map(str, v))


# ---- 1. The two basic functions on numbers ----
print("f(a, b) = 2 atanh( tanh(a/2) tanh(b/2) )   (log-likelihood ratio of u1 = x1 + x2)")
print("  f(+2.0, -1.0) =", round(f_fun(2.0, -1.0), 4), "  f(+4.0, +3.0) =", round(f_fun(4.0, 3.0), 4))
print("g(a, b, w) = b + (1 - 2w) a   (LLR of u2 once u1 is known; w is the re-encoded bit)")
print("  g(+2.0, -1.0, w = 0) =", g_fun(2.0, -1.0, 0), "  g(+2.0, -1.0, w = 1) =", g_fun(2.0, -1.0, 1))

# ---- 2. N = 8, K = 4: one decoding, leaf by leaf ----
N, n = 8, 3
z8 = polarise(0.5, n)
order = sorted(range(N), key=lambda i: z8[i])
info = sorted(order[:4])
frozen = [i not in info for i in range(N)]
random.seed(34)
msg = [1, 0, 1, 1]
u = [0] * N
for pos, b in zip(info, msg):
    u[pos] = b
x = enc(u)
sigma = 0.8
y = [(1 - 2 * b) + random.gauss(0, sigma) for b in x]
llr = [2 * v / sigma ** 2 for v in y]
print("N = 8, information set", info, ", message", s(msg), ", codeword", s(x))
print("channel LLRs:", " ".join(f"{v:+.2f}" for v in llr))
print("hard decisions on the channel:", "".join("0" if v > 0 else "1" for v in llr), " bit errors:", sum((v < 0) != (b == 1) for v, b in zip(llr, x)))
trace = []
uh, xh = sc(llr, frozen, 0, trace)
print("leaf decisions in the order the decoder makes them (u_0 first):")
for i, L, bit, fr in trace:
    print(f"  u_{i}: LLR {L:+8.2f}  {'frozen -> 0' if fr else 'decide ' + str(bit)}")
print("decoded u:", s(uh), "  sent u:", s(u), "  correct:", uh == u)
print("decoded message:", s([uh[i] for i in info]))

# ---- 3. Simulation ----
def run(N, n, K, dbs, frames, seed):
    z = polarise(0.5, n)
    order = sorted(range(N), key=lambda i: z[i])
    info = sorted(order[:K])
    frozen = [i not in info for i in range(N)]
    rnd = random.Random(seed)
    for db in dbs:
        ebn0 = 10 ** (db / 10)
        sigma2 = 1 / (2 * (K / N) * ebn0)
        sg = math.sqrt(sigma2)
        fe = be = 0
        for _ in range(frames):
            u = [0] * N
            m = [rnd.randrange(2) for _ in range(K)]
            for pos, b in zip(info, m):
                u[pos] = b
            x = enc(u)
            yv = [(1 - 2 * b) + rnd.gauss(0, sg) for b in x]
            L = [2 * v / sigma2 for v in yv]
            uh, _ = sc(L, frozen, 0, [])
            mh = [uh[i] for i in info]
            nerr = sum(a != b for a, b in zip(m, mh))
            be += nerr
            fe += nerr > 0
        print(f"  N={N:4d} K={K:4d}  {db:3.1f} dB   frame errors {fe:4d}/{frames}   bit error rate {be / (frames * K):.5f}")


print("SC decoding, rate 1/2, design on BEC(0.5), AWGN, random messages")
run(64, 6, 32, (1.0, 2.0, 3.0, 4.0), 1000, 3434)
run(512, 9, 256, (1.0, 2.0, 3.0), 300, 3435)
