"""Chapter 39 lab: asymptotic coding gain, the union bound for the (7,5) code, and the gain at BER 1e-4.

Standard library only.  Run:  python3 ch39_coding_gain.py
"""
import math
import random


def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


def db(x):
    return 10 * math.log10(x)


# ---- 1. Asymptotic coding gains ----
print("asymptotic coding gain over uncoded BPSK:  soft decision 10 log10(R d_min),  hard decision 10 log10(R (t+1))")
print(" code                  n   k   d_min   R      t    soft (dB)   hard (dB)")
codes = [("Hamming (7,4)", 7, 4, 3), ("extended Hamming (8,4)", 8, 4, 4), ("K5 LDPC (10,6)", 10, 6, 3),
         ("Golay (23,12)", 23, 12, 7)]
for name, n, k, d in codes:
    R = k / n
    t = (d - 1) // 2
    print(f" {name:21s} {n:3d} {k:3d}   {d:3d}   {R:.3f}  {t:2d}    {db(R * d):6.2f}      {db(R * (t + 1)):6.2f}")
print(" (7,5) convolutional    -   -    5    0.500   -     %6.2f        -     (d_free = 5)" % db(0.5 * 5))

# ---- 2. Uncoded reference ----
def uncoded(ebn0_db):
    return Q(math.sqrt(2 * 10 ** (ebn0_db / 10)))


def find(f, target, lo, hi):
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(mid) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


print("uncoded BPSK needs Eb/N0 = %.2f dB for BER 1e-3, %.2f dB for 1e-4, %.2f dB for 1e-5"
      % tuple(find(uncoded, t, 0, 14) for t in (1e-3, 1e-4, 1e-5)))

# ---- 3. Union bound of the (7,5) code ----
# bit-error weight of the paths of output weight d:  b_d = (d - 4) 2^(d - 5)   (from dT/dN of Chapter 25)
def b(d):
    return (d - 4) * 2 ** (d - 5)


def union(ebn0_db, dmax=60, first_only=False):
    x = 10 ** (ebn0_db / 10)
    tot = 0.0
    for d in range(5, 6 if first_only else dmax):
        tot += b(d) * Q(math.sqrt(2 * d * 0.5 * x))
    return tot


print("(7,5) code: bit-error weights b_d = (d-4) 2^(d-5) for d = 5, 6, 7, 8:", [b(d) for d in (5, 6, 7, 8)])
print("union bound  P_b <= sum_d b_d Q(sqrt(2 d R Eb/N0)),  R = 1/2")
print(" Eb/N0     uncoded      union bound     first term only   first term / bound")
for e in (2.0, 3.0, 4.0, 5.0, 6.0, 7.0):
    u = union(e)
    f1 = union(e, first_only=True)
    print(f"  {e:.1f} dB   {uncoded(e):.3e}    {u:.3e}      {f1:.3e}        {f1 / u:.3f}")
g4 = find(uncoded, 1e-4, 0, 14) - find(lambda e: union(e), 1e-4, 0, 14)
print("gain of the union bound over uncoded BPSK at BER 1e-4: %.2f dB (asymptotic gain %.2f dB)" % (g4, db(2.5)))

# ---- 4. Simulation of the soft-decision Viterbi decoder ----
STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]
INF = float("inf")


def cstep(state, u):
    u1, u2 = state
    return (u, u1), ((u ^ u1 ^ u2), (u ^ u2))


# check of b_d by brute force: all detours (paths leaving state 00 and returning to it for the first time)
def detours(maxlen):
    res = {}
    stack = [((1, 0), 1, 2, 1)]  # state after input 1 from 00; input weight 1; output weight 2; length 1
    while stack:
        st, wi, wo, ln = stack.pop()
        if ln >= maxlen:
            continue
        for u in (0, 1):
            ns, v = cstep(st, u)
            w2, wi2 = wo + v[0] + v[1], wi + u
            if ns == (0, 0):
                res.setdefault(w2, [0, 0])
                res[w2][0] += 1
                res[w2][1] += wi2
            else:
                stack.append((ns, wi2, w2, ln + 1))
    return res


def conv_encode(bits):
    st = (0, 0)
    out = []
    for u in list(bits) + [0, 0]:
        st, v = cstep(st, u)
        out.extend(v)
    return out


def viterbi(y):
    pm = {st: (0.0 if st == (0, 0) else INF) for st in STATES}
    surv = []
    for t in range(len(y) // 2):
        o1, o2 = y[2 * t], y[2 * t + 1]
        new = {st: INF for st in STATES}
        back = {}
        for st in STATES:
            if pm[st] == INF:
                continue
            for u in (0, 1):
                ns, v = cstep(st, u)
                c = pm[st] - o1 * (1 - 2 * v[0]) - o2 * (1 - 2 * v[1])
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
    return bits[:-2]


dt = detours(16)
print("brute-force check (detours up to 16 stages): output weight d -> (number of detours, total input weight)")
print("  ", {d: tuple(dt[d]) for d in (5, 6, 7, 8)}, " formula: 2^(d-5) detours, total input weight (d-4) 2^(d-5)")
rnd = random.Random(39)
BLK, NBLK = 200, 1000
print("simulation: %d blocks of %d bits (%d bits) per point, soft Viterbi, seed 39" % (NBLK, BLK, NBLK * BLK))
print(" Eb/N0   simulated BER   union bound   bound / simulation")
for e in (2.0, 3.0, 4.0, 5.0):
    sigma = math.sqrt(1 / (2 * 0.5 * 10 ** (e / 10)))
    errs = 0
    for _ in range(NBLK):
        m = [rnd.randrange(2) for _ in range(BLK)]
        x = conv_encode(m)
        y = [(1 - 2 * v) + rnd.gauss(0, sigma) for v in x]
        errs += sum(a != c for a, c in zip(viterbi(y), m))
    sim = errs / (NBLK * BLK)
    print(f"  {e:.1f} dB    {sim:.3e}    {union(e):.3e}      {union(e) / sim:.2f}   ({errs} bit errors)")

# ---- 5. Gap to the capacity limit, and a comparison of the codes of this volume at BER 3e-3 ----
def bpsk_capacity(sigma):
    """Capacity (bits per use) of the binary-input AWGN channel, input +-1, noise variance sigma^2."""
    step, tot = 0.002, 0.0
    z = -9.0
    while z <= 9.0:
        L = 2 * (1 + sigma * z) / sigma ** 2
        t = -L
        pen = t / math.log(2) if t > 30 else math.log1p(math.exp(t)) / math.log(2)
        tot += pen * math.exp(-z * z / 2) / math.sqrt(2 * math.pi) * step
        z += step
    return 1 - tot


def limit_db(rate):
    """smallest Eb/N0 (dB) with C = rate for BPSK input, found by bisection on the noise variance"""
    lo, hi = 0.2, 6.0
    for _ in range(40):
        mid = (lo + hi) / 2
        if bpsk_capacity(mid) > rate:
            lo = mid
        else:
            hi = mid
    sigma2 = ((lo + hi) / 2) ** 2
    return db(1 / (2 * rate * sigma2))


print("capacity limit of the BPSK-input AWGN channel (smallest Eb/N0 with C = R):")
for R in (0.5, 1 / 3):
    print("  R = %.4f : %.2f dB" % (R, limit_db(R)))
print("  R -> 0   : %.2f dB  (= 10 log10 ln 2)" % db(math.log(2)))

# (Eb/N0 in dB, BER) points taken from the labs of Chapters 30, 31/32, 34 and from section 4 above
points = {
    "(7,5) conv., soft Viterbi, rate 1/2": (0.5, [(3.0, 3.500e-03), (4.0, 4.550e-04)]),
    "turbo, N=400, 8 iterations, rate 1/3": (1 / 3, [(0.5, 1.833e-02), (1.0, 1.700e-03), (1.5, 3.2e-04)]),
    "polar N=64, K=32, SC, rate 1/2": (0.5, [(2.0, 4.025e-02), (3.0, 7.44e-03), (4.0, 1.12e-03)]),
    "LDPC n=96 (3,6), BP, rate 0.5208": (50 / 96, [(2.0, 581 / 28800), (3.0, 47 / 28800), (4.0, 23 / 28800)]),
}
TARGET = 3e-3
u_t = find(uncoded, TARGET, 0, 14)
print("comparison at BER %.0e (log-linear interpolation between the simulated points; block lengths differ!)" % TARGET)
print("  uncoded BPSK needs %.2f dB" % u_t)
print("  code                                    Eb/N0 needed   gain over uncoded   limit for its rate   gap to limit")
for name, (R, pts) in points.items():
    need = None
    for (e1, b1), (e2, b2) in zip(pts, pts[1:]):
        if b2 <= TARGET <= b1:
            need = e1 + (e2 - e1) * (math.log10(b1) - math.log10(TARGET)) / (math.log10(b1) - math.log10(b2))
    lim = limit_db(R)
    print(f"  {name:38s}   {need:6.2f} dB      {u_t - need:6.2f} dB          {lim:6.2f} dB        {need - lim:6.2f} dB")
