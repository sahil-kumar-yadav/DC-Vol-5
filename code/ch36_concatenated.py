"""Chapter 36 lab: a concatenated code. Outer code RS(15,11) over GF(16) (Chapter 23),
inner code the (7,5) convolutional code decoded by the soft Viterbi algorithm (Chapter 27).

Standard library only.  Run:  python3 ch36_concatenated.py
"""
import math
import random

# ---- GF(16) and the RS(15,11) code of Chapter 23 ----
EXP = [0] * 30
LOG = [0] * 16
v = 1
for i in range(15):
    EXP[i] = v
    LOG[v] = i
    v <<= 1
    if v & 16:
        v ^= 0b10011
for i in range(15, 30):
    EXP[i] = EXP[i - 15]


def mul(a, b):
    return 0 if a == 0 or b == 0 else EXP[LOG[a] + LOG[b]]


def inv(a):
    return EXP[(15 - LOG[a]) % 15]


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] ^= mul(x, y)
    return r


def peval(p, x):
    r = 0
    for c in reversed(p):
        r = mul(r, x) ^ c
    return r


def pmod(a, g):
    a = a[:]
    dg = len(g) - 1
    for i in range(len(a) - 1, dg - 1, -1):
        if a[i]:
            f = mul(a[i], inv(g[-1]))
            for j, gj in enumerate(g):
                a[i - dg + j] ^= mul(f, gj)
    return a[:dg]



n, k, t = 15, 11, 2
nk = n - k
g = [1]
for i in range(1, nk + 1):
    g = pmul(g, [EXP[i], 1])  # (x + alpha^i)


def encode(msg):
    shifted = [0] * nk + msg
    par = pmod(shifted, g)
    return par + msg



def decode(r):
    S = [peval(r, EXP[i]) for i in range(1, nk + 1)]
    if not any(S):
        return r[:], "no error", []
    # Berlekamp-Massey
    C, B = [1], [1]
    L, m, b = 0, 1, 1
    for nn in range(nk):
        d = S[nn]
        for i in range(1, L + 1):
            if i < len(C):
                d ^= mul(C[i], S[nn - i])
        if d == 0:
            m += 1
        elif 2 * L <= nn:
            T = C[:]
            coef = mul(d, inv(b))
            C = C + [0] * (len(B) + m - len(C))
            for i, bi in enumerate(B):
                C[i + m] ^= mul(coef, bi)
            L, B, b, m = nn + 1 - L, T, d, 1
        else:
            coef = mul(d, inv(b))
            C = C + [0] * (len(B) + m - len(C))
            for i, bi in enumerate(B):
                C[i + m] ^= mul(coef, bi)
            m += 1
    C = C[:L + 1]
    if L > t:
        return r[:], "failure (too many errors)", []
    pos = [i for i in range(n) if peval(C, EXP[(-i) % 15]) == 0]
    if len(pos) != L:
        return r[:], "failure (locator has wrong number of roots)", []
    # Omega = S(x) C(x) mod x^(2t)
    Sx = S
    Om = pmul(Sx, C)[:nk]
    dC = [C[i] if i % 2 == 1 else 0 for i in range(1, len(C))]  # formal derivative (char 2)
    out = r[:]
    vals = []
    for i in pos:
        xinv = EXP[(-i) % 15]
        ev = mul(peval(Om, xinv), inv(peval(dC, xinv)))
        out[i] ^= ev
        vals.append(ev)
    if any(peval(out, EXP[i]) for i in range(1, nk + 1)):
        return r[:], "failure (result not a codeword)", []
    return out, "corrected", list(zip(pos, vals))


# ---- the (7,5) inner code with soft Viterbi decoding ----
STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]
INF = float("inf")


def cstep(state, u):
    u1, u2 = state
    return (u, u1), ((u ^ u1 ^ u2), (u ^ u2))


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
        obs = y[2 * t:2 * t + 2]
        new = {st: INF for st in STATES}
        back = {}
        for st in STATES:
            if pm[st] == INF:
                continue
            for u in (0, 1):
                ns, v = cstep(st, u)
                c = pm[st] + sum((o - (1 - 2 * b)) ** 2 for o, b in zip(obs, v))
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


def to_bits(symbols):
    return [(s >> (3 - j)) & 1 for s in symbols for j in range(4)]


def to_symbols(bits):
    return [sum(b << (3 - j) for j, b in enumerate(bits[4 * i:4 * i + 4])) for i in range(len(bits) // 4)]


# ---- 1. Rates ----
print("outer RS(15,11): rate 11/15 = %.4f ; inner (7,5): rate 1/2" % (11 / 15))
print("block: 11 symbols = 44 message bits -> RS 60 bits -> conv. code 2 x (60 + 2 tail) = 124 bits")
print("overall rate = 44/124 = %.4f ; inner code alone on the same 44 bits: 44/92 = %.4f" % (44 / 124, 44 / 92))

# ---- 2. Simulation ----
rnd = random.Random(36)
FR = 6000
print("simulation, %d blocks per point, seed 36, soft Viterbi inner decoder, Eb/N0 uses each scheme's own rate" % FR)
print(" Eb/N0   conv alone        concatenated          (frame = 44 message bits; last column: same channel noise as conv alone)")
print("          frame errors    frame errors   RS failed   inner output: frames with 0 / 1 / 2 / 3+ wrong symbols   same-noise errors")
for ebn0_db in (4.0, 5.0, 6.0, 7.0):
    ebn0 = 10 ** (ebn0_db / 10)
    errA = errB = rsfail = errC = 0
    hist = [0, 0, 0, 0]
    sA = math.sqrt(1 / (2 * (44 / 92) * ebn0))
    sB = math.sqrt(1 / (2 * (44 / 124) * ebn0))
    for _ in range(FR):
        msg = [rnd.randrange(16) for _ in range(k)]
        mbits = to_bits(msg)
        # scheme A: inner code only
        xa = conv_encode(mbits)
        ya = [(1 - 2 * b) + rnd.gauss(0, sA) for b in xa]
        if viterbi(ya) != mbits:
            errA += 1
        # scheme B: RS then conv
        cw = encode(msg)
        cb = to_bits(cw)
        xb = conv_encode(cb)
        yb = [(1 - 2 * b) + rnd.gauss(0, sB) for b in xb]
        rb = viterbi(yb)
        rsym = to_symbols(rb)
        wrong = sum(a != b for a, b in zip(rsym, cw))
        hist[min(wrong, 3)] += 1
        out, status, _ = decode(rsym)
        if status.startswith("failure"):
            rsfail += 1
        if out[nk:] != msg:
            errB += 1
        # same RS+conv scheme, but over the channel noise of scheme A (same Es/N0 per coded bit)
        yc = [(1 - 2 * b) + rnd.gauss(0, sA) for b in xb]
        outc, _, _ = decode(to_symbols(viterbi(yc)))
        if outc[nk:] != msg:
            errC += 1
    print(f"  {ebn0_db:.1f} dB   {errA:6d}        {errB:6d}        {rsfail:5d}       " + " / ".join(str(h) for h in hist) + f"        {errC}")
