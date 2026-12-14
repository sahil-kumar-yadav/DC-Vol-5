"""Chapter 35 lab: successive cancellation LIST decoding of polar codes, with and without a CRC.

LLR convention (Chapter 10): L = ln P(bit = 0) / P(bit = 1); BPSK maps bit 0 to +1, bit 1 to -1.
Standard library only.  Run:  python3 ch35_list_decoding.py
"""
import math
import random
from functools import lru_cache

# ---- polar code design (Chapter 33) and encoder ----
def design(N, K, eps=0.5):
    z = [eps]
    while len(z) < N:
        z = [v for t in z for v in (2 * t - t * t, t * t)]
    best = sorted(sorted(range(N), key=lambda i: z[i])[:K])
    return best


@lru_cache(maxsize=None)
def enc(u):
    n = len(u)
    if n == 1:
        return u
    h = n // 2
    a = tuple(x ^ y for x, y in zip(u[:h], u[h:]))
    return enc(a) + enc(u[h:])


def f_exact(a, b):
    t = math.tanh(a / 2) * math.tanh(b / 2)
    t = max(min(t, 0.999999999), -0.999999999)
    return 2 * math.atanh(t)


def f_min(a, b):
    m = min(abs(a), abs(b))
    return m if (a >= 0) == (b >= 0) else -m


def leaf_llr(L, ubits, i, f):
    """LLR of u_i given the decided bits u_0 .. u_{i-1} (ubits holds at least those)."""
    n = len(L)
    if n == 1:
        return L[0]
    h = n // 2
    if i < h:
        a = [f(L[j], L[j + h]) for j in range(h)]
        return leaf_llr(a, ubits[:h], i, f)
    w = enc(tuple(ubits[:h]))
    b = [L[j + h] + (1 - 2 * w[j]) * L[j] for j in range(h)]
    return leaf_llr(b, ubits[h:], i - h, f)


def penalty(llr, bit):
    return math.log1p(math.exp(-(1 - 2 * bit) * llr))


def scl(L, frozen, list_size, f=f_exact, trace=None):
    """Returns the final list of (path metric, u) sorted by metric."""
    N = len(L)
    paths = [(0.0, [])]
    for i in range(N):
        cand = []
        for pm, u in paths:
            llr = leaf_llr(L, u + [0] * (N - len(u)), i, f)
            if i in frozen:
                cand.append((pm + penalty(llr, 0), u + [0]))
            else:
                cand.append((pm + penalty(llr, 0), u + [0]))
                cand.append((pm + penalty(llr, 1), u + [1]))
        cand.sort(key=lambda c: c[0])
        paths = cand[:list_size]
        if trace is not None:
            trace.append((i, cand, paths))
    return paths


# ---- CRC-8, polynomial x^8 + x^2 + x + 1 ----
def crc8(bits):
    reg = 0
    for b in bits:
        top = ((reg >> 7) & 1) ^ b
        reg = (reg << 1) & 0xFF
        if top:
            reg ^= 0x07
    return [(reg >> k) & 1 for k in range(7, -1, -1)]


def s(v):
    return "".join(map(str, v))


# ---- 1. A hand-checkable N = 4 example in which SC fails but a list of 2 succeeds ----
N4, info4 = 4, [2, 3]
frozen4 = set(range(N4)) - set(info4)
rnd = random.Random(35)
found = None
while found is None:
    msg = [rnd.randrange(2) for _ in info4]
    u = [0] * N4
    for j, b in zip(info4, msg):
        u[j] = b
    x = enc(tuple(u))
    L = [round((1 - 2 * xb) * 2.0 + rnd.gauss(0, 2.0), 1) for xb in x]
    sc = scl(L, frozen4, 1)[0][1]
    lst = scl(L, frozen4, 2)
    if sc != u and any(p[1] == u for p in lst):
        found = (u, x, L, sc, lst)
u, x, L, sc, lst = found
print("N = 4, information set {2,3}; sent u =", s(u), " codeword x =", s(x))
print("channel LLRs:", " ".join(f"{v:+.1f}" for v in L), "  hard decisions:", s([0 if v > 0 else 1 for v in L]))
print("SC decoder (list size 1) decides u =", s(sc), " -> wrong")
tr = []
scl(L, frozen4, 2, trace=tr)
print("list decoder, list size 2: path metric PM = sum of ln(1 + exp(-(1-2u)L)); smaller is better")
for i, cand, kept in tr:
    kind = "frozen" if i in frozen4 else "info  "
    print(f"  leaf u_{i} ({kind}): candidates", "  ".join(f"{s(c[1])}:{c[0]:.3f}" for c in cand),
          " | kept", " ".join(s(c[1]) for c in kept))
print("final list:", "  ".join(f"{s(p[1])} (PM {p[0]:.3f})" for p in lst), "-> the sent word", s(u),
      "is on the list")

# ---- 2. Simulation: N = 64, K = 32 (24 message bits + CRC-8), rate 1/2 ----
N, K = 64, 32
info = design(N, K)
frozen = set(range(N)) - set(info)
print("simulation: N = 64, K = 32 = 24 message bits + 8 CRC bits, information set from BEC(0.5) design")
print("  Eb/N0 is computed with rate 1/2 (the CRC counts as part of the message); 300 frames per point, seed 3535")
print("  decoders: SC (list 1), list 4 and list 8 taking the best metric, list 8 taking the best CRC-valid path")
print(" Eb/N0     SC     list 4   list 8   list 8 + CRC     (frame errors out of 300)")
rnd = random.Random(3535)
FR = 300
for ebn0_db in (2.0, 3.0):
    sigma2 = 1.0 / (2 * 0.5 * 10 ** (ebn0_db / 10))
    sigma = math.sqrt(sigma2)
    err = [0, 0, 0, 0]
    for _ in range(FR):
        m = [rnd.randrange(2) for _ in range(24)]
        payload = m + crc8(m)
        u = [0] * N
        for j, b in zip(info, payload):
            u[j] = b
        xw = enc(tuple(u))
        y = [(1 - 2 * b) + rnd.gauss(0, sigma) for b in xw]
        Lc = [2 * v / sigma2 for v in y]
        for k, (ls, use_crc) in enumerate([(1, False), (4, False), (8, False), (8, True)]):
            res = scl(Lc, frozen, ls, f=f_min)
            choice = res[0][1]
            if use_crc:
                for pm, uu in res:
                    pay = [uu[j] for j in info]
                    if crc8(pay[:24]) == pay[24:]:
                        choice = uu
                        break
            if choice != u:
                err[k] += 1
    print(f"  {ebn0_db:.1f} dB  {err[0]:5d}  {err[1]:6d}  {err[2]:7d}  {err[3]:9d}")
