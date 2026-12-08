"""Chapter 23 lab: a Reed-Solomon code RS(15,11) over GF(16), with a full decoder.

Symbols are integers 0..15 (4-bit patterns of GF(16) built from x^4 + x + 1).
Polynomials are lists of symbols, lowest power first.
Standard library only.  Run:  python3 ch23_reed_solomon.py
"""
import random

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


def sym(x):
    return "0" if x == 0 else f"a^{LOG[x]}"


n, k, t = 15, 11, 2
nk = n - k
g = [1]
for i in range(1, nk + 1):
    g = pmul(g, [EXP[i], 1])  # (x + alpha^i)

# ---- 1. Generator polynomial ----
print("RS(15,11) over GF(16): n = 15 symbols of 4 bit, k = 11, n - k = 4 parity symbols, t = 2")
print("g(x) = (x + a)(x + a^2)(x + a^3)(x + a^4), coefficients g_0 .. g_4 (a = alpha):")
print("  ", ", ".join(sym(c) for c in g))
print("  all five coefficients non-zero, so g has weight 5 = n - k + 1: d_min = 5 (MDS)")

# ---- 2. Systematic encoding ----
def encode(msg):
    shifted = [0] * nk + msg
    par = pmod(shifted, g)
    return par + msg


random.seed(23)
msg = [random.randrange(16) for _ in range(k)]
cw = encode(msg)
print("message symbols m_0..m_10:", msg)
print("parity symbols c_0..c_3  :", cw[:nk])
print("codeword roots check g-roots: c(a^i) = 0 for i = 1..4:",
      all(peval(cw, EXP[i]) == 0 for i in range(1, nk + 1)))

# ---- 3. Decoder: syndromes, Berlekamp-Massey, Chien search, Forney ----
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


# ---- 4. A worked decoding with two symbol errors ----
r = cw[:]
r[2] ^= EXP[5]
r[9] ^= 0b1001
print("two symbol errors: position 2 value a^5 =", format(EXP[5], "04b"),
      ", position 9 value", format(0b1001, "04b"))
S = [peval(r, EXP[i]) for i in range(1, nk + 1)]
print("syndromes S_1..S_4 =", ", ".join(sym(s) for s in S))
out, status, info = decode(r)
print("decoder:", status, "; (position, error value) =", [(p, sym(e)) for p, e in info])
print("recovered codeword equals sent codeword:", out == cw)

# ---- 5. Statistics over random error patterns ----
print("random trials, 400 per row (seed 23): symbol errors injected vs outcome")
print("  errors  right  detected-failure  wrong-codeword")
for ne in range(0, 6):
    right = fail = wrong = 0
    for _ in range(400):
        m = [random.randrange(16) for _ in range(k)]
        c = encode(m)
        r = c[:]
        for p in random.sample(range(n), ne):
            r[p] ^= random.randrange(1, 16)
        out, status, _ = decode(r)
        if status.startswith("failure"):
            fail += 1
        elif out == c:
            right += 1
        else:
            wrong += 1
    print(f"   {ne}      {right:4d}      {fail:4d}            {wrong:4d}")

# ---- 6. Bit-level view: a burst of bits inside two symbols ----
r = cw[:]
r[6] ^= 0b1111
r[7] ^= 0b1111
out, status, info = decode(r)
print("8 consecutive bit errors spread over symbols 6 and 7:", status, ", correct:", out == cw)
r = cw[:]
r[4] ^= 0b1000
r[5] ^= 0b0001
out, status, info = decode(r)
print("a 2-bit burst straddling the boundary of symbols 4 and 5:", status, ", correct:", out == cw)
