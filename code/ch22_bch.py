"""Chapter 22 lab: GF(16) built by hand, minimal polynomials and a BCH(15,7) code.

Polynomials over GF(2) are integers (bit i = coefficient of x^i).
Standard library only.  Run:  python3 ch22_bch.py
"""
import itertools

PRIM = 0b10011  # x^4 + x + 1
EXP = [0] * 30
LOG = [0] * 16
v = 1
for i in range(15):
    EXP[i] = v
    LOG[v] = i
    v <<= 1
    if v & 16:
        v ^= PRIM
for i in range(15, 30):
    EXP[i] = EXP[i - 15]


def gmul(a, b):
    if a == 0 or b == 0:
        return 0
    return EXP[LOG[a] + LOG[b]]


def ginv(a):
    return EXP[(15 - LOG[a]) % 15]


def pstr(p):
    if p == 0:
        return "0"
    out = []
    for i in range(p.bit_length() - 1, -1, -1):
        if (p >> i) & 1:
            out.append("1" if i == 0 else ("x" if i == 1 else f"x^{i}"))
    return " + ".join(out)


def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def pdivmod(a, g):
    q, dg = 0, g.bit_length()
    while a.bit_length() >= dg:
        sh = a.bit_length() - dg
        q ^= 1 << sh
        a ^= g << sh
    return q, a


# ---- 1. The field GF(16) ----
print("GF(16) from x^4 + x + 1 (alpha = x):  i, alpha^i as bits b3 b2 b1 b0")
for i in range(15):
    print(f"  alpha^{i:<2} = {EXP[i]:04b}")
print("alpha^15 = alpha^0 = 1, so alpha has order 15 (primitive)")
a, b = EXP[5], EXP[7]
print(f"check: alpha^5 * alpha^7 = alpha^12 = {gmul(a, b):04b}, direct table {EXP[12]:04b}")

# ---- 2. Minimal polynomials ----
def minpoly(i):
    conj = []
    j = i % 15
    while j not in conj:
        conj.append(j)
        j = (2 * j) % 15
    poly = [1]  # coefficients in GF(16), lowest power first
    for c in conj:
        root = EXP[c]
        new = [0] * (len(poly) + 1)
        for d, co in enumerate(poly):
            new[d + 1] ^= co
            new[d] ^= gmul(co, root)
        poly = new
    assert all(co in (0, 1) for co in poly)
    return conj, sum(co << d for d, co in enumerate(poly))


print("conjugacy classes and minimal polynomials")
mp = {}
for i in (1, 3, 5, 7, 0):
    conj, p = minpoly(i)
    mp[i] = p
    print(f"  m_{i}(x): roots alpha^{conj} : {pstr(p)}")

# ---- 3. BCH codes of length 15 ----
n = 15
def codewords(g, k):
    return [pmul(m, g) for m in range(1 << k)]


def dmin_of(code):
    return min(bin(c).count("1") for c in code if c)


print("BCH codes of length 15: g(x) = lcm of minimal polynomials of alpha^1 .. alpha^(2t)")
g1 = mp[1]
g2 = pmul(mp[1], mp[3])
g3 = pmul(g2, mp[5])
codes = {}
for t, g in ((1, g1), (2, g2), (3, g3)):
    deg = g.bit_length() - 1
    k = n - deg
    code = codewords(g, k)
    codes[t] = (g, k, code)
    print(f"  t = {t}: ({n},{k}) g = {pstr(g)}  d_min = {dmin_of(code)}  (designed >= {2 * t + 1})")
print("  t = 1 code equals the Hamming (15,11) code of Chapter 20 (d_min 3)")

# ---- 4. Syndromes of the (15,7) code ----
g, k, code = codes[2]
def evalpoly(r, e):
    """r(alpha^e) for a binary polynomial r."""
    s = 0
    for i in range(n):
        if (r >> i) & 1:
            s ^= EXP[(i * e) % 15]
    return s


print("every codeword has S_1..S_4 = 0:", all(all(evalpoly(c, e) == 0 for e in (1, 2, 3, 4)) for c in code))
c = code[0b1011001]  # m(x) = 1 + x^3 + x^4 + x^6 (binary 1011001 read as m_6..m_0)
print("message bits m_0..m_6 = 1001101; codeword c_0..c_14 =", format(c, "015b")[::-1])

# ---- 5. Decoding up to two errors ----
def decode(r):
    S1, S3 = evalpoly(r, 1), evalpoly(r, 3)
    if S1 == 0 and S3 == 0:
        return r, "no error", []
    if S1 != 0 and S3 == gmul(S1, gmul(S1, S1)):
        pos = [LOG[S1]]
    elif S1 == 0:
        return r, "failure", []
    else:
        s13 = gmul(S1, gmul(S1, S1))
        sig2 = gmul(S3 ^ s13, ginv(S1))
        pos = []
        for i in range(n):
            x = EXP[(-i) % 15]  # alpha^(-i)
            if 1 ^ gmul(S1, x) ^ gmul(sig2, gmul(x, x)) == 0:
                pos.append(i)
        if len(pos) != 2:
            return r, "failure", []
    for p in pos:
        r ^= 1 << p
    return r, "corrected", pos


e = (1 << 3) | (1 << 10)
r = c ^ e
S1, S3 = evalpoly(r, 1), evalpoly(r, 3)
print("two errors at positions 3 and 10")
print(f"  S1 = alpha^{LOG[S1]}, S3 = alpha^{LOG[S3]}")
s13 = gmul(S1, gmul(S1, S1))
sig2 = gmul(S3 ^ s13, ginv(S1))
print(f"  sigma(x) = 1 + alpha^{LOG[S1]} x + alpha^{LOG[sig2]} x^2")
out, status, pos = decode(r)
print("  roots found at positions", pos, "->", status, ", correct:", out == c)

single = sum(decode(c ^ (1 << i))[0] == c for i in range(n))
double = sum(decode(c ^ (1 << i) ^ (1 << j))[0] == c for i, j in itertools.combinations(range(n), 2))
print(f"all single errors corrected: {single} of {n}")
print(f"all double errors corrected: {double} of {n * (n - 1) // 2}")
stat = {"corrected to wrong word": 0, "failure": 0, "no error": 0, "right": 0}
for tri in itertools.combinations(range(n), 3):
    r = c
    for i in tri:
        r ^= 1 << i
    out, status, pos = decode(r)
    if status == "failure":
        stat["failure"] += 1
    elif out == c:
        stat["right"] += 1
    else:
        stat["corrected to wrong word"] += 1
print("all 455 triple errors:", stat)

# ---- 6. Block error rate on a BSC ----
from math import comb
for p in (0.05, 0.01):
    q = 1 - p
    ok = sum(comb(n, i) * p ** i * q ** (n - i) for i in range(3))
    print(f"p = {p}: BCH(15,7) block error = P(3 or more errors) = {1 - ok:.3e}   uncoded 7 bits {1 - q ** 7:.3e}")
