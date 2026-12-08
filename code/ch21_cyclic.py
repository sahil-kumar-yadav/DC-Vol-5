"""Chapter 21 lab: cyclic codes as polynomial codes over GF(2).

A polynomial is stored as an integer: bit i is the coefficient of x^i.
Standard library only.  Run:  python3 ch21_cyclic.py
"""
import itertools


def pstr(p):
    if p == 0:
        return "0"
    terms = []
    for i in range(p.bit_length() - 1, -1, -1):
        if (p >> i) & 1:
            terms.append("1" if i == 0 else ("x" if i == 1 else f"x^{i}"))
    return " + ".join(terms)


def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def pdivmod(a, g):
    q = 0
    dg = g.bit_length()
    while a.bit_length() >= dg:
        sh = a.bit_length() - dg
        q ^= 1 << sh
        a ^= g << sh
    return q, a


def word(p, n):
    """Coefficient list c_0 ... c_{n-1} written as a string, c_0 first."""
    return "".join(str((p >> i) & 1) for i in range(n))


n, k = 7, 4
g = 0b1011  # x^3 + x + 1
print("g(x) =", pstr(g))

# ---- 1. g divides x^7 + 1 ----
xn1 = (1 << n) | 1
q, r = pdivmod(xn1, g)
print("x^7 + 1 =", pstr(xn1))
print("  divided by g: quotient", pstr(q), ", remainder", r)
print("  factors:", pstr(0b11), "|", pstr(0b1011), "|", pstr(0b1101),
      " product check:", pmul(pmul(0b11, 0b1011), 0b1101) == xn1)

# ---- 2. Non-systematic encoding c(x) = m(x) g(x) ----
print("non-systematic encoding c(x) = m(x) g(x)  (words written c_0 first)")
code = []
for m in range(16):
    c = pmul(m, g)
    code.append(c)
    if m in (0, 1, 2, 3, 5, 15):
        print(f"  m(x) = {pstr(m):<18} c(x) = {pstr(c):<32} {word(c, n)}")
print("  number of distinct codewords:", len(set(code)))

# ---- 3. Cyclic property ----
def rot(c, n):
    return ((c << 1) | (c >> (n - 1))) & ((1 << n) - 1)


closed = all(rot(c, n) in set(code) for c in code)
print("cyclic shift of every codeword is a codeword:", closed)
w = [bin(c).count("1") for c in code]
print("weights:", sorted(w), " d_min =", min(x for x in w if x))
c0 = code[1]
print("orbit of g(x) under cyclic shift:")
c = c0
for i in range(n):
    print("  ", i, word(c, n))
    c = rot(c, n)

# ---- 4. Systematic encoding: c(x) = x^(n-k) m(x) + remainder ----
print("systematic encoding: parity = x^3 m(x) mod g(x)")
for m in (0b0001, 0b1101, 0b1111):
    sh = m << (n - k)
    _, par = pdivmod(sh, g)
    c = sh ^ par
    print(f"  m(x) = {pstr(m):<18} parity {word(par, n - k)}  codeword {word(c, n)}"
          f"  in code: {c in set(code)}")

# ---- 5. Syndrome = remainder of r(x) mod g(x) ----
print("syndrome of each single error x^j (remainder mod g):")
tab = {}
for j in range(n):
    _, sy = pdivmod(1 << j, g)
    tab[sy] = j
    print(f"  e(x) = x^{j}  syndrome {word(sy, 3)}")
print("  all 7 syndromes distinct and non-zero:", len(tab) == 7 and 0 not in tab)

# ---- 6. One complete decoding ----
m = 0b1011
c = pmul(m, g)
e = 1 << 5
r = c ^ e
_, sy = pdivmod(r, g)
print("decoding example: sent", word(c, n), " error at position 5, received", word(r, n))
print("  syndrome", word(sy, 3), "-> error position", tab[sy])
fixed = r ^ (1 << tab[sy])
print("  corrected", word(fixed, n), " correct:", fixed == c)

# ---- 7. Shift-register encoder trace (division circuit) ----
print("division circuit for g = x^3 + x + 1, input message bits highest power first")
reg = [0, 0, 0]
msg = [1, 1, 0, 1]  # m(x) = x^3 + x^2 + 1, highest power first
print("  step  in  reg(x^0 x^1 x^2)")
for t, b in enumerate(msg):
    fb = b ^ reg[2]
    reg = [fb, reg[0] ^ fb, reg[1]]
    print(f"   {t + 1}    {b}   {reg[0]}{reg[1]}{reg[2]}")
_, par = pdivmod((0b1101) << 3, g)
print("  final register", "".join(map(str, reg)), " parity by division", word(par, 3))
