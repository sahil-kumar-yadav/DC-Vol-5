"""Chapter 24 lab: burst errors, burst detection by a polynomial code, and a Fire code.

Polynomials are integers (bit i = coefficient of x^i).
Standard library only.  Run:  python3 ch24_burst.py
"""
def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def pmod(a, g):
    dg = g.bit_length()
    while a.bit_length() >= dg:
        a ^= g << (a.bit_length() - dg)
    return a


def pstr(p):
    out = []
    for i in range(p.bit_length() - 1, -1, -1):
        if (p >> i) & 1:
            out.append("1" if i == 0 else ("x" if i == 1 else f"x^{i}"))
    return " + ".join(out)


# ---- 1. Burst detection: any burst of length <= n-k is detected ----
g = 0b1011  # x^3 + x + 1,  r = 3
r = g.bit_length() - 1
print(f"polynomial code with g(x) = {pstr(g)}, r = n - k = {r} check bits")
print("a burst of length l is x^s b(x) with b(0) = b(l-1) = 1; it is missed iff g divides b(x)")
print("length  patterns b(x)  missed  fraction missed   2^-r = %.4f" % (2 ** -r))
for ell in range(1, 9):
    pats = [b for b in range(1 << (ell - 1), 1 << ell) if b & 1] if ell > 1 else [1]
    missed = sum(1 for b in pats if pmod(b, g) == 0)
    print(f"  {ell:2d}      {len(pats):4d}        {missed:3d}      {missed / len(pats):.4f}")
print("g itself, 1 + x + x^3, is the one length-4 burst that goes unnoticed")

# ---- 2. Cyclic bursts and the Fire code (21,15) ----
n = 21
g1 = 0b1001      # x^3 + 1  (2b - 1 = 3 with b = 2)
g2 = 0b1011      # x^3 + x + 1, period 7
gf = pmul(g1, g2)
xn1 = (1 << n) | 1
print("Fire code with b = 2: g(x) = (x^3 + 1)(x^3 + x + 1) =", pstr(gf))
print("  degree", gf.bit_length() - 1, "so (n, k) = (21, 15); g divides x^21 + 1:", pmod(xn1, gf) == 0)


def cyclic_bursts(b, n):
    """All cyclic bursts of length <= b as sets (integers) of positions."""
    out = set()
    for s in range(n):
        for ell in range(1, b + 1):
            core = range(1 << (ell - 1), 1 << ell) if ell > 1 else [1]
            for pat in core:
                if ell > 1 and not pat & 1:
                    continue
                w = 0
                for i in range(ell):
                    if (pat >> i) & 1:
                        w |= 1 << ((s + i) % n)
                out.add(w)
    return out


for b in (1, 2, 3):
    bursts = cyclic_bursts(b, n)
    syn = {}
    ok = True
    for e in bursts:
        sy = pmod(e, gf)
        if sy == 0 or sy in syn:
            ok = False
        syn[sy] = e
    print(f"  bursts of length <= {b}: {len(bursts):3d} patterns, syndromes distinct and non-zero: {ok}"
          f"   (non-zero syndromes available: {2 ** (gf.bit_length() - 1) - 1})")

# ---- 3. Decoding one burst with the Fire code ----
import random
random.seed(24)
m = 0b101100111010011  # 15 message bits
sh = m << 6
c = sh ^ pmod(sh, gf)
print("a Fire codeword has zero syndrome:", pmod(c, gf) == 0)
bursts = cyclic_bursts(2, n)
table = {pmod(e, gf): e for e in bursts}
e = (1 << 9) | (1 << 10)
r = c ^ e
sy = pmod(r, gf)
print("burst of length 2 at positions 9 and 10: syndrome", format(sy, "06b")[::-1], "(s_0 first)")
print("  table gives burst positions", [i for i in range(n) if (table[sy] >> i) & 1])
print("  corrected word equals sent word:", r ^ table[sy] == c)
e = (1 << 20) | 1  # wraps around the end of the block
r = c ^ e
print("burst wrapping around the block end (positions 20 and 0): corrected:",
      r ^ table[pmod(r, gf)] == c)

# ---- 4. Reiger bound and a counting limit ----
print("burst-correcting ability needs n - k >= 2b (Reiger bound); the Fire code has n - k = 6")
for b in (1, 2, 3, 4):
    print(f"  b = {b}: n - k >= {2 * b}; non-zero burst patterns of length <= {b} per block of 21:"
          f" {len(cyclic_bursts(b, n))}")
