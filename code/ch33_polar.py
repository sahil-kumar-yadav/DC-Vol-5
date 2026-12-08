"""Chapter 33 lab: channel polarisation on the binary erasure channel and polar encoding.

Natural-order polar transform: x = u F^{(x)n} with F = [[1,0],[1,1]], computed recursively as
x = ( enc(u_a + u_b), enc(u_b) ) where u = (u_a, u_b).
Standard library only.  Run:  python3 ch33_polar.py
"""
import itertools


def s(v):
    return "".join(map(str, v))


def enc(u):
    n = len(u)
    if n == 1:
        return list(u)
    h = n // 2
    a, b = u[:h], u[h:]
    return enc([x ^ y for x, y in zip(a, b)]) + enc(b)


def polarise(eps, n):
    """Erasure probabilities z_i of the N = 2^n synthetic channels (index i, MSB first)."""
    z = [eps]
    for _ in range(n):
        nz = []
        for e in z:
            nz.append(2 * e - e * e)    # minus (worse)
            nz.append(e * e)            # plus (better)
        z = nz
    return z


# ---- 1. One step on a BEC(0.5) ----
e = 0.5
print(f"one step: two uses of a BEC({e}) become a worse channel (minus) and a better channel (plus)")
print(f"  minus: erasure prob 2e - e^2 = {2 * e - e * e}   plus: e^2 = {e * e}   sum of capacities: {(1 - (2 * e - e * e)) + (1 - e * e)} = 2(1 - e) = {2 * (1 - e)}")

# ---- 2. N = 8 ----
z8 = polarise(0.5, 3)
print("N = 8, BEC(0.5): erasure probability of each synthetic channel (index in binary, 0 = minus, 1 = plus at each level)")
for i, z in enumerate(z8):
    print(f"  u_{i} ({format(i, '03b')}): z = {z:.5f}   capacity {1 - z:.5f}")
print("  sum of capacities:", f"{sum(1 - z for z in z8):.5f}", " N (1 - e) =", 8 * 0.5)
order = sorted(range(8), key=lambda i: z8[i])
info = sorted(order[:4])
print("  the 4 best channels (information set):", info, "  frozen:", sorted(order[4:]))

# ---- 3. The transform and an encoding ----
print("rows of the transform F^(x)3 (row i = codeword for u = e_i), with weights")
for i in range(8):
    u = [1 if j == i else 0 for j in range(8)]
    r = enc(u)
    print(f"  row {i}: {s(r)}  weight {sum(r)}")
msg = [1, 0, 1, 1]
u = [0] * 8
for pos, b in zip(info, msg):
    u[pos] = b
x = enc(u)
print("message", s(msg), "-> u =", s(u), "(frozen bits 0) -> codeword x =", s(x))
words = []
for m in itertools.product((0, 1), repeat=4):
    uu = [0] * 8
    for pos, b in zip(info, m):
        uu[pos] = b
    words.append(enc(uu))
print("the (8,4) polar code: 16 codewords, d_min =", min(sum(w) for w in words if any(w)),
      ", weights:", sorted(set(sum(w) for w in words)))

# ---- 4. Polarisation as N grows ----
print("fraction of synthetic channels of a BEC(0.5) that are good / bad / in between")
print("   N       z < 1e-3   z > 1 - 1e-3   in between   fraction good")
for n in (3, 6, 10, 14):
    z = polarise(0.5, n)
    N = len(z)
    good = sum(1 for v in z if v < 1e-3)
    bad = sum(1 for v in z if v > 1 - 1e-3)
    print(f" {N:6d}     {good:6d}     {bad:6d}        {N - good - bad:6d}       {good / N:.4f}")
print("capacity of BEC(0.5) is 0.5; the good fraction approaches it from below as N grows")
