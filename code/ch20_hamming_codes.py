"""Chapter 20 lab: Hamming codes, extended Hamming code and hard-decision performance.

Standard library only.  Run:  python3 ch20_hamming_codes.py
"""
import itertools
import math
import random


def s(v):
    return "".join(map(str, v))


def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


# ---- 1. Construction: columns of H are all non-zero m-bit numbers ----
print("Hamming codes (n, k) = (2^m - 1, 2^m - 1 - m)")
for m in range(2, 7):
    n = 2 ** m - 1
    print(f"  m = {m}: ({n}, {n - m}), rate {(n - m) / n:.4f}, redundancy {m} bit")


def hamming_H(m):
    """Columns are the numbers 1..2^m-1 written in binary (most significant bit first)."""
    n = 2 ** m - 1
    return [[(c >> (m - 1 - i)) & 1 for c in range(1, n + 1)] for i in range(m)]


H = hamming_H(3)
n = 7
print("H for m = 3 (column j is the binary number j):")
for row in H:
    print("  " + s(row))


def syn(r, H):
    return tuple(sum(a * b for a, b in zip(r, row)) % 2 for row in H)


def decode(r, H):
    sy = syn(r, H)
    pos = int("".join(map(str, sy)), 2)
    r = list(r)
    if pos:
        r[pos - 1] ^= 1
    return tuple(r), pos


# find the 16 codewords by brute force
code = [w for w in itertools.product((0, 1), repeat=7) if syn(w, H) == (0, 0, 0)]
print(f"codewords: {len(code)}, d_min = {min(sum(w) for w in code if any(w))}")

# ---- 2. Single errors are corrected, double errors are not ----
c = code[9]
good = 0
for i in range(n):
    r = list(c)
    r[i] ^= 1
    d, pos = decode(tuple(r), H)
    good += d == c
print(f"codeword {s(c)}: {good} of {n} single errors corrected; the syndrome read as a number is the position")
fix = 0
for i, j in itertools.combinations(range(n), 2):
    r = list(c)
    r[i] ^= 1
    r[j] ^= 1
    d, _ = decode(tuple(r), H)
    fix += d == c
print(f"double errors: {fix} of {n * (n - 1) // 2} corrected; every one is turned into a different code word")

# ---- 3. Extended Hamming (8,4): overall parity bit added ----
ext = [w + (sum(w) % 2,) for w in code]
print(f"extended code: {len(ext)} words of length 8, d_min = {min(sum(w) for w in ext if any(w))}, "
      f"weights {sorted({sum(w) for w in ext})}")
single_ok = double_flag = 0
for c8 in ext[:1] + ext[9:10]:
    for i in range(8):
        r = list(c8)
        r[i] ^= 1
        sy = syn(tuple(r[:7]), H)
        parity_bad = sum(r) % 2
        if parity_bad:
            single_ok += 1
    for i, j in itertools.combinations(range(8), 2):
        r = list(c8)
        r[i] ^= 1
        r[j] ^= 1
        if sum(r) % 2 == 0 and (any(syn(tuple(r[:7]), H)) or r[7] != sum(r[:7]) % 2):
            double_flag += 1
print(f"extended code: a single error always breaks overall parity ({single_ok} of 16 tests); "
      f"double errors flagged as uncorrectable: {double_flag} of 56 tests")

# ---- 4. Block error probability on a BSC ----
print("(7,4) Hamming code on BSC(p): exact block error = P(2 or more errors)")
for p in (0.1, 0.01, 0.001):
    pe = 1 - (1 - p) ** 7 - 7 * p * (1 - p) ** 6
    print(f"  p = {p}: coded block {pe:.3e}, uncoded 4 bits {1 - (1 - p) ** 4:.3e}")

# ---- 5. Hard-decision BPSK: coded against uncoded bit error rate ----
# message bits are the first four bits of a codeword (systematic positions 3,5,6,7 in this H)
msg_pos = [2, 4, 5, 6]
enc = {}
for m in itertools.product((0, 1), repeat=4):
    for w in code:
        if tuple(w[i] for i in msg_pos) == m:
            enc[m] = w
random.seed(20)
N = 150000
R = 4 / 7
print("Eb/N0  uncoded BER   coded p     Hamming(7,4) message-bit BER (simulated)")
for ebn0_db in (4, 6, 8):
    ebn0 = 10 ** (ebn0_db / 10)
    p_un = Q(math.sqrt(2 * ebn0))
    p_ch = Q(math.sqrt(2 * R * ebn0))
    errs = 0
    for _ in range(N):
        m = tuple(random.getrandbits(1) for _ in range(4))
        c = enc[m]
        r = tuple(b ^ (random.random() < p_ch) for b in c)
        d, _ = decode(r, H)
        errs += sum(d[i] != m[t] for t, i in enumerate(msg_pos))
    print(f"{ebn0_db:4d} dB  {p_un:.6f}   {p_ch:.6f}   {errs / (4 * N):.6f}")
