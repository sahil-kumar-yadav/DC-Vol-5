"""Chapter 31 lab: LDPC codes -- a tiny cycle code, a Gallager (3,6) code, and bit-flipping decoding.

Standard library only.  Run:  python3 ch31_ldpc.py
"""
import itertools
import random


def gf2_rank(rows, n):
    rows = [r for r in rows]
    rank = 0
    for col in range(n):
        piv = None
        for i in range(rank, len(rows)):
            if (rows[i] >> col) & 1:
                piv = i
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for i in range(len(rows)):
            if i != rank and (rows[i] >> col) & 1:
                rows[i] ^= rows[rank]
        rank += 1
    return rank


def as_int(vars_, n):
    v = 0
    for j in vars_:
        v |= 1 << j
    return v


def four_cycles(checks):
    cnt = 0
    for a, b in itertools.combinations(range(len(checks)), 2):
        common = len(set(checks[a]) & set(checks[b]))
        cnt += common * (common - 1) // 2
    return cnt


# ---- 1. A tiny code: variables = edges of K5, checks = vertices of K5 ----
edges = list(itertools.combinations(range(5), 2))
n1 = len(edges)
checks1 = [[j for j, e in enumerate(edges) if v in e] for v in range(5)]
print("edges of K5 (variable nodes) :", " ".join(f"{i}:{a}{b}" for i, (a, b) in enumerate(edges)))
print("check = vertex; each check joins the 4 edges at that vertex:")
for v, c in enumerate(checks1):
    print(f"  check {v}: variables {c}")
col_w = [sum(1 for c in checks1 if j in c) for j in range(n1)]
print("column weights:", set(col_w), " row weights:", set(len(c) for c in checks1), " 4-cycles in the Tanner graph:", four_cycles(checks1))
rank1 = gf2_rank([as_int(c, n1) for c in checks1], n1)
k1 = n1 - rank1
print(f"rank of H over GF(2): {rank1}  ->  (n, k) = ({n1}, {k1}), rate {k1 / n1:.2f}, density {sum(len(c) for c in checks1) / (5 * n1):.2f}")
words = []
for w in range(1 << n1):
    if all(bin(w & as_int(c, n1)).count("1") % 2 == 0 for c in checks1):
        words.append(w)
print("codewords:", len(words), " (2^k =", 2 ** k1, ")")
wd = {}
for w in words:
    wd[bin(w).count("1")] = wd.get(bin(w).count("1"), 0) + 1
print("weight distribution:", dict(sorted(wd.items())))
tri = [w for w in words if bin(w).count("1") == 3][0]
print("a weight-3 codeword (a triangle):", [edges[j] for j in range(n1) if (tri >> j) & 1])


def bit_flip(checks, n, r, maxit=20):
    r = r[:]
    for it in range(maxit):
        unsat = [sum(r[j] for j in c) % 2 for c in checks]
        if not any(unsat):
            return r, it
        cnt = [0] * n
        deg = [0] * n
        for ci, c in enumerate(checks):
            for j in c:
                deg[j] += 1
                cnt[j] += unsat[ci]
        worst = max(cnt[j] / deg[j] for j in range(n))
        flip = [j for j in range(n) if cnt[j] / deg[j] == worst]
        for j in flip:
            r[j] ^= 1
    return r, maxit


print("bit-flipping on the K5 code (flip the bits with the largest share of failing checks, 20 rounds max)")
ok1 = sum(bit_flip(checks1, n1, [1 if j == i else 0 for j in range(n1)])[0] == [0] * n1 for i in range(n1))
print(f"  all-zero codeword, one error: corrected {ok1} of {n1}")
ok2 = tot2 = 0
for i, j in itertools.combinations(range(n1), 2):
    r = [1 if t in (i, j) else 0 for t in range(n1)]
    ok2 += bit_flip(checks1, n1, r)[0] == [0] * n1
    tot2 += 1
print(f"  all-zero codeword, two errors: corrected {ok2} of {tot2}")

# ---- 2. A Gallager (3,6) code of length 96 ----
def gallager(n, wc, wr, seed):
    rnd = random.Random(seed)
    per = n // wr
    checks = []
    for blk in range(wc):
        perm = list(range(n))
        if blk > 0:
            rnd.shuffle(perm)
        for r_ in range(per):
            checks.append(sorted(perm[r_ * wr:(r_ + 1) * wr]))
    return checks


n2, wc, wr = 96, 3, 6
checks2 = gallager(n2, wc, wr, 31)
rank2 = gf2_rank([as_int(c, n2) for c in checks2], n2)
print(f"Gallager (3,6) code, n = {n2}: {len(checks2)} checks, rank {rank2}, k = {n2 - rank2}, design rate {1 - wc / wr:.2f}, true rate {(n2 - rank2) / n2:.4f}")
print("  4-cycles in the Tanner graph:", four_cycles(checks2), " edges:", sum(len(c) for c in checks2), " density of H:", f"{wr / n2:.4f}")

# ---- 3. Bit flipping on the BSC ----
random.seed(3131)
print("bit-flipping decoding of the n = 96 code on a BSC (all-zero codeword, 400 frames, 50 rounds max)")
print("   p    frames decoded    mean rounds")
for p in (0.01, 0.02, 0.03, 0.05):
    good = 0
    rounds = 0
    for _ in range(400):
        r = [1 if random.random() < p else 0 for _ in range(n2)]
        out, it = bit_flip(checks2, n2, r, 50)
        good += out == [0] * n2
        rounds += it
    print(f"  {p:4.2f}      {good:4d} / 400       {rounds / 400:5.2f}")
