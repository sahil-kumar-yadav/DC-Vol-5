"""Chapter 19 lab: syndrome decoding with a coset-leader table, (6,3) code.

Standard library only.  Run:  python3 ch19_syndrome.py
"""
import itertools
import random


def s(v):
    return "".join(map(str, v))


def syn(r, H):
    return tuple(sum(r[j] * row[j] for j in range(len(r))) % 2 for row in H)


G = [(1, 0, 0, 1, 1, 0), (0, 1, 0, 0, 1, 1), (0, 0, 1, 1, 0, 1)]
H = [(1, 0, 1, 1, 0, 0), (1, 1, 0, 0, 1, 0), (0, 1, 1, 0, 0, 1)]
n, k = 6, 3
code = sorted({tuple(sum(m[i] * G[i][j] for i in range(k)) % 2 for j in range(n))
               for m in itertools.product((0, 1), repeat=k)})
print("H =", " / ".join(s(r) for r in H))
print("code words:", " ".join(s(c) for c in code))
print("all words pass the check:", all(syn(c, H) == (0, 0, 0) for c in code))

# ---- 1. Standard array ----
patterns = sorted(itertools.product((0, 1), repeat=n), key=lambda v: (sum(v), v))
leaders = {}
for e in patterns:
    sy = syn(e, H)
    if sy not in leaders:
        leaders[sy] = e
print("syndrome -> coset leader (lowest weight, first found)")
for sy in sorted(leaders):
    print(f"  {s(sy)} -> {s(leaders[sy])}  (weight {sum(leaders[sy])})")
n_by_weight = {}
for e in leaders.values():
    n_by_weight[sum(e)] = n_by_weight.get(sum(e), 0) + 1
print("coset leaders by weight:", dict(sorted(n_by_weight.items())))

print("standard array (row = coset, first column = leader):")
for sy in sorted(leaders):
    e = leaders[sy]
    row = [tuple((a + b) % 2 for a, b in zip(e, c)) for c in code]
    print("  " + " ".join(s(w) for w in row))

# ---- 2. One decoding by hand ----
c = code[5]
r = list(c)
r[1] ^= 1
sy = syn(r, H)
dec = tuple((a + b) % 2 for a, b in zip(r, leaders[sy]))
print(f"sent {s(c)}, received {s(r)}, syndrome {s(sy)}, leader {s(leaders[sy])}, decoded {s(dec)}, correct: {dec == c}")

# ---- 3. Exact and simulated block error probability ----
def p_correct(p):
    return sum(p ** sum(e) * (1 - p) ** (n - sum(e)) for e in leaders.values())


random.seed(19)
print("BSC(p): exact P(block error) from the leaders, simulated, and uncoded 3 bits")
for p in (0.05, 0.02):
    N = 200000
    wrong = 0
    for _ in range(N):
        e = tuple(1 if random.random() < p else 0 for _ in range(n))
        if leaders[syn(e, H)] != e:
            wrong += 1
    print(f"  p = {p}: exact {1 - p_correct(p):.5f}, simulated {wrong / N:.5f}, uncoded {1 - (1 - p) ** 3:.5f}")

# ---- 4. Error detection only ----
print("detection only: error patterns missed (themselves code words):", sum(1 for e in patterns if any(e) and syn(e, H) == (0, 0, 0)), "of", 2 ** n - 1)
