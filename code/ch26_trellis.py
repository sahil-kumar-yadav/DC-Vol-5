"""Chapter 26 lab: the trellis of the (7,5) convolutional code, and maximum-likelihood decoding by brute force.

Standard library only.  Run:  python3 ch26_trellis.py
"""
import itertools


def step(state, u):
    u1, u2 = state
    return (u, u1), ((u ^ u1 ^ u2), (u ^ u2))


def s(v):
    return "".join(map(str, v))


STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]
NAME = {(0, 0): "a", (1, 0): "b", (0, 1): "c", (1, 1): "d"}
K_MSG, TAIL = 4, 2
T = K_MSG + TAIL

# ---- 1. Which states can be reached at each stage ----
print("states: a = 00, b = 10, c = 01, d = 11  (state = last two inputs)")
reach = [{(0, 0)}]
for t in range(1, T + 1):
    nxt = set()
    for st in reach[-1]:
        for u in (0, 1):
            if t > K_MSG and u == 1:
                continue
            nxt.add(step(st, u)[0])
    reach.append(nxt)
for t, r in enumerate(reach):
    print(f"  stage {t}: reachable states {' '.join(sorted(NAME[x] for x in r))}")

# ---- 2. Edges of one full stage ----
print("one full stage has 4 states x 2 branches = 8 edges (input / output):")
for st in STATES:
    row = []
    for u in (0, 1):
        ns, v = step(st, u)
        row.append(f"{u}/{s(v)} -> {NAME[ns]}")
    print(f"  from {NAME[st]}:  " + "   ".join(row))

# ---- 3. All paths = all codewords ----
def encode(msg):
    st = (0, 0)
    out = []
    for u in list(msg) + [0, 0]:
        st, v = step(st, u)
        out.append(v)
    return out


paths = {m: encode(m) for m in itertools.product((0, 1), repeat=K_MSG)}
print(f"paths through the terminated trellis: {len(paths)} = 2^{K_MSG}; each is a codeword of length {2 * T}")
flat = lambda cw: [b for v in cw for b in v]
words = [flat(cw) for cw in paths.values()]
dmin = min(sum(x ^ y for x, y in zip(a, b)) for a, b in itertools.combinations(words, 2))
print("minimum distance between the 16 codewords:", dmin)

# ---- 4. Brute-force maximum-likelihood decoding ----
sent = paths[(1, 0, 1, 1)]
print("sent message 1011, coded:", " ".join(s(v) for v in sent))
received = [list(v) for v in sent]
received[1][1] ^= 1   # stage 2, second bit
received[4][1] ^= 1   # stage 5, second bit
print("received (two bit errors): ", " ".join(s(v) for v in received))
table = []
for m, cw in paths.items():
    d = sum(a != b for va, vb in zip(cw, received) for a, b in zip(va, vb))
    table.append((d, m))
table.sort()
print("Hamming distance from the received word to every path (smallest first):")
for d, m in table:
    print(f"  message {s(m)}  distance {d}")
print("closest path is message", s(table[0][1]), "-> decoded correctly:", table[0][1] == (1, 0, 1, 1),
      "; runner-up distance", table[1][0])

# ---- 5. Work counted ----
print("brute force compares", len(paths), "paths for 4 message bits;")
for kk in (4, 10, 20, 100):
    print(f"  {kk:3d} message bits: 2^{kk} = {2 ** kk:.3e} paths, but at most {4 * 2 * (kk + 2)} edges in the trellis")
