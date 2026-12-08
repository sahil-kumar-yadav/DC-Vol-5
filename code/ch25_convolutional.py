"""Chapter 25 lab: the rate-1/2, constraint length 3 convolutional code with generators (7, 5) octal.

State = (u_{t-1}, u_{t-2}).  Output pair (v1, v2) = (u_t + u_{t-1} + u_{t-2}, u_t + u_{t-2}) mod 2.
Standard library only.  Run:  python3 ch25_convolutional.py
"""
import heapq

G1, G2 = (1, 1, 1), (1, 0, 1)   # 7 and 5 in octal


def step(state, u):
    u1, u2 = state
    window = (u, u1, u2)
    v1 = sum(a * b for a, b in zip(G1, window)) % 2
    v2 = sum(a * b for a, b in zip(G2, window)) % 2
    return (u, u1), (v1, v2)


def encode(bits, tail=True):
    state = (0, 0)
    out = []
    seq = list(bits) + ([0, 0] if tail else [])
    for u in seq:
        state, v = step(state, u)
        out.append(v)
    return out, state


def s(v):
    return "".join(map(str, v))


# ---- 1. Generators and impulse responses ----
print("generators: g1 = 111 (octal 7), g2 = 101 (octal 5); memory 2, constraint length K = 3")
out, _ = encode([1, 0, 0, 0])
print("impulse response (input 1 0 0 0):", " ".join(s(v) for v in out[:3]), "  -> v1 = 1 1 1, v2 = 1 0 1")

# ---- 2. State table ----
print("state  input  output  next state")
for st in [(0, 0), (1, 0), (0, 1), (1, 1)]:
    for u in (0, 1):
        ns, v = step(st, u)
        print(f"  {s(st)}     {u}      {s(v)}      {s(ns)}")

# ---- 3. Encoding a message ----
msg = [1, 0, 1, 1]
state = (0, 0)
print("encoding message 1 0 1 1 followed by two flushing zeros")
print("  t  input  state  output")
seq = msg + [0, 0]
coded = []
for t, u in enumerate(seq, 1):
    ns, v = step(state, u)
    print(f"  {t}    {u}     {s(state)}     {s(v)}")
    coded.append(v)
    state = ns
print("  final state", s(state), " coded sequence:", " ".join(s(v) for v in coded))
print(f"  {len(msg)} message bits -> {2 * len(seq)} coded bits: rate {len(msg) / (2 * len(seq)):.4f}"
      f" (tends to 1/2 for long messages)")

# ---- 4. Linearity ----
a, _ = encode([1, 0, 1, 1])
b, _ = encode([0, 1, 1, 0])
ab, _ = encode([1, 1, 0, 1])
sumab = [tuple(x ^ y for x, y in zip(p, q)) for p, q in zip(a, b)]
print("linearity: code(1011) + code(0110) = code(1101):", sumab == ab)

# ---- 5. Free distance by shortest path (Dijkstra on the state diagram) ----
def wt(v):
    return sum(v)


dist = {}
ns, v = step((0, 0), 1)
heap = [(wt(v), ns)]
best = None
while heap:
    d, st = heapq.heappop(heap)
    if st in dist:
        continue
    dist[st] = d
    if st == (0, 0):
        best = d
        break
    for u in (0, 1):
        n2, v2 = step(st, u)
        if n2 not in dist:
            heapq.heappush(heap, (d + wt(v2), n2))
print("free distance (lightest path that leaves state 00 and returns to it):", best)

# ---- 6. Counting paths by weight ----
counts = {}
def dfs(st, w, length, maxlen):
    for u in (0, 1):
        n2, v = step(st, u)
        w2 = w + wt(v)
        if n2 == (0, 0):
            counts[w2] = counts.get(w2, 0) + 1
        elif length + 1 < maxlen:
            dfs(n2, w2, length + 1, maxlen)


ns, v = step((0, 0), 1)
dfs(ns, wt(v), 1, 14)
print("paths that leave state 00 once and return to it, by weight (paths up to 14 steps):")
for w in range(5, 11):
    print(f"  weight {w}: {counts.get(w, 0)} paths   (formula 2^(w-5) = {2 ** (w - 5)})")

# ---- 7. The lightest path ----
print("the weight-5 path: input 1 0 0 gives output", " ".join(s(v) for v in encode([1, 0, 0])[0][:3]),
      "(weights 2 + 1 + 2)")
