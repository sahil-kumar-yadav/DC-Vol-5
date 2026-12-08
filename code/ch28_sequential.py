"""Chapter 28 lab: the stack algorithm (sequential decoding) with the Fano metric.

Standard library only.  Run:  python3 ch28_sequential.py
"""
import heapq
import math
import random


def make_code(gens, K):
    """gens: list of generator bit-tuples of length K (newest input bit first)."""
    def step(state, u):
        window = (u,) + state            # state = previous K-1 inputs, newest first
        v = tuple(sum(g[i] * window[i] for i in range(K)) % 2 for g in gens)
        return window[:K - 1], v
    return step


def encode(step, K, bits):
    st = (0,) * (K - 1)
    out = []
    for u in list(bits) + [0] * (K - 1):
        st, v = step(st, u)
        out.append(v)
    return out


def fano_metrics(p, rate):
    match = math.log2(2 * (1 - p)) - rate
    miss = math.log2(2 * p) - rate
    return match, miss


def stack_decode(step, K, rec, p, rate, nbits, limit=200000, verbose=False):
    match, miss = fano_metrics(p, rate)
    start = (0,) * (K - 1)
    stack = [(-0.0, 0, start, ())]
    ext = 0
    while stack:
        negm, depth, st, path = heapq.heappop(stack)
        if depth == len(rec):
            return list(path[:nbits]), ext
        if ext >= limit:
            return None, ext
        ext += 1
        if verbose:
            print(f"  extend #{ext}: depth {depth}, metric {-negm:+.3f}, path {''.join(map(str, path)) or '-'}")
        for u in ((0, 1) if depth < nbits else (0,)):
            ns, v = step(st, u)
            bm = sum(match if a == b else miss for a, b in zip(v, rec[depth]))
            heapq.heappush(stack, (negm - bm, depth + 1, ns, path + (u,)))
    return None, ext


def s(v):
    return "".join(map(str, v))


# ---- 1. The Fano branch metrics ----
rate = 0.5
for p in (0.1, 0.05, 0.02):
    mt, ms = fano_metrics(p, rate)
    print(f"p = {p}: matching bit {mt:+.3f}, mismatching bit {ms:+.3f}  (rate {rate}, log base 2)")

# ---- 2. Worked example on the (7,5) code ----
step75 = make_code([(1, 1, 1), (1, 0, 1)], 3)
msg = [1, 0, 1, 1]
sent = encode(step75, 3, msg)
rec = [list(v) for v in sent]
rec[1][1] ^= 1
rec[4][1] ^= 1
print("sent  :", " ".join(s(v) for v in sent))
print("recvd :", " ".join(s(v) for v in rec))
dec, ext = stack_decode(step75, 3, rec, 0.1, rate, len(msg), verbose=True)
print("decoded:", s(dec), " node extensions:", ext)
print("Viterbi on the same terminated trellis computes 28 branch metrics (Chapter 26)")

# ---- 3. The K = 7 code (171, 133) octal ----
K = 7
g171 = tuple(int(c) for c in format(0o171, "07b"))
g133 = tuple(int(c) for c in format(0o133, "07b"))
print("K = 7 generators: 171 octal =", s(g171), ", 133 octal =", s(g133))
step7 = make_code([g171, g133], K)
random.seed(28)
NB, L = 150, 100
print(f"stack decoding of {NB} blocks of {L} bits (+6 tail), BSC, seed 28; Viterbi would do 128 branch metrics per bit")
print("   p    blocks right  gave up   mean ext/bit   99th pct ext/bit   max ext/bit")
for p in (0.01, 0.03, 0.05, 0.07):
    right = gaveup = 0
    per = []
    for _ in range(NB):
        m = [random.randrange(2) for _ in range(L)]
        cw = encode(step7, K, m)
        r = [[b ^ (random.random() < p) for b in v] for v in cw]
        d, e = stack_decode(step7, K, r, p, rate, L, limit=60000)
        per.append(e / L)
        if d is None:
            gaveup += 1
        elif d == m:
            right += 1
    per.sort()
    print(f"  {p:4.2f}   {right:4d}        {gaveup:4d}      {sum(per) / len(per):8.2f}        {per[int(0.99 * len(per)) - 1]:8.2f}          {per[-1]:8.2f}")
