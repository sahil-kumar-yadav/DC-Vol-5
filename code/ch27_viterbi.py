"""Chapter 27 lab: the Viterbi algorithm for the (7,5) code, by hand-sized example and by simulation.

Standard library only.  Run:  python3 ch27_viterbi.py
"""
import math
import random

STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]
NAME = {(0, 0): "a", (1, 0): "b", (0, 1): "c", (1, 1): "d"}
INF = float("inf")


def step(state, u):
    u1, u2 = state
    return (u, u1), ((u ^ u1 ^ u2), (u ^ u2))


def encode(msg):
    st = (0, 0)
    out = []
    for u in list(msg) + [0, 0]:
        st, v = step(st, u)
        out.append(v)
    return out


def viterbi(received, metric, verbose=False):
    """received: list of per-stage observations; metric(obs, v) = cost of branch label v.
    Returns decoded message bits (tail removed)."""
    T = len(received)
    pm = {st: (0 if st == (0, 0) else INF) for st in STATES}
    surv = []
    for t, obs in enumerate(received, 1):
        new = {st: INF for st in STATES}
        back = {}
        for st in STATES:
            if pm[st] == INF:
                continue
            for u in (0, 1):
                ns, v = step(st, u)
                cand = pm[st] + metric(obs, v)
                if cand < new[ns]:
                    new[ns] = cand
                    back[ns] = (st, u)
        surv.append(back)
        pm = new
        if verbose:
            print(f"  stage {t}: " + "  ".join(f"{NAME[st]}={pm[st]:g}" if pm[st] < INF else f"{NAME[st]}=-"
                                                for st in STATES))
    st = (0, 0)
    bits = []
    for back in reversed(surv):
        st, u = back[st]
        bits.append(u)
    bits.reverse()
    return bits[:-2]


def hard_metric(obs, v):
    return sum(a != b for a, b in zip(obs, v))


def soft_metric(obs, v):
    return sum((y - (1 - 2 * b)) ** 2 for y, b in zip(obs, v))


def s(v):
    return "".join(map(str, v))


# ---- 1. The worked example of Chapter 26 ----
msg = [1, 0, 1, 1]
sent = encode(msg)
rec = [list(v) for v in sent]
rec[1][1] ^= 1
rec[4][1] ^= 1
print("sent message 1011, coded:", " ".join(s(v) for v in sent))
print("received               :", " ".join(s(v) for v in rec))
print("path metrics (Hamming distance of the best path into each state; - = unreachable):")
dec = viterbi(rec, hard_metric, verbose=True)
print("decoded message:", s(dec), "  correct:", dec == msg)

# ---- 2. Agreement with brute force ----
import itertools
best = min(itertools.product((0, 1), repeat=4),
           key=lambda m: sum(a != b for va, vb in zip(encode(m), rec) for a, b in zip(va, vb)))
print("brute-force closest codeword gives the same message:", list(best) == dec)

# ---- 3. Soft input on one example ----
random.seed(27)
sigma = 0.6
obs = [[(1 - 2 * b) + random.gauss(0, sigma) for b in v] for v in sent]
print("soft observations (sigma = 0.6):", " ".join("(" + ", ".join(f"{y:+.2f}" for y in o) + ")" for o in obs))
print("soft Viterbi decodes:", s(viterbi(obs, soft_metric)))
hard_obs = [[0 if y > 0 else 1 for y in o] for o in obs]
print("hard decisions      :", " ".join(s(v) for v in hard_obs), " -> decodes:", s(viterbi(hard_obs, hard_metric)))

# ---- 4. Simulation ----
def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


random.seed(2727)
BLOCKS, LEN = 1500, 100
print(f"simulation: {BLOCKS} blocks of {LEN} message bits + 2 tail bits, BPSK, AWGN, rate 1/2")
print("Eb/N0   uncoded Q()   hard Viterbi BER   soft Viterbi BER")
for db in (2.0, 3.0, 4.0, 5.0, 6.0):
    ebn0 = 10 ** (db / 10)
    sigma = math.sqrt(1 / (2 * 0.5 * ebn0))
    eh = es = 0
    for _ in range(BLOCKS):
        m = [random.randrange(2) for _ in range(LEN)]
        cw = encode(m)
        y = [[(1 - 2 * b) + random.gauss(0, sigma) for b in v] for v in cw]
        hy = [[0 if q > 0 else 1 for q in o] for o in y]
        eh += sum(a != b for a, b in zip(viterbi(hy, hard_metric), m))
        es += sum(a != b for a, b in zip(viterbi(y, soft_metric), m))
    tot = BLOCKS * LEN
    print(f"{db:4.1f} dB   {Q(math.sqrt(2 * ebn0)):.5f}      {eh / tot:.5f}            {es / tot:.5f}")
