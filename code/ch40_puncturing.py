"""Chapter 40 lab: rate matching by puncturing the (7,5) convolutional code (rates 1/2, 2/3, 3/4),
and the rates of two concatenated schemes.

Standard library only.  Run:  python3 ch40_puncturing.py
"""
import math
import random

STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]
INF = float("inf")


def cstep(state, u):
    u1, u2 = state
    return (u, u1), ((u ^ u1 ^ u2), (u ^ u2))


def conv_encode(bits):
    st = (0, 0)
    out = []
    for u in list(bits) + [0, 0]:
        st, v = cstep(st, u)
        out.extend(v)
    return out


def viterbi(y):
    """y: one value per mother-code bit; 0.0 for a punctured bit (it adds nothing to any metric)."""
    pm = {st: (0.0 if st == (0, 0) else INF) for st in STATES}
    surv = []
    for t in range(len(y) // 2):
        o1, o2 = y[2 * t], y[2 * t + 1]
        new = {st: INF for st in STATES}
        back = {}
        for st in STATES:
            if pm[st] == INF:
                continue
            for u in (0, 1):
                ns, v = cstep(st, u)
                c = pm[st] - o1 * (1 - 2 * v[0]) - o2 * (1 - 2 * v[1])
                if c < new[ns]:
                    new[ns] = c
                    back[ns] = (st, u)
        surv.append(back)
        pm = new
    st = (0, 0)
    bits = []
    for back in reversed(surv):
        st, u = back[st]
        bits.append(u)
    bits.reverse()
    return bits[:-2]


# puncturing patterns, applied cyclically to the stream  v1(1) v2(1) v1(2) v2(2) ...   1 = send, 0 = leave out
PATTERNS = {"1/2": [1, 1], "2/3": [1, 1, 1, 0], "3/4": [1, 1, 1, 0, 0, 1]}
print("mother code (7,5), rate 1/2. Puncturing patterns (1 = sent), applied cyclically to the coded stream:")
for name, p in PATTERNS.items():
    kept = sum(p)
    print(f"  rate {name}: pattern {''.join(map(str, p))}  keeps {kept} of every {len(p)} coded bits  "
          f"-> {len(p) // 2} message bits per {kept} sent bits = rate {len(p) // 2}/{kept}")

BLK, NBLK = 200, 500
rnd = random.Random(40)
print("simulation: %d blocks of %d message bits per point (%d bits), soft Viterbi, seed 40" % (NBLK, BLK, NBLK * BLK))
print("  Eb/N0 uses the rate of each scheme (rate = message bits per sent bit, tail bits ignored)")
print(" Eb/N0     rate 1/2          rate 2/3          rate 3/4")
curves = {name: [] for name in PATTERNS}
for e in (3.0, 4.0, 5.0, 6.0):
    row = []
    for name, pat in PATTERNS.items():
        rate = (len(pat) // 2) / sum(pat)
        sigma = math.sqrt(1 / (2 * rate * 10 ** (e / 10)))
        errs = 0
        for _ in range(NBLK):
            m = [rnd.randrange(2) for _ in range(BLK)]
            x = conv_encode(m)
            y = []
            for i, b in enumerate(x):
                if pat[i % len(pat)]:
                    y.append((1 - 2 * b) + rnd.gauss(0, sigma))
                else:
                    y.append(0.0)
            errs += sum(a != c for a, c in zip(viterbi(y), m))
        curves[name].append((e, errs / (NBLK * BLK)))
        row.append(f"{errs / (NBLK * BLK):.2e} ({errs:4d})")
    print(f"  {e:.1f} dB   " + "   ".join(row))

print("Eb/N0 needed for BER 1e-3 (log-linear interpolation between the simulated points) and the cost of puncturing:")
need = {}
for name, pts in curves.items():
    for (e1, b1), (e2, b2) in zip(pts, pts[1:]):
        if b2 <= 1e-3 <= b1:
            need[name] = e1 + (e2 - e1) * (math.log10(b1) - math.log10(1e-3)) / (math.log10(b1) - math.log10(b2))
for name in PATTERNS:
    print(f"  rate {name}: {need[name]:.2f} dB   (+{need[name] - need['1/2']:.2f} dB relative to rate 1/2)")
print("rates of two concatenated schemes (product of the component rates):")
print("  RS(255,223) with a rate-1/2 convolutional code: 223/255 x 1/2 = %.4f" % (223 / 255 * 0.5))
print("  RS(15,11) with the (7,5) code (Chapter 36, tail ignored): 11/15 x 1/2 = %.4f" % (11 / 15 * 0.5))
