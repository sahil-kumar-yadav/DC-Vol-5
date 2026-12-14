"""Chapter 38 lab: hybrid ARQ with the (7,5) convolutional code and a CRC-8.

Block: 24 message bits + 8 CRC bits + 2 tail bits -> 34 trellis stages -> 68 coded bits (BPSK over AWGN).
Four schemes, at most 4 transmissions per block:
  plain  : one transmission only, no retransmission
  arq    : repeat the whole block on a failed CRC, decode each copy on its own (no combining)
  chase  : repeat the whole block, add the received values of all copies before decoding
  ir     : incremental redundancy: 1st send 51 of the 68 bits (rate 2/3), 2nd the 17 left out, 3rd and 4th the full block
The decoder is the soft Viterbi algorithm with the correlation metric.  Standard library only.
Run:  python3 ch38_harq.py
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
    """y: one accumulated value per coded bit (0 for a bit never received); maximise sum of y*(1-2b)."""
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


def crc8(bits):
    reg = 0
    for b in bits:
        top = ((reg >> 7) & 1) ^ b
        reg = (reg << 1) & 0xFF
        if top:
            reg ^= 0x07
    return [(reg >> k) & 1 for k in range(7, -1, -1)]


def crc_ok(bits):
    return crc8(bits[:24]) == bits[24:]


NCODED = 68
# puncturing pattern for rate 2/3: of every 4 coded bits (2 stages) the last one is left out in the first transmission
FIRST = [i for i in range(NCODED) if i % 4 != 3]
REST = [i for i in range(NCODED) if i % 4 == 3]
SETS = {"plain": [list(range(NCODED))],
        "arq": [list(range(NCODED))] * 4,
        "chase": [list(range(NCODED))] * 4,
        "ir": [FIRST, REST, list(range(NCODED)), list(range(NCODED))]}
print("block: 24 message + 8 CRC bits -> %d coded bits; IR sends %d bits first, then %d, then the full %d twice"
      % (NCODED, len(FIRST), len(REST), NCODED))

rnd = random.Random(38)
FR = 3000
print("simulation: %d blocks per point, seed 38, at most 4 transmissions" % FR)
print("  throughput = message bits delivered correctly per channel bit sent; fail = blocks not delivered correctly")
print(" Es/N0   scheme   mean transmissions   fail     throughput")
for es_db in (-3.0, -2.0, -1.0, 0.0, 1.0):
    sigma = math.sqrt(1 / (2 * 10 ** (es_db / 10)))
    for name in ("plain", "arq", "chase", "ir"):
        sends = SETS[name]
        used_ntx = 0
        chan_bits = 0
        fail = 0
        rnd2 = random.Random(3800 + int(es_db * 10))  # same noise for every scheme at one SNR
        for _ in range(FR):
            m = [rnd2.randrange(2) for _ in range(24)]
            tx_info = m + crc8(m)
            x = conv_encode(tx_info)
            acc = [0.0] * NCODED
            done = False
            for ntx, idx in enumerate(sends, 1):
                chan_bits += len(idx)
                yy = [0.0] * NCODED
                for i in idx:
                    yy[i] = (1 - 2 * x[i]) + rnd2.gauss(0, sigma)
                if name == "arq":
                    acc = yy
                else:
                    acc = [a + b for a, b in zip(acc, yy)]
                dec = viterbi(acc)
                if crc_ok(dec):
                    used_ntx += ntx
                    done = True
                    if dec != tx_info:
                        fail += 1
                    break
            if not done:
                used_ntx += len(sends)
                fail += 1
        thr = 24 * (FR - fail) / chan_bits
        print(f"  {es_db:+.1f} dB  {name:5s}    {used_ntx / FR:6.3f}            {fail / FR:6.4f}   {thr:.4f}")
