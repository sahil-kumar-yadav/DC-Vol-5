"""Chapter 9 lab: run-length encoding of a black-and-white scan line.

Standard library only.  Run:  python3 ch09_run_length.py
"""
import heapq
import math
import random
from collections import Counter
from itertools import groupby


def hb(p):
    return 0.0 if p in (0.0, 1.0) else -p * math.log2(p) - (1 - p) * math.log2(1 - p)


def rle_encode(line):
    """List of (symbol, run length)."""
    return [(k, len(list(g))) for k, g in groupby(line)]


def rle_decode(runs):
    return "".join(k * n for k, n in runs)


def huffman_lengths(counts):
    """Codeword length for each key, from a Huffman tree on the counts."""
    heap = [(c, i, (k,)) for i, (k, c) in enumerate(counts.items())]
    heapq.heapify(heap)
    lengths = {k: 0 for k in counts}
    tick = len(heap)
    if len(heap) == 1:
        return {k: 1 for k in counts}
    while len(heap) > 1:
        c1, _, g1 = heapq.heappop(heap)
        c2, _, g2 = heapq.heappop(heap)
        for k in g1 + g2:
            lengths[k] += 1
        heapq.heappush(heap, (c1 + c2, tick, g1 + g2))
        tick += 1
    return lengths


# ---- 1. One scan line by hand ----------------------------------------------------------
line = "W" * 10 + "B" * 3 + "W" * 14 + "B" * 2 + "W" * 11
runs = rle_encode(line)
print(f"scan line of {len(line)} pixels: {len(runs)} runs")
print("runs:", " ".join(f"{k}{n}" for k, n in runs))
print(f"raw: {len(line)} bit; run lengths in 6-bit counters, first colour implied: "
      f"{6 * len(runs)} bit; ratio {len(line) / (6 * len(runs)):.2f}")
print("round trip ok:", rle_decode(runs) == line)

# ---- 2. When RLE fails ----------------------------------------------------------------------
alt = "WB" * 20
r = rle_encode(alt)
print(f"alternating line: {len(alt)} pixels, {len(r)} runs -> {6 * len(r)} bit "
      f"({6 * len(r) / len(alt):.1f} times larger than raw)")

# ---- 3. A scan line from a two-state Markov source -----------------------------------------------
p_ww, p_bb = 0.95, 0.80
pi_w = (1 - p_bb) / ((1 - p_ww) + (1 - p_bb))
rate = pi_w * hb(1 - p_ww) + (1 - pi_w) * hb(1 - p_bb)
print(f"stay probabilities: white {p_ww}, black {p_bb}")
print(f"stationary P(white) = {pi_w:.4f}; entropy rate = {rate:.4f} bit/pixel")
print(f"mean run length: white {1 / (1 - p_ww):.1f}, black {1 / (1 - p_bb):.1f}")
print(f"entropy per run: white {hb(1 - p_ww) / (1 - p_ww):.3f} bit, "
      f"black {hb(1 - p_bb) / (1 - p_bb):.3f} bit")

random.seed(9)
N = 20000
pix, cur = [], "W"
for _ in range(N):
    pix.append(cur)
    stay = p_ww if cur == "W" else p_bb
    if random.random() >= stay:
        cur = "B" if cur == "W" else "W"
line = "".join(pix)
runs = rle_encode(line)
wr = [n for k, n in runs if k == "W"]
br = [n for k, n in runs if k == "B"]
print(f"simulated {N} pixels: {len(runs)} runs; white pixels {line.count('W') / N:.4f}")
print(f"mean run length: white {sum(wr) / len(wr):.2f}, black {sum(br) / len(br):.2f}")
print("round trip ok:", rle_decode(runs) == line)

# ---- 4. Run lengths into a Huffman code, one table per colour ------------------------------------------
total = 0
for name, rl in (("white", wr), ("black", br)):
    cnt = Counter(rl)
    lens = huffman_lengths(cnt)
    bits = sum(cnt[k] * lens[k] for k in cnt)
    total += bits
    print(f"{name}: {len(rl)} runs, {len(cnt)} distinct lengths, "
          f"{bits / len(rl):.3f} bit/run")
print(f"RLE + Huffman: {total} bit = {total / N:.4f} bit/pixel; "
      f"entropy rate {rate:.4f}; raw 1.0000")
print(f"RLE + fixed 6-bit counters: {6 * len(runs) / N:.4f} bit/pixel "
      f"(run lengths above 63 would need an escape)")
print(f"longest runs: white {max(wr)}, black {max(br)}")
