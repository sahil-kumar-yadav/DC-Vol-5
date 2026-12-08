"""Chapter 7 lab: Huffman coding.

Builds Huffman codes with a heap, prints every merge, encodes and decodes
a message, and shows what coding blocks of symbols buys.
Standard library only.  Run:  python3 ch07_huffman.py
"""
import heapq
import math
from itertools import product


def entropy(probs):
    return 0.0 - sum(p * math.log2(p) for p in probs if p > 0)


def huffman(symbols, probs, verbose=False, merged_first=False):
    """Return {symbol: codeword}.  Ties are broken by an order counter."""
    heap = []
    count = 0
    for s, p in zip(symbols, probs):
        heap.append((p, count, (s,)))
        count += 1
    heapq.heapify(heap)
    codes = {s: "" for s in symbols}
    while len(heap) > 1:
        p1, _, g1 = heapq.heappop(heap)
        p2, _, g2 = heapq.heappop(heap)
        if verbose:
            print(f"  merge {{{','.join(map(str, g1))}}} ({p1:.4g}) + "
                  f"{{{','.join(map(str, g2))}}} ({p2:.4g}) -> {p1 + p2:.4g}")
        for s in g1:
            codes[s] = "0" + codes[s]
        for s in g2:
            codes[s] = "1" + codes[s]
        order = -count if merged_first else count
        heapq.heappush(heap, (p1 + p2, order, g1 + g2))
        count += 1
    return codes


def avg_len(codes, symbols, probs):
    return sum(p * len(codes[s]) for s, p in zip(symbols, probs))


def report(name, symbols, probs, **kw):
    print(f"{name}: H = {entropy(probs):.4f}")
    codes = huffman(symbols, probs, verbose=True, **kw)
    for s, p in zip(symbols, probs):
        print(f"  {s}: p = {p:<6g} code {codes[s]:<5s} length {len(codes[s])}")
    L = avg_len(codes, symbols, probs)
    print(f"  average length L = {L:.4f}; H <= L < H+1: "
          f"{entropy(probs) <= L + 1e-12 < entropy(probs) + 1}")
    return codes, L


# ---- 1. The weather source: probabilities are powers of 1/2 -------------------
report("weather", "SCRT", [0.5, 0.25, 0.125, 0.125])

# ---- 2. A source where Shannon lengths waste bits ----------------------------------
codes, L = report("source A", "abcd", [0.4, 0.3, 0.2, 0.1])
shannon = sum(p * math.ceil(-math.log2(p)) for p in [0.4, 0.3, 0.2, 0.1])
print(f"  Shannon code (Chapter 6) would need {shannon:.4f}; fixed code 2.0000")

# ---- 3. Five symbols ------------------------------------------------------------------
report("source B", "vwxyz", [0.35, 0.25, 0.20, 0.15, 0.05])

# ---- 4. Encoding and decoding ----------------------------------------------------------
msg = "abacabadcab"
bits = "".join(codes[ch] for ch in msg)
inverse = {w: s for s, w in codes.items()}
out, cur = [], ""
for b in bits:
    cur += b
    if cur in inverse:
        out.append(inverse[cur])
        cur = ""
print(f"message {msg} -> {bits} ({len(bits)} bits) -> {''.join(out)}; "
      f"round trip ok: {''.join(out) == msg}; fixed 2-bit code: {2 * len(msg)} bits")

# ---- 5. Ties: two optimal codes with different lengths ---------------------------------
tie = [0.4, 0.2, 0.2, 0.1, 0.1]
for mf in (False, True):
    c = huffman("12345", tie, merged_first=mf)
    ls = [len(c[s]) for s in "12345"]
    print(f"ties, merged_first={mf}: lengths {ls}, L = {avg_len(c, '12345', tie):.4f}")

# ---- 6. Blocks of n symbols from P(1) = 0.1 ---------------------------------------------
p1 = 0.1
h = entropy([p1, 1 - p1])
print(f"blocks of n symbols, P(1) = 0.1, H = {h:.4f}")
print("n   Huffman L_n/n   Shannon L_n/n (Ch. 6)")
shannon_ref = {1: 1.3000, 2: 0.8000, 3: 0.6333, 4: 0.5509}
for n in range(1, 9):
    seqs = list(product("01", repeat=n))
    probs = [p1 ** s.count("1") * (1 - p1) ** s.count("0") for s in seqs]
    c = huffman(range(len(seqs)), probs)
    Ln = avg_len(c, range(len(seqs)), probs)
    ref = f"{shannon_ref[n]:.4f}" if n in shannon_ref else "  -"
    print(f"{n:<3d} {Ln / n:.4f}          {ref}")
