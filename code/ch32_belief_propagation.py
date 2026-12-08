"""Chapter 32 lab: belief propagation (sum-product) decoding in the LLR domain.

LLR convention (Chapter 10): L = ln P(bit = 0) / P(bit = 1); BPSK maps bit 0 to +1, bit 1 to -1.
Standard library only.  Run:  python3 ch32_belief_propagation.py
"""
import itertools
import math
import random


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


def check_update(llrs):
    """Message from a check to one variable, given the other incoming LLRs."""
    prod = 1.0
    for L in llrs:
        prod *= math.tanh(L / 2)
    prod = max(min(prod, 0.999999999), -0.999999999)
    return 2 * math.atanh(prod)


def bp_decode(checks, n, chan, maxit=50, hist=False):
    m = len(checks)
    v2c = [{j: chan[j] for j in c} for c in checks]      # variable -> check messages
    c2v = [{j: 0.0 for j in c} for c in checks]
    trace = []
    for it in range(1, maxit + 1):
        for ci, c in enumerate(checks):
            for j in c:
                c2v[ci][j] = check_update([v2c[ci][k] for k in c if k != j])
        total = list(chan)
        for ci, c in enumerate(checks):
            for j in c:
                total[j] += c2v[ci][j]
        hard = [0 if x > 0 else 1 for x in total]
        if hist:
            trace.append((total[:], hard[:]))
        if all(sum(hard[j] for j in c) % 2 == 0 for c in checks):
            return hard, it, trace
        for ci, c in enumerate(checks):
            for j in c:
                v2c[ci][j] = total[j] - c2v[ci][j]
    return hard, maxit, trace


def bit_flip(checks, n, r, maxit=50):
    r = r[:]
    for it in range(maxit):
        unsat = [sum(r[j] for j in c) % 2 for c in checks]
        if not any(unsat):
            return r
        cnt = [0] * n
        deg = [0] * n
        for ci, c in enumerate(checks):
            for j in c:
                deg[j] += 1
                cnt[j] += unsat[ci]
        worst = max(cnt[j] / deg[j] for j in range(n))
        for j in range(n):
            if cnt[j] / deg[j] == worst:
                r[j] ^= 1
    return r


# ---- 1. The two node updates on numbers ----
print("check-node rule: L_out = 2 atanh( prod tanh(L_i / 2) )")
ins = [2.0, -1.0, 1.5]
th = [math.tanh(x / 2) for x in ins]
print("  inputs", ins, " tanh(L/2) =", [round(x, 4) for x in th], " product =", round(math.prod(th), 4),
      " output =", round(check_update(ins), 4))
print("  a very unreliable input (L = 0.1) among reliable ones:",
      round(check_update([6.0, 6.0, 0.1]), 4), "  (the output is almost 0.1: the weakest link decides)")
print("  all inputs strongly positive:", round(check_update([5.0, 5.0, 5.0]), 4))
print("variable-node rule: L_out = L_channel + sum of the other incoming check messages")
print("  L_ch = 0.8, others +1.2 and -0.5:  L_out =", 0.8 + 1.2 - 0.5)

# ---- 2. K5 cycle code, one noisy word ----
edges = list(itertools.combinations(range(5), 2))
checks1 = [[j for j, e in enumerate(edges) if v in e] for v in range(5)]
random.seed(67)
sigma = 1.0
x = [1.0] * 10                       # all-zero codeword
y = [xi + random.gauss(0, sigma) for xi in x]
chan = [2 * yi / sigma ** 2 for yi in y]
print("K5 code, all-zero codeword, sigma = 1.0")
print("  received y:", " ".join(f"{v:+.2f}" for v in y))
print("  channel hard decisions:", "".join("0" if v > 0 else "1" for v in y), " errors:", sum(v < 0 for v in y))
hard, its, tr = bp_decode(checks1, 10, chan, 10, hist=True)
for i, (tot, h) in enumerate(tr, 1):
    print(f"  iteration {i}: LLRs " + " ".join(f"{t:+6.1f}" for t in tot) + f"   errors {sum(h)}")
print("  decoded after", its, "iteration(s):", "".join(map(str, hard)))

# ---- 3. n = 96 Gallager code: BP against bit flipping ----
n2, wc, wr = 96, 3, 6
checks2 = gallager(n2, wc, wr, 31)
rate = 50 / 96
random.seed(3232)
FR = 300
print(f"AWGN, n = 96 (3,6) code of rate {rate:.4f}, all-zero codeword, {FR} frames, BP at most 50 iterations")
print("Eb/N0   BP frame errors   BP bit errors   mean BP iterations   bit-flip frame errors (on hard decisions)")
for db in (1.0, 2.0, 3.0, 4.0):
    sigma2 = 1 / (2 * rate * 10 ** (db / 10))
    sigma = math.sqrt(sigma2)
    fe = be = fe_bf = 0
    its_tot = 0
    for _ in range(FR):
        y = [1.0 + random.gauss(0, sigma) for _ in range(n2)]
        chan = [2 * v / sigma2 for v in y]
        h, it, _ = bp_decode(checks2, n2, chan, 50)
        its_tot += it
        nb = sum(h)
        be += nb
        fe += nb > 0
        r = [0 if v > 0 else 1 for v in y]
        out = bit_flip(checks2, n2, r, 50)
        fe_bf += any(out)
    print(f" {db:3.1f} dB      {fe:4d}            {be:5d}             {its_tot / FR:5.1f}                {fe_bf:4d}")
