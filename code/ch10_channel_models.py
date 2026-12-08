"""Chapter 10 lab: channel models (BSC, BEC, Z, binary AWGN, burst channel).

Standard library only.  Run:  python3 ch10_channel_models.py
"""
import math
import random


def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


def show(name, rows, cols):
    print(name)
    print("        " + "  ".join(f"y={c:<5}" for c in cols))
    for r, row in rows:
        print(f"  x={r:<3} " + "  ".join(f"{v:<7.4f}" for v in row))


# ---- 1. Transition matrices of three discrete channels ----------------------------
p, e = 0.1, 0.2
show("BSC(0.1)", [("0", [1 - p, p]), ("1", [p, 1 - p])], ["0", "1"])
show("BEC(0.2)", [("0", [1 - e, e, 0]), ("1", [0, e, 1 - e])], ["0", "?", "1"])
show("Z channel (1 -> 0 with probability 0.5)", [("0", [1.0, 0.0]), ("1", [0.5, 0.5])], ["0", "1"])

# ---- 2. Binary AWGN, hard decisions give a BSC --------------------------------------------
A = 1.0
random.seed(10)
print("SNR(dB)  SNR     p = Q(sqrt(SNR))  simulated p (200000 bits)")
for snr_db in (0, 4, 8):
    snr = 10 ** (snr_db / 10)
    sigma = A / math.sqrt(snr)
    errs = 0
    for _ in range(200000):
        y = A + random.gauss(0, sigma)  # +A was sent
        if y < 0:
            errs += 1
    print(f"{snr_db:<8d} {snr:<7.3f} {Q(math.sqrt(snr)):<17.5f} {errs / 200000:.5f}")

# ---- 3. Soft information: the log-likelihood ratio --------------------------------------------
sigma = 1.0
for y in (0.3, 1.0, 2.5):
    L = 2 * A * y / sigma ** 2
    post = 1 / (1 + math.exp(-L))
    print(f"y = {y}: LLR = 2Ay/sigma^2 = {L:.2f}; P(x=+A | y) = {post:.4f}")

# ---- 4. A three-level quantiser: erase when |y| < t -----------------------------------------------
t = 0.5
snr = 10 ** 0.4
sigma = A / math.sqrt(snr)
p_right = 1 - Q((A - t) / sigma)   # y > +t when +A was sent
p_err = Q((A + t) / sigma)         # y < -t when +A was sent
p_era = 1 - p_right - p_err
print(f"SNR 4 dB, erasure zone |y| < {t}: P(right) = {p_right:.4f}, "
      f"P(erase) = {p_era:.4f}, P(wrong) = {p_err:.4f}")
print(f"hard decision at 4 dB: P(wrong) = {Q(math.sqrt(snr)):.4f}")

# ---- 5. A burst channel (Gilbert-Elliott) versus a BSC with the same mean error rate ---------------------
g2b, b2g = 0.01, 0.10
pe_good, pe_bad = 0.001, 0.30
pi_bad = g2b / (g2b + b2g)
mean_ber = (1 - pi_bad) * pe_good + pi_bad * pe_bad
print(f"burst channel: P(bad state) = {pi_bad:.4f}, mean bad stay = {1 / b2g:.0f} bits, "
      f"mean BER = {mean_ber:.5f}")
random.seed(11)
N = 400000
state_bad = False
errors = []
for _ in range(N):
    errors.append(1 if random.random() < (pe_bad if state_bad else pe_good) else 0)
    if state_bad:
        state_bad = random.random() >= b2g
    else:
        state_bad = random.random() < g2b
ber = sum(errors) / N
after = sum(1 for i in range(1, N) if errors[i - 1] and errors[i])
prev = sum(errors[:-1])
print(f"simulated BER = {ber:.5f}; P(error | previous bit in error) = {after / prev:.4f}")
random.seed(12)
bsc = [1 if random.random() < ber else 0 for _ in range(N)]
after = sum(1 for i in range(1, N) if bsc[i - 1] and bsc[i])
print(f"BSC with the same BER: P(error | previous bit in error) = {after / sum(bsc[:-1]):.4f}")
