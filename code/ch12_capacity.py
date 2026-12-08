"""Chapter 12 lab: channel capacity.

Standard library only.  Run:  python3 ch12_capacity.py
"""
import math


def log2(x):
    return math.log(x, 2)


def Hb(p):
    return 0.0 if p <= 0 or p >= 1 else -p * log2(p) - (1 - p) * log2(1 - p)


def H(ps):
    return -sum(p * log2(p) for p in ps if p > 0)


def mutual_info(px, W):
    py = [sum(px[x] * W[x][y] for x in range(len(px))) for y in range(len(W[0]))]
    return H(py) - sum(px[x] * H(W[x]) for x in range(len(px)))


def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


# ---- 1. Closed forms -----------------------------------------------------------
print("BSC capacity 1 - Hb(p)")
for p in (0.0, 0.01, 0.05, 0.1, 0.11, 0.2, 0.5):
    print(f"  p = {p:<5} C = {1 - Hb(p):.4f}")
print("BEC capacity 1 - e")
for e in (0.0, 0.1, 0.2, 0.5, 1.0):
    print(f"  e = {e:<5} C = {1 - e:.4f}")

# ---- 2. Z channel by grid search ----------------------------------------------------
Z = [[1.0, 0.0], [0.5, 0.5]]
best = max((mutual_info([1 - q / 1000, q / 1000], Z), q / 1000) for q in range(1, 1000))
print(f"Z channel: grid search gives C = {best[0]:.4f} at P(x=1) = {best[1]:.3f}")
print(f"           closed form log2(5/4) = {log2(1.25):.4f}")


# ---- 3. Blahut-Arimoto ------------------------------------------------------------------
def blahut_arimoto(W, iters=200):
    nx, ny = len(W), len(W[0])
    px = [1 / nx] * nx
    for _ in range(iters):
        py = [sum(px[x] * W[x][y] for x in range(nx)) for y in range(ny)]
        d = []
        for x in range(nx):
            s = sum(W[x][y] * math.log(W[x][y] / py[y]) for y in range(ny) if W[x][y] > 0)
            d.append(math.exp(s))
        z = sum(px[x] * d[x] for x in range(nx))
        px = [px[x] * d[x] / z for x in range(nx)]
    return mutual_info(px, W), px


for name, W in (("BSC(0.1)", [[0.9, 0.1], [0.1, 0.9]]),
                ("BEC(0.2)", [[0.8, 0.2, 0.0], [0.0, 0.2, 0.8]]),
                ("Z channel", Z),
                ("ternary symmetric", [[0.8, 0.1, 0.1], [0.1, 0.8, 0.1], [0.1, 0.1, 0.8]])):
    C, px = blahut_arimoto(W)
    print(f"Blahut-Arimoto {name:<18} C = {C:.4f}, best input = "
          + "[" + ", ".join(f"{v:.3f}" for v in px) + "]")

# ---- 4. AWGN capacity with the Volume 2 link budget -----------------------------------------
B = 1e6
snr_db = 10
snr = 10 ** (snr_db / 10)
C = B * log2(1 + snr)
print(f"AWGN: B = 1 MHz, SNR = {snr_db} dB -> C = {C / 1e6:.3f} Mbit/s "
      f"({log2(1 + snr):.3f} bit/s/Hz)")

# ---- 5. Infinite bandwidth -------------------------------------------------------------------
P_over_N0 = 1e6
print("P/N0 = 1e6 Hz: capacity against bandwidth")
for B in (1e5, 1e6, 1e7, 1e8, 1e9):
    print(f"  B = {B:9.0e} Hz  C = {B * log2(1 + P_over_N0 / B) / 1e6:.4f} Mbit/s")
print(f"  limit (P/N0) log2(e) = {P_over_N0 * log2(math.e) / 1e6:.4f} Mbit/s")

# ---- 6. Minimum Eb/N0 against spectral efficiency ----------------------------------------------------
print("Minimum Eb/N0 = (2^eta - 1)/eta")
for eta in (8, 4, 2, 1, 0.5, 0.1, 0.01, 0.001):
    v = (2 ** eta - 1) / eta
    print(f"  eta = {eta:<6} Eb/N0 >= {v:8.4f} = {10 * math.log10(v):7.2f} dB")
print(f"  limit ln 2 = {math.log(2):.4f} = {10 * math.log10(math.log(2)):.2f} dB")

# ---- 7. Binary-input AWGN capacity by numerical integration --------------------------------------------
def biawgn_capacity(snr):
    """snr = A^2/sigma^2; C = 1 - E[log2(1 + exp(-2Ay/sigma^2))], y = A + noise."""
    A, sigma = 1.0, 1.0 / math.sqrt(snr)
    lo, hi, n = -10 * sigma, 10 * sigma, 4000
    h = (hi - lo) / n
    tot = 0.0
    for i in range(n + 1):
        y = A + lo + i * h
        f = math.exp(-(y - A) ** 2 / (2 * sigma ** 2)) / (sigma * math.sqrt(2 * math.pi))
        t = -2 * A * y / sigma ** 2
        g = math.log1p(math.exp(t)) / math.log(2) if t < 30 else t / math.log(2)
        w = 0.5 if i in (0, n) else 1.0
        tot += w * f * g
    return 1 - tot * h


print("Binary-input AWGN, SNR = A^2/sigma^2 = 2 R Eb/N0")
for db in (-10, -5, 0, 3, 6, 10):
    s = 10 ** (db / 10)
    print(f"  SNR = {db:3d} dB  C_binary = {biawgn_capacity(s):.4f}  "
          f"C_gauss = 0.5 log2(1+SNR) = {0.5 * log2(1 + s):.4f}  "
          f"C_hard = {1 - Hb(Q(math.sqrt(s))):.4f}")


def solve(target, f, lo, hi):
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


R = 0.5
snr_bi = solve(R, biawgn_capacity, 1e-3, 10)
snr_hd = solve(R, lambda s: 1 - Hb(Q(math.sqrt(s))), 1e-3, 10)
snr_g = 2 ** (2 * R) - 1
for name, s in (("Gaussian input", snr_g), ("binary input, soft", snr_bi),
                ("binary input, hard", snr_hd)):
    ebn0 = s / (2 * R)
    print(f"R = 1/2, {name:<20}: Eb/N0 = {10 * math.log10(ebn0):5.2f} dB")
print("uncoded BPSK at BER 1e-3 needs 6.79 dB (Volume 3)")
