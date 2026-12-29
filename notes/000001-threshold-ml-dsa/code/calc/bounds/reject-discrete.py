"""Numbers for proofs/lower-bounds/reject-discrete.md: attempts with integer key parts and discrete Gaussian pieces.

Run:  python3 reject-discrete.py              prints the tables and checks each printed figure
      python3 reject-discrete.py --controls   changes the error, a width, sigma, the key's range and one tilt; each check must then fail
"""
import random
import sys
from cmath import exp as cexp
from math import e, exp, log, pi, sqrt

CONTROLS = "--controls" in sys.argv
N, TAU, COEFFS = 256, 49, 11 * 256
EPS = 2.0 ** (-56 if CONTROLS else -64)
WIDTH = (124000, 27000 if CONTROLS else 24500)
SIGMA = 0.75 if CONTROLS else 0.7
POLYS, SHARE, VERTEX, LOW = (5, 6), (11 / 28, 17 / 28), (6.3, 1.41), 1.41
HIDDEN_POLYS, HIDDEN_SHARE = (5,), (1.0,)
HIDDEN_WIDTH = (WIDTH[0],)
HIDDEN_COEFFS = HIDDEN_POLYS[0] * N
HIDDEN_WMAX = 1 / HIDDEN_POLYS[0]
failed, count = [], 0


def check(name, x, printed, digits):
    """x, rounded to the given number of significant digits, is the printed figure."""
    global count
    count += 1
    holds = float(f"{x:.{digits - 1}e}") == float(f"{printed:.{digits - 1}e}")
    print(("ok   " if holds else "FAIL ") + name)
    if not holds:
        failed.append(name)


def bound(name, x, printed, below, slack=1.05):
    """The printed figure lies on the safe side of x (below it for a lower bound), and within the factor slack."""
    global count
    count += 1
    holds = printed <= x < slack * printed if below else printed / slack < x <= printed
    print(("ok   " if holds else "FAIL ") + f"{name} ({x:.5g})")
    if not holds:
        failed.append(name)


def shift(spread, sigma, share):
    """b0 for key parts of the given widths on the two blocks, with the variance lowered by sigma^2."""
    return exp(sum(w / 2 * log(N * TAU * (r * r - sigma * sigma) / (s * s) * k / w)
                   for w, r, s, k in zip(share, spread, WIDTH, POLYS)))


def hard_shift(sigma):
    """b0 over all hard pairs of widths at least LOW, by the three cases of the proof."""
    cases = ((5, LOW), (2.5, 1.63), (LOW, 2.56))
    return shift(VERTEX, 0, SHARE) * min(exp(sum(w / 2 * log(1 - sigma * sigma / (a * a)) for w, a in zip(SHARE, c)))
                                         for c in cases)


def hidden_gauss_shift(sigma, rho2):
    """b0 for hidden-commitment key parts on the five s1 polynomials, at variance rho2."""
    return sqrt(HIDDEN_POLYS[0] * N * TAU * (rho2 - sigma * sigma)) / HIDDEN_WIDTH[0]


def hidden_shift(sigma):
    """b0 for hidden-commitment hard key parts: only s1 is shown, and its worst hard width is LOW."""
    return hidden_gauss_shift(sigma, LOW * LOW)


def ripple(sigma):
    return exp(-2 * pi * pi * sigma * sigma)


def log_lower(t, k, sigma, b0, share, low, free=False, local=False, hidden=False):
    """The logarithm of the lower bound on attempts; sigma = 0 gives the continuous bound. free: kappa with no cap.
    hidden: only the five s1 polynomials are shown."""
    polys, width, coeffs = (HIDDEN_POLYS, HIDDEN_WIDTH, HIDDEN_COEFFS) if hidden else (POLYS, WIDTH, COEFFS)
    q = ripple(sigma) if sigma else 0
    drift = 13 * q * sigma ** 2 * sqrt(coeffs / (low * low - sigma * sigma))
    gain = sqrt(EPS) * (1 + sqrt((k + 1 / k) * sqrt(2 * pi) * exp(k * k / 2) * exp(2.1 * coeffs * q)))
    discount = exp(sum(w * log(1 - 2 * TAU * (w / p) / N) for w, p in zip(share, polys)))
    kappa = (k + k / (k * k + 2)) * (1 - drift / k) * sqrt(discount * t) * b0
    if free:
        return kappa
    extra = t * (1.7 * N * TAU * sigma ** 2 + 7) * sum(p / (s * s) for p, s in zip(polys, width)) if sigma else 0
    if gain >= 1:
        return -1e9
    if local:
        if t * gain >= 1:
            return -1e9
        return t * (min(kappa, 1.5) - extra + log(1 - gain)) + log(1 - t * gain)
    return t * (min(kappa, 1.5) - extra + 2 * log(1 - gain))


BLUR = 0.8  # the blur width of the checked-input theorem


def checked_parts(t, j, k, blur, sharp=False, lam=8 / 27):
    """The checked-input bound and its pieces: logarithm, kappa, xi, x, b0, c.
    sharp: equal pieces, with the sharper xi and exact c; otherwise every split.
    lam: the floor in v = max(s^2 + 9, lam sigma^2 / T)."""
    q = ripple(blur)
    b0 = hard_shift(blur)
    drift = 13 * q * blur ** 2 * sqrt(t * COEFFS / (LOW * LOW - blur * blur))
    V = (k + 1 / k) * sqrt(2 * pi) * exp(k * k / 2)
    gain = sqrt(t * EPS) * (1 + sqrt(V * exp(2.1 * t * COEFFS * q)))
    depth = k * (1 + j / (k * k + j)) ** (1 / j)
    discount = exp(sum(w * log(1 - 2 * j * TAU * (w / p) / (N * t)) for w, p in zip(SHARE, POLYS)))
    if sharp:
        M = [max(1 + 9 * t / s ** 2, lam) for s in WIDTH]
        c = exp(sum(w * log(m) for w, m in zip(SHARE, M)))
        xi = t * COEFFS / 2 ** 112 + N * TAU * blur ** 2 / 2 * sum(
            p * t * t / (s * s * m) for p, s, m in zip(POLYS, WIDTH, M))
    else:
        c = floor_factor(lam) * exp(sum(w * log(1 + 9 * t / s ** 2) for w, s in zip(SHARE, WIDTH)))
        xi = t * COEFFS / 2 ** 112 + N * TAU * blur ** 2 / 2 * (t * t / lam) * sum(
            p / (s * s) for p, s in zip(POLYS, WIDTH))
    side = 112 * t * blur ** 2 * TAU ** 2 <= 27 * lam * WIDTH[1] ** 2
    kappa = min(2 * j, depth * (1 - drift / k) * sqrt(discount) * t * b0 / sqrt(c))
    value = -1e9 if gain >= 1 or drift >= k or not side else kappa - xi + 2 * log(1 - gain)
    return value, kappa, xi, gain, b0, c


def log_checked(t, j, k, blur, sharp=False, lam=8 / 27):
    return checked_parts(t, j, k, blur, sharp, lam)[0]


SHIFT = 1 if CONTROLS else 0  # controls shifts the key's range by one


def tilt_constants(eta):
    """The variance and bending constant of a uniform value on [-eta, eta]."""
    eta += SHIFT
    var = eta * (eta + 1) / 3
    return var, ((eta + 0.5) ** 4 - 0.5 ** 4) / 45 / var ** 2


ETA = 4
VAR, BEND = tilt_constants(ETA)


def log_tilt(t, tilt, first, width, local=False, hidden=False):
    """The bound for key parts uniform on [-ETA, ETA], with the weight 'first' on the first block; also its parts.
    With first = 0 the first block is dropped. hidden: only the five s1 polynomials are shown."""
    if hidden:
        share, polys = (1,), (5,)
    else:
        share, polys = ((first, 1 - first), (5, 6)) if first else ((1,), (6,))
    width = width[-len(share):]
    w = [x / p for x, p in zip(share, polys)]
    sq = [N * TAU * VAR / (s * s) for s in width]
    b0 = exp(sum(x / 2 * log(b / y) for x, b, y in zip(share, sq, w)))
    discount = exp(sum(x * log(1 - 2 * TAU * y / N) for x, y in zip(share, w)))
    gain = sqrt(EPS) * (1 + exp(tilt * tilt / 2))
    kappa = min(2 / 3, tilt * discount * sqrt(t) * b0)
    main = exp(-kappa + 9 / 32 * kappa * (1 / discount - 1) + 3 * t * sum(p / (s * s) for p, s in zip(polys, width)))
    tails = 4.67 * BEND * tilt ** 3 / N * sum(p * y * y * sqrt(27 / 8 * t * b / y) for p, b, y in zip(polys, sq, w))
    square = exp(0.87 * t * sum(p * b for p, b in zip(polys, sq))) - 1
    if gain >= 1 or (local and t * gain >= 1):
        value = -1e9
    elif local:
        value = t * (log(1 - gain) - log(main + tails + square)) + log(1 - t * gain)
    else:
        value = t * (2 * log(1 - gain) - log(main + tails + square))
    return value, b0, discount, gain, main, tails, square


def best_tilt(t, width):
    return max(log_tilt(t, x / 100, w / 1000, width)[0] for x in range(500, 620, 5) for w in range(1, 100, 2))


STOCK = (0.005, 0.995)  # block weights for tilt-well key parts


def floor_factor(lam):
    """M(lam) = max_{0<=r<=1} r^{-r} lam^{1-r}: 1 for lam <= 1/e, lam*exp(1/(e*lam)) otherwise."""
    return 1.0 if lam <= 1 / e else lam * exp(1 / (e * lam))


def tilt_checked_parts(t, k, c0, j, sharp=False, eta=None, lam=8 / 27):
    """The checked-input bound for tilt-well key parts, and its pieces.
    sharp: equal pieces, with the exact variance and constants; otherwise every split.
    eta: the key parts are uniform on [-eta, eta]. lam: the floor in v = max(s^2 + 9, lam sigma^2/T)."""
    eta = ETA if eta is None else eta
    var, bend = tilt_constants(eta)
    w = [s / p for s, p in zip(STOCK, POLYS)]
    B = [N * TAU * var / (s * s) for s in WIDTH]
    b0 = exp(sum(s / 2 * log(b / x) for s, b, x in zip(STOCK, B, w)))
    gamma = exp(sum(p * x * log(1 - 2 * j * TAU * x / (N * t)) for p, x in zip(POLYS, w)))
    basec = exp(sum(s * log(1 + 9 * t / (W * W)) for s, W in zip(STOCK, WIDTH)))
    x = sqrt(t * EPS) * (1 + exp(k * k / 2))
    if sharp:
        M = [max(1 + 9 * t / (W * W), lam) for W in WIDTH]
        c = exp(sum(s * log(m) for s, m in zip(STOCK, M)))
        r = [t * TAU * b / (2 * N * m) for b, m in zip(B, M)]
        tails_base = 3.03 / N * sum(
            p * x ** 1.5 * sqrt(b / m) for p, x, b, m in zip(POLYS, w, B, M))
    else:
        c = floor_factor(lam) * basec
        r = [t * TAU * b / (2 * N * lam) for b in B]
        tails_base = 3.03 / N * sqrt(1 / lam) * sum(
            p * x ** 1.5 * sqrt(b) for p, x, b in zip(POLYS, w, B))
    if max(r) >= 1:
        return -1e9, 0, 0, 0, 0, 0, b0, gamma, c
    M = M if sharp else [lam, lam]
    sqexp = t * t * sum(p * b / (4 * m * (1 - y)) for p, b, m, y in zip(POLYS, B, M, r))
    if sqexp > 700:
        return -1e9, 0, 0, 0, 0, 0, b0, gamma, c
    square = exp(sqexp) - 1
    tails = bend * k ** 3 * c0 ** -1.5 * tails_base
    wmax = max(w)
    if x >= 1:
        return -1e9, 0, 0, 0, 0, x, b0, gamma, c

    def D(q):
        return sqrt(c) * ((1 + 2 * q * TAU * wmax / (N * t)) ** (q / 2) + c0 ** (q / 2))

    rhs, lo, hi = k * gamma * t * b0, 0.0, j / 2
    for _ in range(60):
        mid = (lo + hi) / 2
        if mid * D(mid) <= rhs:
            lo = mid
        else:
            hi = mid
    kappa = lo
    if x >= 1 or kappa <= 0:
        return -1e9, 0, 0, 0, 0, x, b0, gamma, c
    total = exp(-kappa) + tails + square
    value = 2 * log(1 - x) - log(total) - t * 11 * N / 2 ** 112
    return value, kappa, exp(-kappa), tails, square, x, b0, gamma, c


def log_cut(t, var, width, joint=False):
    """Attempts of the local or joint cut at an equal split, for every challenge, with light-tailed key parts."""
    best = None
    for s in range(2, 200):
        a = [(s * s + s) * t * v / (w * w) * TAU * TAU for v, w in zip(var, width)]
        if max(a) < 1:
            log_mu = -sum(p * N / (2 * TAU) * log(1 - x) for p, x in zip(POLYS, a))
            delta = EPS * (e * s) ** 2 / (1 + EPS * (e * s) ** 2)
            v = (t * log_mu - log(delta)) / s - log(1 - delta) if joint else t * ((log_mu - log(delta)) / s - log(1 - delta))
            best = v if best is None else min(best, v)
    return best


def spectrum(rng):
    """The squared moduli of a random challenge at the roots of X^256 + 1, one for each conjugate pair."""
    c = [(i, rng.choice((-1, 1))) for i in rng.sample(range(N), TAU)]
    return [abs(sum(x * cexp(1j * pi * (2 * j + 1) * i / N) for i, x in c)) ** 2 for j in range(N // 2)]


def log_cut_given(t, var, width, spec):
    """Attempts of the local cut at one challenge."""
    best = None
    for s in range(10, 200):
        a = [(s * s + s) * t * v / (w * w) for v, w in zip(var, width)]
        if max(a) * max(spec) >= 1:
            break
        log_mu = -sum(p * log(1 - x * y) for p, x in zip(POLYS, a) for y in spec)
        delta = EPS * (e * s) ** 2 / (1 + EPS * (e * s) ** 2)
        v = t * ((log_mu - log(delta)) / s - log(1 - delta))
        best = v if best is None else min(best, v)
    return best


q = ripple(SIGMA)
b_cont, b_disc = shift(VERTEX, 0, SHARE), hard_shift(SIGMA)
stock = (sqrt(20 / 3), sqrt(20 / 3))  # the deviation of a uniform value on [-4, 4]
terms = [p * (r * r - SIGMA ** 2) / (s * s) for p, r, s in zip(POLYS, stock, WIDTH)]
stock_share = tuple(x / sum(terms) for x in terms)
print(f"sigma = {SIGMA}: ripple {q:.3e}, blur {exp(2.1 * COEFFS * q):.3f}, "
      f"drift {13 * q * SIGMA ** 2 * sqrt(COEFFS / (LOW ** 2 - SIGMA ** 2)):.4f}")
print(f"b0: continuous {b_cont:.5f}, discrete {b_disc:.5f}, discrete at width 2.58 {shift(stock, SIGMA, stock_share):.5f}")
print("   T | discrete, K = 7.9 | continuous, K = 8 | width 2.58: discrete, continuous")
rows = {}
for t in (2, 3, 5, 9, 13, 17, 25):
    rows[t] = (exp(log_lower(t, 7.9, SIGMA, b_disc, SHARE, LOW)), exp(log_lower(t, 8, 0, b_cont, SHARE, LOW)),
               exp(log_lower(t, 8, SIGMA, shift(stock, SIGMA, stock_share), stock_share, stock[0])),
               exp(log_lower(t, 8, 0, shift(stock, 0, stock_share), stock_share, stock[0])))
    print(f"{t:4d} | " + " ".join(f"{x:10.4g}" for x in rows[t]))
best = max((log_lower(17, k / 100, s / 100, hard_shift(s / 100), SHARE, LOW), s / 100, k / 100)
           for s in range(55, 90) for k in range(760, 820, 5))
print(f"best sigma and K at T = 17: {best[1]}, {best[2]}, attempts {exp(best[0]):.4g}")
WIDE = (2 ** 19, WIDTH[1])
print(f"uniform on [-{ETA}, {ETA}]: variance {VAR:.4f}, c = {BEND:.4f}")
print("   T | tilt 5.8, s1 width 2^19: attempts, exponent over T^1.5 b0, main, tails, square | best at 124,000 |"
      " s2 width 27,000, 30,000 | local cut")
tilt = {}
for t in (2, 3, 5, 9, 13, 17):
    v, b0, disc, gain, main, tails, square = log_tilt(t, 5.8, 0.005, WIDE)
    tilt[t] = (exp(v), v / (t ** 1.5 * b0), exp(best_tilt(t, WIDTH)), exp(best_tilt(t, (2 ** 19, 27000))),
               exp(best_tilt(t, (2 ** 19, 30000))), exp(log_cut(t, (VAR, VAR), WIDE)))
    print(f"{t:4d} | {tilt[t][0]:9.4g} {tilt[t][1]:5.2f} {main:.4f} {tails:.4f} {square:.4f} | {tilt[t][2]:9.4g} |"
          f" {tilt[t][3]:9.4g} {tilt[t][4]:9.4g} | {tilt[t][5]:9.4g}")
print(f"tilt 5.8: b0 {b0:.5f}, discount {disc:.4f}, x {gain:.5f}")
check("c 0.205", BEND, 0.205, 3)
check("b0 stock 0.02891", b0, 0.02891, 4)
check("x at tilt 5.8: 0.0047", gain, 0.0047, 2)
check("the factor K Gamma of the main term: 5.4", (6.2 if CONTROLS else 5.8) * disc, 5.4, 2)
print("Lower bounds on attempts, as printed")
for t, printed in ((9, (66, 44, 40, 328)), (13, (1500, 740, 580, 24600)), (17, (60000, 20000, 12000, 3890000))):
    for name, x, p in zip(("real Gaussian", "discrete Gaussian", "stock", "width 2.58"),
                          (rows[t][1], rows[t][0], tilt[t][0], rows[t][2]), printed):
        bound(f"T = {t}, {name}: at least {p:,}", x, p, True)
print("Local tests under honest play")
for t, p2, p3, p4 in ((9, 44, 41, 326), (13, 740, 590, 24000), (17, 20000, 12000, 3800000)):
    bound(f"T = {t}, local test, discrete Gaussian: at least {p2:,}",
          exp(log_lower(t, 7.9, SIGMA, b_disc, SHARE, LOW, local=True)), p2, True)
    bound(f"T = {t}, local test, stock: at least {p3:,}",
          exp(log_tilt(t, 5.8, 0.005, WIDE, local=True)[0]), p3, True, 1.1 if t == 17 else 1.05)
    bound(f"T = {t}, local test, width 2.58: at least {p4:,}",
          exp(log_lower(t, 8, SIGMA, shift(stock, SIGMA, stock_share), stock_share, stock[0], local=True)),
          p4, True)
for t, p in ((9, 40), (13, 580), (17, 12000)):
    bound(f"T = {t}, the s1 block dropped: at least {p:,}", exp(log_tilt(t, 5.8, 0, WIDE)[0]), p, True)
for t, printed in ((9, (4.76, 45, 30, 21)), (13, (4.71, 706, 340, 200)), (17, (4.66, 16400, 5700, 2500))):
    for name, x, p, digits in zip(("exponent", "s1 124,000", "s2 27,000", "s2 30,000"), tilt[t][1:], printed,
                                  (3, 2 if t == 9 else 3, 2, 2)):
        check(f"T = {t}, {name}: about {p:g}", x, p, digits)
bound("b0 discrete: at least 0.01853", b_disc, 0.01853, True, 1.001)
print("Tests that come near, at equal pieces")
for t, printed in ((9, (250, 7400, 5, 11)), (13, (15200, 6e6, 11, 31)), (17, (1950000, 1.6e10, 22, 90))):
    hard = tuple(r * r for r in VERTEX)
    for name, x, p in zip(("local cut, hard pair", "local cut, stock", "joint cut, hard pair", "joint cut, stock"),
                          (log_cut(t, hard, WIDTH), log_cut(t, (VAR, VAR), WIDE), log_cut(t, hard, WIDTH, True),
                           log_cut(t, (VAR, VAR), WIDE, True)), printed):
        bound(f"T = {t}, {name}: once in {p:g}", exp(x), p, False, 1.1 if p == 11 else 1.05)
rng = random.Random(1)
worst = max(log_cut_given(9, (VAR, VAR), WIDE, spectrum(rng)) for _ in range(100))
bound("T = 9, local cut, stock, worst of 100 random challenges: once in 760", exp(worst), 760, False)
print("Checked inputs, K = 8, blur 0.8")
print("   T | worst split | equal pieces")
checked = {}
for t, j in ((9, 2), (13, 2), (17, 2), (67, 6)):
    checked[t] = (exp(log_checked(t, j, 8, BLUR)), exp(log_checked(t, j, 8, BLUR, True)))
    print(f"{t:4d} | {checked[t][0]:11.4g} | {checked[t][1]:11.4g}")
for sharp, name in ((False, "worst split"), (True, "equal pieces")):
    _, kappa, xi, gain, b0c, cc = checked_parts(67, 6, 8, BLUR, sharp)
    print(f"T = 67, {name}: kappa {kappa:.4f}, xi {xi:.4f}, x {gain:.4f}, "
          f"b0 {b0c:.5f}, c {cc:.9f}")
for t, p in ((9, 3.4), (13, 5.9), (17, 10.3), (67, 6400)):
    bound(f"T = {t}, checked inputs, worst split: at least {p:g}", checked[t][0], p, True)
for t, p in ((9, 3.4), (13, 6.0), (17, 10.6), (67, 10000)):
    bound(f"T = {t}, checked inputs, equal pieces: at least {p:g}", checked[t][1], p, True)
check("checked inputs: x at T = 67 is 0.146", checked_parts(67, 6, 8, BLUR)[3], 0.146, 3)
check("checked inputs: b0 at blur 0.8 is 0.01793", checked_parts(67, 6, 8, BLUR)[4], 0.01793, 4)
check("checked inputs: kappa at T = 67 is 9.72", checked_parts(67, 6, 8, BLUR)[1], 9.72, 3)
check("checked inputs: xi at T = 67 is 0.628", checked_parts(67, 6, 8, BLUR)[2], 0.628, 3)
check("checked inputs: log c at T = 67 is 6.25e-7", log(checked_parts(67, 6, 8, BLUR)[5]), 6.25e-7, 3)
check("checked inputs: xi at equal pieces is 0.186", checked_parts(67, 6, 8, BLUR, True)[2], 0.186, 3)
check("checked inputs: at lambda = 8/27, 14 T blur^2 tau^2 stays under the narrower width squared up to T = 27,901",
      WIDTH[1] ** 2 // (14 * BLUR ** 2 * TAU ** 2), 27901, 5)
grid = {}
for t, j in ((9, 2), (13, 2), (17, 2), (67, 6)):
    for sharp in (False, True):
        vals = [exp(log_checked(t, j, k / 100, s / 100, sharp))
                for s in range(75, 86) for k in range(790, 809)]
        grid[t, sharp] = max(v for v in vals if v > 1e-6)
print("Best on a grid of blur 0.75 to 0.85 and K 7.90 to 8.08")
print("   T | worst split | equal pieces")
for t in (9, 13, 17, 67):
    print(f"{t:4d} | {grid[t, False]:11.4g} | {grid[t, True]:11.4g}")
for t, p in ((9, 3.47), (13, 6.03), (17, 10.4), (67, 6480)):
    bound(f"T = {t}, checked inputs, best on the grid, worst split: at least {p:g}", grid[t, False], p, True)
for t, p in ((9, 3.49), (13, 6.13), (17, 10.7), (67, 10200)):
    bound(f"T = {t}, checked inputs, best on the grid, equal pieces: at least {p:g}", grid[t, True], p, True)
check("checked inputs: best on the grid stays within 2%",
      max(grid[t, sh] / checked[t][sh] if checked[t][sh] > 0 else 0
          for t in (9, 13, 17, 67) for sh in (False, True)), 1.02, 3)


def best_checked_lam(t, j, sharp, k=8, blur=BLUR):
    """The best floor lambda for the checked-input bound, by ternary search in log lambda."""
    lo, hi = log(1e-4), log(1e4)
    for _ in range(60):
        a = lo + (hi - lo) / 3
        b = hi - (hi - lo) / 3
        if (checked_parts(t, j, k, blur, sharp, lam=exp(a))[0]
                <= checked_parts(t, j, k, blur, sharp, lam=exp(b))[0]):
            lo = a
        else:
            hi = b
    lam = exp((lo + hi) / 2)
    return checked_parts(t, j, k, blur, sharp, lam=lam)[0], lam


WMAX3 = max(w / p for w, p in zip(SHARE, POLYS))


def best_checked_opt(t, sharp, jmax=30):
    """The best checked-input bound over integer J and lambda."""
    best, args = -float("inf"), (2, 1.0)
    for j in range(2, jmax + 1):
        if 2 * j * TAU * WMAX3 >= N * t:
            continue
        v, lam = best_checked_lam(t, j, sharp)
        if v > best:
            best, args = v, (j, lam)
    if best <= 0:
        return best, (0, 0.0)
    return best, args


print("Checked inputs with the best floor, K = 8, blur 0.8")
print("   T | worst split | J | lambda | equal pieces | J | lambda")
CHECKED_OPT_TS = (9, 13, 17, 25, 35, 67, 100, 150, 191, 193, 200, 207)
checked_opt_printed = {
    (9, False): (3.43, 2, 0.373), (9, True): (3.45, 2, 1.00),
    (13, False): (5.99, 2, 0.375), (13, True): (6.06, 2, 1.00),
    (17, False): (10.4, 2, 0.378), (17, True): (10.6, 2, 1.00),
    (25, False): (31.2, 2, 0.382), (25, True): (32.6, 2, 1.00),
    (35, False): (120, 3, 0.388), (35, True): (130, 3, 1.00),
    (67, False): (7510, 5, 0.406), (67, True): (10100, 5, 1.00),
    (100, False): (393000, 8, 0.425), (100, True): (740000, 8, 1.00),
    (150, False): (7.32e7, 11, 0.455), (150, True): (2.81e8, 11, 1.00),
    (191, False): (9.44e8, 14, 0.479), (191, True): (7.57e9, 14, 1.00),
    (193, False): (9.32e8, 14, 0.480), (193, True): (7.78e9, 14, 1.00),
    (200, False): (5.99e8, 15, 0.484), (200, True): (5.74e9, 15, 1.00),
    (207, False): (1.74e7, 15, 0.489), (207, True): (1.93e8, 15, 1.00),
}
checked_opt = {}
for t in CHECKED_OPT_TS:
    (vw, (jw, lw)), (ve, (je, le)) = (best_checked_opt(t, sh) for sh in (False, True))
    vw, ve = exp(vw), exp(ve)
    checked_opt[t] = (vw, jw, lw, ve, je, le)
    print(f"{t:4d} | {vw:11.4g} | {jw:2d} | {lw:8.3g} | {ve:11.4g} | {je:2d} | {le:8.3g}")
for t in CHECKED_OPT_TS:
    for sharp, i in ((False, 0), (True, 3)):
        pw, pj, pl = checked_opt_printed[t, sharp]
        row = checked_opt[t]
        label = f"checked inputs, best floor, T = {t}, {'equal pieces' if sharp else 'worst split'}"
        check(f"{label}: {pw:g}", row[i], pw, 3)
        v_ok = float(f"{row[i]:.2e}") == float(f"{pw:.2e}")
        check(f"{label}: J = {pj}", row[i + 1] if v_ok else -1, pj, 2)
        check(f"{label}: lambda {pl:g}", row[i + 2] if v_ok else -1, pl, 3)
for t, p in ((9, 3.43), (13, 5.98), (17, 10.4), (67, 7500)):
    bound(f"T = {t}, checked inputs, best floor, worst split: at least {p:g}", checked_opt[t][0], p, True)
for t, p in ((9, 3.45), (13, 6.06), (17, 10.6), (67, 10000)):
    bound(f"T = {t}, checked inputs, best floor, equal pieces: at least {p:g}", checked_opt[t][3], p, True)
for t, p in ((191, 9.4e8), (193, 9.3e8), (200, 5.9e8)):
    bound(f"T = {t}, checked inputs, best floor, worst split: at least {p:g}", checked_opt[t][0], p, True)
for t, p in ((191, 7.5e9), (193, 7.7e9), (200, 5.7e9)):
    bound(f"T = {t}, checked inputs, best floor, equal pieces: at least {p:g}", checked_opt[t][3], p, True)


def checked_peak(sharp, lo=100, hi=207):
    """The T in [lo, hi] with the largest best-floor bound."""
    return max(range(lo, hi + 1), key=lambda t: best_checked_opt(t, sharp)[0])


peak_split, peak_equal = checked_peak(False), checked_peak(True)
print(f"Peak of the best-floor bound: T = {peak_split} for every split, "
      f"T = {peak_equal} at equal pieces")
check("checked inputs, best floor: the bound peaks at T = 191 for every split", peak_split, 191, 3)
check("checked inputs, best floor: the bound peaks at T = 193 at equal pieces", peak_equal, 193, 3)
check("checked inputs, best floor: peak value for every split is 9.44e8",
      exp(best_checked_opt(peak_split, False)[0]), 9.44e8, 3)
check("checked inputs, best floor: peak value at equal pieces is 7.78e9",
      exp(best_checked_opt(peak_equal, True)[0]), 7.78e9, 3)
check("checked inputs, best floor: at lambda = 0.373 the side condition holds up to T = 35,124",
      27 * 0.373 * WIDTH[1] ** 2 // (112 * BLUR ** 2 * TAU ** 2), 35124, 5)


def checked_crossing(sharp):
    """The last T with a positive best-floor bound, found by exponential then binary search."""
    lo, hi = 2, 4
    while best_checked_opt(hi, sharp)[0] > 0:
        lo, hi = hi, 2 * hi
        if hi > 10 ** 7:
            return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if best_checked_opt(mid, sharp)[0] > 0:
            lo = mid
        else:
            hi = mid
    return lo


for sharp, label in ((False, "every split"), (True, "equal pieces")):
    check(f"checked inputs, best floor, {label}: nontrivial through T = 207",
          checked_crossing(sharp), 207, 3)
checked_far = {}
for sharp in (False, True):
    v, (j, lam) = best_checked_opt(207, sharp)
    if j:
        checked_far[sharp] = (j, lam, checked_parts(207, j, 8, BLUR, sharp, lam))
    else:
        checked_far[sharp] = (0, 0.0, (-1e9, 0.0, 0.0, 0.0, 0.0, 0.0))
for sharp, name in ((False, "every split"), (True, "equal pieces")):
    j, lam, (v, kappa, xi, gain, b0c, cc) = checked_far[sharp]
    print(f"T = 207, best floor, {name}: J {j}, lambda {lam:.4g}, kappa {kappa:.4f}, xi {xi:.4f}, x {gain:.4f}")
check("checked inputs, best floor: J at T = 207 is 15", checked_far[False][0], 15, 2)
check("checked inputs, best floor: kappa at T = 207 is 29.4", checked_far[False][2][1], 29.4, 3)
check("checked inputs, best floor: xi at T = 207 is 3.63", checked_far[False][2][2], 3.63, 3)
check("checked inputs, best floor: xi at equal pieces at T = 207 is 1.78", checked_far[True][2][2], 1.78, 3)
check("checked inputs, best floor: x at T = 207 is 0.989", checked_far[False][2][3], 0.989, 3)
check("checked inputs, best floor: x at T = 208 is 1.001",
      checked_parts(208, 2, 8, BLUR, False, 1.0)[3], 1.001, 4)
check("checked inputs, best floor: at lambda = 1 the side condition holds up to T = 94,168",
      27 * WIDTH[1] ** 2 // (8 * 14 * BLUR ** 2 * TAU ** 2), 94168, 5)
BLUR_MAX = LOW / sqrt(2)  # the largest blur, where 2 blur^2 = rho0^2
CHECKED_ALL_US = (0.01, 0.04, 0.1, 0.2, 0.32, 0.46, 0.6, 0.73, 0.84, 0.92, 0.97, 0.995)


def checked_shape(hidden):
    """The polynomials, shares, widths, coefficients and largest share per polynomial for the checked bound."""
    if hidden:
        return HIDDEN_POLYS, HIDDEN_SHARE, HIDDEN_WIDTH, HIDDEN_COEFFS, HIDDEN_WMAX
    return POLYS, SHARE, WIDTH, COEFFS, WMAX3


def checked_eval(t, k, blur, sharp, hidden=False):
    """For fixed T, K and blur, a function giving the best (value, lambda, J, kappa, xi).
    None when the blur is outside its range, or Delta >= K, or x >= 1, or no J fits.
    hidden: only the five s1 polynomials are shown."""
    polys, share, width, coeffs, wmax = checked_shape(hidden)
    if blur < 0.5 or blur > BLUR_MAX * (1 + 1e-12):
        return None
    q = ripple(blur)
    drift = 13 * q * blur ** 2 * sqrt(t * coeffs / (LOW * LOW - blur * blur))
    if drift >= k:
        return None
    V = (k + 1 / k) * sqrt(2 * pi) * exp(k * k / 2)
    arg = 2.1 * t * coeffs * q
    if arg > 700:
        return None
    gain = sqrt(t * EPS) * (1 + sqrt(V * exp(arg)))
    if gain >= 1:
        return None
    b0 = hidden_shift(blur) if hidden else hard_shift(blur)
    a = [2 * TAU * (w / p) / (N * t) for w, p in zip(share, polys)]
    limit = int(N * t / (2 * TAU * wmax)) - 1
    if limit < 2:
        return None
    pen = 2 * log(1 - gain)
    base_xi = t * coeffs / 2 ** 112
    pref = N * TAU * blur ** 2 / 2
    kk = k * k
    if sharp:
        thr = [1 + 9 * t / s ** 2 for s in width]

        def cxi(lam):
            m = [x if x > lam else lam for x in thr]
            c = exp(sum(w * log(x) for w, x in zip(share, m)))
            xi = base_xi + pref * sum(p * t * t / (s * s * x) for p, s, x in zip(polys, width, m))
            return c, xi
    else:
        c0 = exp(sum(w * log(1 + 9 * t / s ** 2) for w, s in zip(share, width)))
        S = sum(p / s ** 2 for p, s in zip(polys, width))

        def cxi(lam):
            return floor_factor(lam) * c0, base_xi + pref * (t * t / lam) * S

    def Bval(j, D):
        depth = k * (1 + j / (kk + j)) ** (1 / j)
        disc = exp(sum(w * log(1 - j * x) for w, x in zip(share, a)))
        return depth * sqrt(disc) * D

    def best_j(lam):
        c, xi = cxi(lam)
        D = (1 - drift / k) * t * b0 / sqrt(c)
        if Bval(2, D) <= 4:
            j = 2
        else:
            hi = min(limit, max(2, int(k * D / 2 * 1.05) + 2))
            if 2 * hi < Bval(hi, D):
                j = hi
            else:
                lo = 2
                while lo < hi:
                    mid = (lo + hi) // 2
                    if 2 * mid >= Bval(mid, D):
                        hi = mid
                    else:
                        lo = mid + 1
                j = lo
        best = (-1e9, 0)
        for jj in (j - 1, j, j + 1):
            if 2 <= jj <= limit:
                v = min(2 * jj, Bval(jj, D))
                if v > best[0]:
                    best = (v, jj)
        kappa, j = best
        return kappa - xi + pen, j, kappa, xi

    lam_min = 112 * t * blur ** 2 * TAU ** 2 / (27 * min(width) ** 2)

    def best_lam(iters=14):
        lo, hi = log(max(1e-6, lam_min)), log(1e12)
        for _ in range(iters):
            a = lo + (hi - lo) / 3
            b = hi - (hi - lo) / 3
            if best_j(exp(a))[0] <= best_j(exp(b))[0]:
                lo = a
            else:
                hi = b
        lam = exp((lo + hi) / 2)
        v, j, kappa, xi = best_j(lam)
        if sharp and lam_min <= 1.0:
            v1, j1, kappa1, xi1 = best_j(1.0)
            if v1 >= v - 1e-12:
                return v1, 1.0, j1, kappa1, xi1
        return v, lam, j, kappa, xi

    return best_lam


def checked_fixed(t, j, k, blur, sharp, hidden=False):
    """For fixed T, J, K and blur: the best (value, lambda), or None when infeasible.
    hidden: only the five s1 polynomials are shown."""
    polys, share, width, coeffs, wmax = checked_shape(hidden)
    if blur < 0.5 or blur > BLUR_MAX * (1 + 1e-12):
        return None
    q = ripple(blur)
    drift = 13 * q * blur ** 2 * sqrt(t * coeffs / (LOW * LOW - blur * blur))
    if drift >= k:
        return None
    V = (k + 1 / k) * sqrt(2 * pi) * exp(k * k / 2)
    arg = 2.1 * t * coeffs * q
    if arg > 700:
        return None
    gain = sqrt(t * EPS) * (1 + sqrt(V * exp(arg)))
    if gain >= 1:
        return None
    if 2 * j * TAU * wmax >= N * t:
        return None
    b0 = hidden_shift(blur) if hidden else hard_shift(blur)
    a = [2 * TAU * (w / p) / (N * t) for w, p in zip(share, polys)]
    pen = 2 * log(1 - gain)
    base_xi = t * coeffs / 2 ** 112
    pref = N * TAU * blur ** 2 / 2
    kk = k * k
    depth = k * (1 + j / (kk + j)) ** (1 / j)
    disc = exp(sum(w * log(1 - j * x) for w, x in zip(share, a)))
    if sharp:
        thr = [1 + 9 * t / s ** 2 for s in width]

        def cxi(lam):
            m = [x if x > lam else lam for x in thr]
            c = exp(sum(w * log(x) for w, x in zip(share, m)))
            xi = base_xi + pref * sum(p * t * t / (s * s * x) for p, s, x in zip(polys, width, m))
            return c, xi
    else:
        c0 = exp(sum(w * log(1 + 9 * t / s ** 2) for w, s in zip(share, width)))
        S = sum(p / s ** 2 for p, s in zip(polys, width))

        def cxi(lam):
            return floor_factor(lam) * c0, base_xi + pref * (t * t / lam) * S

    lam_min = 112 * t * blur ** 2 * TAU ** 2 / (27 * min(width) ** 2)

    def val(lam):
        c, xi = cxi(lam)
        A = depth * sqrt(disc) * (1 - drift / k) * t * b0 / sqrt(c)
        return min(2 * j, A) - xi + pen

    lo, hi = log(max(1e-6, lam_min)), log(1e12)
    for _ in range(32):
        a = lo + (hi - lo) / 3
        b = hi - (hi - lo) / 3
        if val(exp(a)) <= val(exp(b)):
            lo = a
        else:
            hi = b
    lam = exp((lo + hi) / 2)
    v = val(lam)
    if sharp and lam_min <= 1.0:
        v1 = val(1.0)
        if v1 >= v - 1e-12:
            return v1, 1.0
    return v, lam


def checked_polish(t, j, sharp, k, blur, sk=0.03, sb=0.002, tol=1e-7, hidden=False):
    """Pattern search over K and blur for fixed T and J."""
    r = checked_fixed(t, j, k, blur, sharp, hidden)
    if r is None:
        return None
    v, lam = r
    while sk > tol or sb > tol * 1e-2:
        moved = False
        for dk, db in ((sk, 0), (-sk, 0), (0, sb), (0, -sb),
                       (sk, sb), (sk, -sb), (-sk, sb), (-sk, -sb)):
            k2, b2 = k * exp(dk), blur + db
            if k2 <= 0.1 or b2 < 0.5 or b2 > BLUR_MAX:
                continue
            r2 = checked_fixed(t, j, k2, b2, sharp, hidden)
            if r2 is not None and r2[0] > v:
                v, k, blur, lam = r2[0], k2, b2, r2[1]
                moved = True
        if not moved:
            sk *= 0.5
            sb *= 0.5
    return v, k, blur, lam


def checked_env_polish(t, sharp, k, blur, sk=0.03, sb=0.002, tol=1e-6, hidden=False):
    """Pattern search over K and blur, optimizing J and lambda at each point."""
    f = checked_eval(t, k, blur, sharp, hidden)
    if f is None:
        return None
    v, lam, j, kappa, xi = f()
    while sk > tol or sb > tol * 1e-2:
        moved = False
        for dk, db in ((sk, 0), (-sk, 0), (0, sb), (0, -sb),
                       (sk, sb), (sk, -sb), (-sk, sb), (-sk, -sb)):
            k2, b2 = k * exp(dk), blur + db
            if k2 <= 0.1 or b2 < 0.5 or b2 > BLUR_MAX:
                continue
            f2 = checked_eval(t, k2, b2, sharp, hidden)
            if f2 is None:
                continue
            v2, lam2, j2, kappa2, xi2 = f2()
            if v2 > v:
                v, k, blur, lam, j = v2, k2, b2, lam2, j2
                moved = True
        if not moved:
            sk *= 0.5
            sb *= 0.5
    return v, k, blur, lam, j


def best_checked_all(t, sharp, nk=16, top=4, jwin=3, hidden=False):
    """The best checked-input bound over K, blur, integer J and lambda.
    A grid over K and blur seeds an envelope search, then a fixed-J polish around the best orders."""
    ks = [0.4 * (10.0 / 0.4) ** (i / (nk - 1)) for i in range(nk)]

    def blur_min(k):
        if checked_eval(t, k, BLUR_MAX, sharp, hidden) is None:
            return None
        lo, hi = 0.5, BLUR_MAX
        if checked_eval(t, k, lo, sharp, hidden) is not None:
            return lo
        for _ in range(35):
            mid = (lo + hi) / 2
            if checked_eval(t, k, mid, sharp, hidden) is not None:
                hi = mid
            else:
                lo = mid
        return hi

    pts = []
    for k in ks:
        bmin = blur_min(k)
        if bmin is None:
            continue
        for u in CHECKED_ALL_US + (None,):
            blur = BLUR_MAX if u is None else bmin + (BLUR_MAX - bmin) * u
            if blur > BLUR_MAX * (1 + 1e-12):
                continue
            f = checked_eval(t, k, blur, sharp, hidden)
            if f is None:
                continue
            v, lam, j, kappa, xi = f()
            pts.append((v, k, blur, lam, j))
    if not pts:
        return -1e9, 0.0, 0.0, 0.0, 0
    pts.sort(key=lambda p: -p[0])
    seeds = []
    for p in pts:
        if all(abs(log(p[1] / q[1])) > 0.02 or abs(p[2] - q[2]) > 0.003 for q in seeds):
            seeds.append(p)
        if len(seeds) >= top:
            break
    refined = []
    for v, k, blur, lam, j in seeds:
        r = checked_env_polish(t, sharp, k, blur, hidden=hidden)
        if r is not None:
            refined.append(r)
    refined.sort(key=lambda p: -p[0])
    best = (-1e9, 0.0, 0.0, 0.0, 0)
    for v, k, blur, lam, j0 in refined[:2]:
        for j in range(max(2, j0 - jwin), j0 + jwin + 1):
            r = checked_polish(t, j, sharp, k, blur, hidden=hidden)
            if r is not None and r[0] > best[0]:
                best = (r[0], r[1], r[2], r[3], j)
    return best


print("Checked inputs with the best floor, K, blur, J and lambda")
print("   T | every split | K | blur | J | lambda | equal pieces | K | blur | J | lambda")
CHECKED_ALL_TS = (9, 17, 35, 67, 100, 150, 191, 207, 500, 1000, 1324, 2979, 10000, 100000, 1000000, 1500000)
checked_all_printed = {
    (9, False): (3.48, 7.831, 0.7562, 2, 0.3725),
    (9, True): (3.50, 7.833, 0.7572, 2, 1.00),
    (17, False): (10.5, 7.895, 0.7740, 2, 0.3770),
    (17, True): (10.7, 7.899, 0.7756, 2, 1.00),
    (35, False): (120, 7.959, 0.7930, 3, 0.3876),
    (35, True): (130, 7.967, 0.7959, 3, 1.00),
    (67, False): (7590, 8.003, 0.8086, 5, 0.4072),
    (67, True): (10300, 8.019, 0.8131, 5, 1.00),
    (100, False): (426000, 8.022, 0.8175, 8, 0.4281),
    (100, True): (825000, 8.044, 0.8231, 8, 1.00),
    (150, False): (1.24e8, 8.030, 0.8259, 11, 0.4610),
    (150, True): (5.16e8, 8.061, 0.8326, 11, 1.00),
    (191, False): (8.98e9, 8.029, 0.8308, 14, 0.4889),
    (191, True): (8.27e10, 8.066, 0.8379, 14, 1.00),
    (207, False): (4.40e10, 8.028, 0.8324, 15, 0.5001),
    (207, True): (5.71e11, 8.067, 0.8396, 15, 1.00),
    (500, False): (2.27e20, 7.975, 0.8497, 32, 0.7404),
    (500, True): (1.01e25, 8.031, 0.8557, 36, 1.00),
    (1000, False): (7.26e28, 7.899, 0.8646, 53, 1.287),
    (1000, True): (2.14e38, 7.925, 0.8649, 70, 1.00),
    (1324, False): (3.49e31, 7.863, 0.8712, 62, 1.760),
    (1324, True): (5.41e40, 7.853, 0.8677, 91, 1.00),
    (2979, False): (4.72e34, 7.757, 0.8924, 78, 6.249),
    (2979, True): (8.83e36, 7.751, 0.8912, 87, 5.290),
    (10000, False): (4.30e31, 7.612, 0.9269, 75, 74.53),
    (10000, True): (6.25e31, 7.612, 0.9269, 75, 74.89),
    (100000, False): (8.47e23, 7.327, 0.9906, 57, 11210),
    (100000, True): (8.94e23, 7.329, 0.9908, 57, 11230),
    (1000000, False): (6.79e7, 4.356, 0.9970, 20, 3.251e6),
    (1000000, True): (8.15e7, 4.355, 0.9970, 20, 3.279e6),
    (1500000, False): (1.77, 1.257, 0.9970, 2, 9.041e7),
    (1500000, True): (1.81, 1.255, 0.9970, 2, 9.136e7),
}
checked_all = {}
for t in CHECKED_ALL_TS:
    rows = []
    for sharp in (False, True):
        cv, ck, cb, clam, cj = best_checked_all(t, sharp)
        att = exp(cv) if cv > -1e8 else 0.0
        rows.append((att, ck, cb, cj, clam, cv))
    checked_all[t] = (rows[0], rows[1])
    rw, re = checked_all[t]
    print(f"{t:7d} | {rw[0]:11.4g} | {rw[1]:7.4g} | {rw[2]:7.4g} | {rw[3]:2d} | {rw[4]:9.4g} | "
          f"{re[0]:11.4g} | {re[1]:7.4g} | {re[2]:7.4g} | {re[3]:2d} | {re[4]:9.4g}")
for t in CHECKED_ALL_TS:
    for sharp, i in ((False, 0), (True, 1)):
        pa, pk, pb, pj, pl = checked_all_printed[t, sharp]
        row = checked_all[t][i]
        label = f"checked inputs, all parameters, T = {t}, {'equal pieces' if sharp else 'every split'}"
        check(f"{label}: {pa:g}", row[0], pa, 3)
        v_ok = float(f"{row[0]:.2e}") == float(f"{pa:.2e}")
        check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
        check(f"{label}: blur = {pb:g}", row[2] if v_ok else -1, pb, 4)
        check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
        check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)
for t, p in ((9, 3.4), (67, 7500), (1324, 3.4e31), (2979, 4.7e34)):
    bound(f"T = {t}, checked inputs, all parameters, every split: at least {p:g}",
          checked_all[t][0][0], p, True)
for t, p in ((9, 3.4), (67, 10000), (1324, 5.4e40), (2979, 8.8e36)):
    bound(f"T = {t}, checked inputs, all parameters, equal pieces: at least {p:g}",
          checked_all[t][1][0], p, True)
for sharp, (pt, pv, label) in ((False, (2979, 4.72e34, "every split")),
                               (True, (1324, 5.41e40, "equal pieces"))):
    vm = best_checked_all(pt - 1, sharp)[0]
    v0 = checked_all[pt][1 if sharp else 0][5]
    vp = best_checked_all(pt + 1, sharp)[0]
    ok = v0 > vm and v0 > vp
    check(f"checked inputs, all parameters, {label}: the bound peaks at T = {pt}",
          pt if ok else 0, pt, 5)
    check(f"checked inputs, all parameters, {label}: peak value {pv:g}",
          exp(v0) if ok else 0.0, pv, 3)
for sharp, (ct, label) in ((False, (1517834, "every split")),
                           (True, (1518514, "equal pieces"))):
    v0, kc, bc, lc, jc = best_checked_all(ct, sharp)
    v1 = best_checked_all(ct + 1, sharp)[0]
    last = ct if v0 > 0 and v1 <= 0 else 0
    check(f"checked inputs, all parameters, {label}: nontrivial through T = {ct}", last, ct, 7)
    check(f"checked inputs, all parameters, {label}: blur at the last T is rho0/sqrt(2)",
          bc if last else 0.0, BLUR_MAX, 6)
    check(f"checked inputs, all parameters, {label}: J at the last T is 2",
          jc if last else 0, 2, 2)
blur_row = checked_all[1000000][0]
blur_ok = float(f"{blur_row[0]:.2e}") == float(f"{6.79e7:.2e}")
check("checked inputs, all parameters: at T = 1,000,000 the best blur is rho0/sqrt(2)",
      blur_row[2] if blur_ok else -1, BLUR_MAX, 6)
print("Checked inputs for tilt-well key parts, K = 5.75, c0 = 0.2")
print("   T | J | worst split | equal pieces | kappa | main | tails, worst / equal | square, worst / equal | x")
tilt_checked = {}
for t, j in ((9, 3), (13, 4), (17, 5), (25, 7), (35, 9), (67, 15)):
    worst = tilt_checked_parts(t, 5.75, 0.2, j)
    equal = tilt_checked_parts(t, 5.75, 0.2, j, True)
    tilt_checked[t] = (exp(worst[0]), exp(equal[0]))
    print(f"{t:4d} | {j:2d} | {tilt_checked[t][0]:11.4g} | {tilt_checked[t][1]:11.4g} | {worst[1]:.3f} | "
          f"{worst[2]:.4f} | {worst[3]:.4f} / {equal[3]:.4f} | {worst[4]:.4f} / {equal[4]:.4f} | {worst[5]:.5f}")
for t, p in ((9, 2.09), (13, 2.66), (17, 2.58), (25, 1.43)):
    bound(f"T = {t}, tilt-well key parts, checked inputs, worst split: at least {p:g}", tilt_checked[t][0], p, True)
for t, p in ((9, 2.43), (13, 3.93), (17, 5.40), (25, 4.73), (35, 2.74)):
    bound(f"T = {t}, tilt-well key parts, checked inputs, equal pieces: at least {p:g}", tilt_checked[t][1], p, True)
for t, p in ((35, 0.639), (67, 0.0369)):
    check(f"tilt-well checked inputs: T = {t}, worst split, {p:g}", tilt_checked[t][0], p, 3)
check("tilt-well checked inputs: T = 67, equal pieces, 0.568", tilt_checked[67][1], 0.568, 3)
v9 = tilt_checked_parts(9, 5.75, 0.2, 3)
check("tilt-well checked inputs: b0 0.02912046", v9[6], 0.02912046, 7)
check("tilt-well checked inputs: x at T = 9 is 0.01056", v9[5], 0.01056, 4)
check("tilt-well checked inputs: kappa at T = 9 is 1.022", v9[1], 1.022, 4)
check("tilt-well checked inputs: tails at T = 9, worst split, 0.0453", v9[3], 0.0453, 3)
check("tilt-well checked inputs: square at T = 9, worst split, 0.0608", v9[4], 0.0608, 3)
v9e = tilt_checked_parts(9, 5.75, 0.2, 3, True)
check("tilt-well checked inputs: tails at T = 9, equal pieces, 0.0247", v9e[3], 0.0247, 3)
check("tilt-well checked inputs: square at T = 9, equal pieces, 0.0176", v9e[4], 0.0176, 3)
print("Checked inputs for tilt-well key parts on narrower intervals, K = 5.75, c0 = 0.2")
ETAS = (1, 2, 3, 4)
print(" eta |   T | worst split | equal pieces | delta")
eta_counts = {}
for eta in ETAS:
    _, bend = tilt_constants(eta)
    for t, j in ((9, 3), (13, 4), (17, 5), (25, 7), (35, 9), (67, 15)):
        worst = exp(tilt_checked_parts(t, 5.75, 0.2, j, eta=eta)[0])
        equal = exp(tilt_checked_parts(t, 5.75, 0.2, j, True, eta=eta)[0])
        eta_counts[eta, t] = (worst, equal)
        print(f"{eta:4d} | {t:3d} | {worst:11.4g} | {equal:11.4g} | {bend:.6f}")
eta_printed = {
    1: ((1.23, 1.25), (1.38, 1.41), (1.56, 1.62), (1.99, 2.18), (2.62, 3.29), (2.13, 6.28)),
    2: ((1.48, 1.54), (1.83, 1.97), (2.24, 2.59), (2.89, 4.45), (2.45, 6.20), (0.556, 2.66)),
    3: ((1.78, 1.92), (2.34, 2.83), (2.79, 4.12), (2.37, 6.02), (1.26, 4.67), (0.153, 1.17)),
    4: ((2.10, 2.44), (2.70, 3.95), (2.64, 5.46), (1.48, 4.84), (0.639, 2.83), (0.0369, 0.568)),
}
for eta in ETAS:
    for (t, _), (pw, pe) in zip(((9, 3), (13, 4), (17, 5), (25, 7), (35, 9), (67, 15)), eta_printed[eta]):
        check(f"tilt-well eta = {eta}, T = {t}, worst split: {pw:g}", eta_counts[eta, t][0], pw, 3)
        check(f"tilt-well eta = {eta}, T = {t}, equal pieces: {pe:g}", eta_counts[eta, t][1], pe, 3)
for eta, printed in ((1, 0.25), (2, 13 / 60), (3, 5 / 24), (4, 0.205)):
    check(f"tilt-well delta at eta = {eta}: {printed:.6f}", tilt_constants(eta)[1], printed, 4)
for eta, printed in ((1, 2 / 3), (2, 2), (3, 4), (4, 20 / 3)):
    check(f"tilt-well variance at eta = {eta}: {printed:.6f}", tilt_constants(eta)[0], printed, 4)
WMAX = max(s / p for s, p in zip(STOCK, POLYS))


def best_tilt_checked(t, sharp, eta):
    """The best checked-input bound over integer J satisfying the side condition."""
    return max(tilt_checked_parts(t, 5.75, 0.2, j, sharp, eta=eta)[0]
               for j in range(2, 31) if 2 * j * TAU * WMAX < N * t)


def first_fail(eta, sharp):
    for t in range(2, 201):
        if best_tilt_checked(t, sharp, eta) <= 0:
            return t
    return None


crossing_printed = {False: {1: 94, 2: 54, 3: 38, 4: 29},
                    True: {1: 172, 2: 100, 3: 71, 4: 55}}
for eta in ETAS:
    for sharp, label in ((False, "every split"), (True, "equal pieces")):
        fail = first_fail(eta, sharp)
        last = fail - 1 if fail else None
        check(f"tilt-well eta = {eta}, {label}: nontrivial through T = {crossing_printed[sharp][eta]}",
              last, crossing_printed[sharp][eta], 3)
for eta, printed in ((1, 222222), (2, 74074), (3, 37037), (4, 22222)):
    check(f"tilt-well eta = {eta}: r_m < 1 at lambda = 8/27 up to T = {printed}",
          int(2 * (8 / 27) * WIDTH[1] ** 2 / (tilt_constants(eta)[0] * TAU ** 2)), printed, 5)


def best_lam(t, j, sharp, eta):
    """The best floor lambda for the checked-input bound, by ternary search in log lambda."""
    lo, hi = log(1e-4), log(1e8)
    for _ in range(60):
        a = lo + (hi - lo) / 3
        b = hi - (hi - lo) / 3
        if (tilt_checked_parts(t, 5.75, 0.2, j, sharp, eta=eta, lam=exp(a))[0]
                <= tilt_checked_parts(t, 5.75, 0.2, j, sharp, eta=eta, lam=exp(b))[0]):
            lo = a
        else:
            hi = b
    lam = exp((lo + hi) / 2)
    return tilt_checked_parts(t, 5.75, 0.2, j, sharp, eta=eta, lam=lam)[0], lam


def best_tilt_checked_opt(t, sharp, eta, jmax=12):
    """The best checked-input bound over integer J and lambda, subject to r_m < 1."""
    best, args = -float("inf"), (2, 1.0)
    for j in range(2, jmax + 1):
        if 2 * j * TAU * WMAX >= N * t:
            continue
        v, lam = best_lam(t, j, sharp, eta)
        if v > best:
            best, args = v, (j, lam)
    if best <= 0:
        return best, (0, 0.0)
    return best, args


print("Checked inputs for tilt-well key parts with the best floor, eta = 4")
print("   T | worst split | J | lambda | equal pieces | J | lambda")
opt_printed = {
    (9, False): (2.24, 2, 0.51), (9, True): (2.44, 3, 1.0),
    (13, False): (3.23, 4, 0.586), (13, True): (3.95, 4, 1.0),
    (17, False): (4.15, 4, 0.893), (17, True): (5.46, 5, 1.0),
    (25, False): (5.23, 5, 1.69), (25, True): (6.05, 6, 1.65),
    (35, False): (5.83, 6, 3.17), (35, True): (6.28, 6, 3.22),
    (67, False): (6.40, 6, 11.6), (67, True): (6.53, 6, 11.7),
    (100, False): (6.52, 6, 25.9), (100, True): (6.58, 6, 26.0),
    (200, False): (6.51, 6, 104), (200, True): (6.52, 6, 104),
    (1000, False): (5.80, 7, 2580), (1000, True): (5.81, 7, 2580),
    (10000, False): (3.10, 7, 258000), (10000, True): (3.10, 7, 258000),
}
opt_table = {}
for t in (9, 13, 17, 25, 35, 67, 100, 200, 1000, 10000):
    (vw, (jw, lw)), (ve, (je, le)) = (best_tilt_checked_opt(t, sh, 4) for sh in (False, True))
    vw, ve = exp(vw), exp(ve)
    opt_table[t] = (vw, jw, lw, ve, je, le)
    print(f"{t:5d} | {vw:11.4g} | {jw:2d} | {lw:8.3g} | {ve:11.4g} | {je:2d} | {le:8.3g}")
for t in (9, 13, 17, 25, 35, 67, 100, 200, 1000, 10000):
    for sharp, i in ((False, 0), (True, 3)):
        pw, pj, pl = opt_printed[t, sharp]
        row = opt_table[t]
        label = f"tilt-well best floor, T = {t}, {'equal pieces' if sharp else 'worst split'}"
        check(f"{label}: {pw:g}", row[i], pw, 3)
        v_ok = float(f"{row[i]:.2e}") == float(f"{pw:.2e}")
        check(f"{label}: J = {pj}", row[i + 1] if v_ok else -1, pj, 2)
        check(f"{label}: lambda {pl:g}", row[i + 2] if v_ok else -1, pl, 3)
for t, p in ((9, 2.23), (13, 3.22), (17, 4.14), (25, 5.21), (35, 5.80), (67, 6.38)):
    bound(f"T = {t}, tilt-well checked inputs, best floor, worst split: at least {p:g}",
          opt_table[t][0], p, True)
for t, p in ((9, 2.43), (13, 3.94), (17, 5.44), (25, 6.03), (35, 6.26), (67, 6.51)):
    bound(f"T = {t}, tilt-well checked inputs, best floor, equal pieces: at least {p:g}",
          opt_table[t][3], p, True)


def tilt_setup(t, eta, stock=STOCK, hidden=False):
    """Constants for the checked-input bound with tilt-well key parts and fixed t.
    hidden: only the five s1 polynomials are shown."""
    polys, width = (HIDDEN_POLYS, HIDDEN_WIDTH) if hidden else (POLYS, WIDTH)
    if hidden:
        stock = HIDDEN_SHARE
    var, bend = tilt_constants(eta)
    w = [s / p for s, p in zip(stock, polys)]
    B = [N * TAU * var / (s * s) for s in width]
    b0 = exp(sum(s / 2 * log(b / x) for s, b, x in zip(stock, B, w)))
    basec = exp(sum(s * log(1 + 9 * t / (W * W)) for s, W in zip(stock, width)))
    return var, bend, w, B, b0, basec, stock, polys, width


def tilt_eval_all(t, k, c0, lam, sharp, eta, setup=None, jcap=40):
    """The checked-input bound with the best integer J for fixed K, c0 and floor lambda,
    and the J and kappa that attain it."""
    var, bend, w, B, b0, basec, stock, polys, width = setup if setup else tilt_setup(t, eta)
    x = sqrt(t * EPS) * (1 + exp(k * k / 2))
    if x >= 1:
        return -1e9, 0, 0.0, x, 0.0
    if sharp:
        M = [max(1 + 9 * t / (W * W), lam) for W in width]
        c = exp(sum(s * log(m) for s, m in zip(stock, M)))
        r = [t * TAU * b / (2 * N * m) for b, m in zip(B, M)]
        tails_base = 3.03 / N * sum(
            p * y ** 1.5 * sqrt(b / m) for p, y, b, m in zip(polys, w, B, M))
    else:
        M = [lam] * len(width)
        c = floor_factor(lam) * basec
        r = [t * TAU * b / (2 * N * lam) for b in B]
        tails_base = 3.03 / N * sqrt(1 / lam) * sum(
            p * y ** 1.5 * sqrt(b) for p, y, b in zip(polys, w, B))
    if max(r) >= 1:
        return -1e9, 0, 0.0, x, 0.0
    sqexp = t * t * sum(p * b / (4 * m * (1 - y)) for p, b, m, y in zip(polys, B, M, r))
    if sqexp >= log(2):
        return -1e9, 0, 0.0, x, sqexp
    square = exp(sqexp) - 1
    tails = bend * k ** 3 * c0 ** -1.5 * tails_base
    wmax = max(w)
    a = 2 * TAU * wmax / (N * t)
    sc = sqrt(c)
    jmax = min(jcap, int(1 / a))
    while jmax > 0 and 2 * jmax * TAU * wmax >= N * t:
        jmax -= 1
    while jmax < jcap and 2 * (jmax + 1) * TAU * wmax < N * t:
        jmax += 1
    if jmax < 2:
        return -1e9, 0, 0.0, x, sqexp
    lg = [p * y for p, y in zip(polys, w)]
    lc = log(c0)

    def D(q):
        return sc * ((1 + a * q) ** (q / 2) + c0 ** (q / 2))

    def Dp(q):
        return sc * ((1 + a * q) ** (q / 2) * (0.5 * log(1 + a * q) + q * a / (2 * (1 + a * q)))
                     + c0 ** (q / 2) * 0.5 * lc)

    def rhs(j):
        return k * t * b0 * exp(sum(g * log(1 - j * a * (y / wmax)) for g, y in zip(lg, w)))

    def capped(j):
        return (j / 2) * D(j / 2) <= rhs(j)

    if capped(2):
        lo, hi = 2, jmax
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if capped(mid):
                lo = mid
            else:
                hi = mid - 1
        cands = [lo] + ([lo + 1] if lo + 1 <= jmax else [])
    else:
        cands = [2]
    best = (-1e9, 0, 0.0)
    for j in cands:
        rj = rhs(j)
        if rj <= 0:
            continue
        if (j / 2) * D(j / 2) <= rj:
            kap = j / 2
        else:
            lo2, hi2 = 0.0, j / 2
            q = j / 4
            for _ in range(60):
                g = q * D(q) - rj
                if g > 0:
                    hi2 = q
                else:
                    lo2 = q
                if hi2 - lo2 <= 1e-15 * max(1.0, hi2):
                    break
                gp = D(q) + q * Dp(q)
                if gp > 0:
                    qn = q - g / gp
                else:
                    qn = -1.0
                if not (lo2 < qn < hi2):
                    qn = (lo2 + hi2) / 2
                q = qn
            kap = (lo2 + hi2) / 2
        if kap <= 0:
            continue
        total = exp(-kap) + tails + square
        val = 2 * log(1 - x) - log(total) - t * sum(polys) * N / 2 ** 112
        if val > best[0] + 1e-15 or (abs(val - best[0]) <= 1e-15 and j < best[1]):
            best = (val, j, kap)
    if best[0] <= -1e9:
        return -1e9, 0, 0.0, x, sqexp
    return best[0], best[1], best[2], x, sqexp


def tilt_kmax(t):
    """Largest K with x < 1 at this T and error."""
    y = 1 / sqrt(t * EPS) - 1
    return sqrt(2 * log(y)) if y > 1 else 0.0


def nelder_mead(f, x0, step, bounds, maxiter=3000, tol=1e-10):
    """Minimizes f on R^n with coordinate clamping to bounds; f returns a float."""
    def clamp(x):
        return [min(max(v, lo), hi) for v, (lo, hi) in zip(x, bounds)]

    def ev(x):
        xc = clamp(x)
        return f(xc), xc

    n = len(x0)
    pts = [clamp(list(x0))]
    for i in range(n):
        p = list(x0)
        p[i] += step[i]
        pts.append(clamp(p))
    vals = [f(p) for p in pts]
    for _ in range(maxiter):
        order = sorted(range(n + 1), key=lambda i: vals[i])
        pts = [pts[i] for i in order]
        vals = [vals[i] for i in order]
        spread = max(abs(pts[i][j] - pts[0][j]) for i in range(1, n + 1) for j in range(n))
        vspread = vals[-1] - vals[0]
        if spread < tol or vspread < 1e-14:
            break
        c = [sum(pts[i][j] for i in range(n)) / n for j in range(n)]
        xr = [c[j] + (c[j] - pts[-1][j]) for j in range(n)]
        vr, xr = ev(xr)
        if vr < vals[0]:
            xe = [c[j] + 2 * (xr[j] - c[j]) for j in range(n)]
            ve, xe = ev(xe)
            if ve < vr:
                pts[-1], vals[-1] = xe, ve
            else:
                pts[-1], vals[-1] = xr, vr
        elif vr < vals[-2]:
            pts[-1], vals[-1] = xr, vr
        else:
            xc = [c[j] + 0.5 * (pts[-1][j] - c[j]) for j in range(n)]
            vc, xc = ev(xc)
            if vc < vals[-1]:
                pts[-1], vals[-1] = xc, vc
            else:
                for i in range(1, n + 1):
                    pts[i] = clamp([pts[0][j] + 0.5 * (pts[i][j] - pts[0][j]) for j in range(n)])
                    vals[i] = f(pts[i])
    order = sorted(range(n + 1), key=lambda i: vals[i])
    return vals[order[0]], pts[order[0]]


def best_tilt_all(t, sharp, eta=None, warm=None, nk=8, nc=10, nl=10, seeds=6,
                  tol=1e-10, maxiter=3000, grid=True, hidden=False):
    """The best checked-input bound over K, c0, integer J and floor lambda, with r_m < 1.
    hidden: only the five s1 polynomials are shown."""
    eta = ETA if eta is None else eta
    setup = tilt_setup(t, eta, hidden=hidden)
    var, bend, w, B, b0, basec, _, _, width = setup
    kx = tilt_kmax(t)
    if kx <= 0.3:
        return -1e9, 0.0, 0.0, 0.0, 0, 0.0
    lam_min = t * var * TAU ** 2 / (2 * min(width) ** 2)
    llo = max(1e-12, 1.001 * lam_min)
    lhi = max(0.5 * var * t * t, 1e5 * t * t, 100 * llo)
    klo, khi = 0.01, 0.999 * kx
    lc_lo, lc_hi = -31.0, 8.5
    ll_lo, ll_hi = log(llo), min(110.0, log(lhi))

    def neg(x):
        k, lc, ll = x
        if k <= klo or k >= khi or lc <= lc_lo or lc >= lc_hi or ll <= ll_lo or ll >= ll_hi:
            return 1e9
        v = tilt_eval_all(t, k, exp(lc), exp(ll), sharp, eta, setup)[0]
        return -v if v > -1e8 else 1e9

    def decode(x):
        v = tilt_eval_all(t, x[0], exp(x[1]), exp(x[2]), sharp, eta, setup)
        return v[0], x[0], exp(x[1]), exp(x[2]), v[1], v[2]

    pts = []
    if warm is not None and warm[0] > 0 and warm[1] > 0 and warm[2] > 0:
        pts.append((warm[0], warm[1], warm[2]))
        if len(warm) > 3 and warm[3]:
            scale = (t / warm[3]) ** 2
            pts.append((warm[0], warm[1], warm[2] * scale))
            pts.append((warm[0], warm[1], warm[2] * sqrt(scale)))
    if warm is None or grid:
        ks = [0.3 + (khi - 0.3) * i / (nk - 1) for i in range(nk)]
        cs = [1e-12 * 1e13 ** (i / (nc - 1)) for i in range(nc)]
        ls = [llo * (lhi / llo) ** (i / (nl - 1)) for i in range(nl)]
        for k in ks:
            for c0 in cs:
                for lam in ls:
                    v = tilt_eval_all(t, k, c0, lam, sharp, eta, setup)[0]
                    if v > -1e8:
                        pts.append((v, k, c0, lam))
        pts.sort(key=lambda p: -p[0])
    else:
        pts = [(tilt_eval_all(t, k, c0, lam, sharp, eta, setup)[0], k, c0, lam)
               for k, c0, lam in pts]
        pts.sort(key=lambda p: -p[0])

    chosen = []
    for v, k, c0, lam in pts:
        if all(abs(log(k / k2)) > 0.05 or abs(log(c0 / c2)) > 0.5 or abs(log(lam / l2)) > 0.5
               for _, k2, c2, l2 in chosen):
            chosen.append((v, k, c0, lam))
        if len(chosen) >= seeds:
            break
    if not chosen:
        return -1e9, 0.0, 0.0, 0.0, 0, 0.0
    best = None
    for v, k, c0, lam in chosen:
        x0 = [min(max(k, klo + 1e-9), khi - 1e-9),
              min(max(log(c0), lc_lo + 1e-9), lc_hi - 1e-9),
              min(max(log(lam), ll_lo + 1e-9), ll_hi - 1e-9)]
        nv, x = nelder_mead(neg, x0, [0.3, 0.5, 0.7],
                            [(klo, khi), (lc_lo, lc_hi), (ll_lo, ll_hi)],
                            maxiter=maxiter, tol=tol)
        r = decode(x)
        if best is None or r[0] > best[0] + 1e-15:
            best = r
        elif abs(r[0] - best[0]) <= 1e-15:
            if r[4] < best[4] or (r[4] == best[4] and r[3] < best[3]):
                best = r
    if best[0] <= -1e8:
        return -1e9, 0.0, 0.0, 0.0, 0, 0.0
    if sharp:
        thr = min(1 + 9 * t / (W * W) for W in width)
        if best[3] <= thr:
            v = tilt_eval_all(t, best[1], best[2], 1.0, sharp, eta, setup)
            best = (v[0], best[1], best[2], 1.0, v[1], v[2])
    return best


print("Checked inputs for tilt-well key parts with all four parameters, eta = 4")
print("         T | every split | K | c0 | J | lambda | equal pieces | K | c0 | J | lambda")
TILT_ALL_TS = (9, 17, 35, 67, 100, 200, 500, 941, 955, 1000, 2000, 10000, 100000, 1000000, 10 ** 9)
tilt_all_printed = {
    (9, False): (2.24, 5.717, 0.1891, 2, 0.5199),
    (9, True): (2.491, 5.794, 0.1348, 3, 1),
    (17, False): (4.165, 5.76, 0.1756, 5, 0.8459),
    (17, True): (5.467, 5.768, 0.1944, 5, 1),
    (35, False): (5.856, 5.697, 0.1738, 6, 3.255),
    (35, True): (6.298, 5.688, 0.1864, 6, 3.231),
    (67, False): (6.525, 5.65, 0.1472, 6, 12.18),
    (67, True): (6.65, 5.648, 0.1501, 6, 12.18),
    (100, False): (6.748, 5.621, 0.1299, 6, 27.48),
    (100, True): (6.805, 5.62, 0.1311, 6, 27.48),
    (200, False): (6.971, 5.569, 0.1029, 6, 111.6),
    (200, True): (6.985, 5.569, 0.1032, 6, 111.6),
    (500, False): (7.094, 5.496, 0.07468, 6, 705.5),
    (500, True): (7.096, 5.496, 0.07471, 6, 705.6),
    (941, False): (7.113, 5.444, 0.05955, 6, 2506),
    (941, True): (7.114, 5.444, 0.05956, 6, 2506),
    (955, False): (7.113, 5.443, 0.05923, 6, 2581),
    (955, True): (7.114, 5.443, 0.05924, 6, 2581),
    (1000, False): (7.113, 5.439, 0.05826, 6, 2831),
    (1000, True): (7.114, 5.439, 0.05827, 6, 2831),
    (2000, False): (7.094, 5.381, 0.04529, 6, 1.132e4),
    (2000, True): (7.094, 5.381, 0.04529, 6, 1.132e4),
    (10000, False): (6.957, 5.24, 0.02497, 6, 2.8e5),
    (10000, True): (6.957, 5.24, 0.02497, 6, 2.8e5),
    (100000, False): (6.651, 5.03, 0.01039, 6, 2.721e7),
    (100000, True): (6.657, 5.031, 0.0104, 6, 2.723e7),
    (1000000, False): (6.253, 4.812, 0.004169, 6, 2.609e9),
    (1000000, True): (6.308, 4.812, 0.004214, 6, 2.626e9),
    (10 ** 9, False): (1.524, 3.956, 7.422e-6, 2, 1.354e15),
    (10 ** 9, True): (5.158, 4.099, 0.0002255, 5, 2.297e15),
}
tilt_all = {}
for t in TILT_ALL_TS:
    rows = []
    for sharp in (False, True):
        v, k, c0, lam, j, kap = best_tilt_all(t, sharp)
        att = exp(v) if v > -1e8 else 0.0
        rows.append((att, k, c0, j, lam, v))
    tilt_all[t] = (rows[0], rows[1])
    rw, re = tilt_all[t]
    print(f"{t:10d} | {rw[0]:11.4g} | {rw[1]:7.4g} | {rw[2]:7.4g} | {rw[3]:2d} | {rw[4]:9.4g} | "
          f"{re[0]:11.4g} | {re[1]:7.4g} | {re[2]:7.4g} | {re[3]:2d} | {re[4]:9.4g}")
for t in TILT_ALL_TS:
    for sharp, i in ((False, 0), (True, 1)):
        pa, pk, pc, pj, pl = tilt_all_printed[t, sharp]
        row = tilt_all[t][i]
        label = f"tilt-well all parameters, T = {t}, {'equal pieces' if sharp else 'every split'}"
        check(f"{label}: {pa:g}", row[0], pa, 4)
        v_ok = float(f"{row[0]:.3e}") == float(f"{pa:.3e}")
        check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
        check(f"{label}: c0 = {pc:g}", row[2] if v_ok else -1, pc, 4)
        check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
        check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)
for t, p in ((67, 6.52), (941, 7.11), (955, 7.11), (10 ** 6, 6.25), (10 ** 9, 1.52)):
    bound(f"T = {t}, tilt-well all parameters, every split: at least {p:g}",
          tilt_all[t][0][0], p, True)
for t, p in ((67, 6.64), (941, 7.11), (955, 7.11), (10 ** 6, 6.30), (10 ** 9, 5.15)):
    bound(f"T = {t}, tilt-well all parameters, equal pieces: at least {p:g}",
          tilt_all[t][1][0], p, True)

tilt_tail = {}
for t in (10 ** 12, 10 ** 15, 10 ** 17):
    v, k, c0, lam, j, kap = best_tilt_all(t, True)
    tilt_tail[t] = (exp(v) if v > -1e8 else 0.0, k, c0, j, lam, v)
print("Equal pieces at large T: " + ", ".join(
    f"T = {t:g}: {tilt_tail[t][0]:.4g} (K = {tilt_tail[t][1]:.4g}, c0 = {tilt_tail[t][2]:.4g}, "
    f"J = {tilt_tail[t][3]}, lambda = {tilt_tail[t][4]:.4g})" for t in (10 ** 12, 10 ** 15, 10 ** 17)))
tilt_tail_printed = {
    10 ** 12: (3.885, 3.263, 7.041e-6, 5, 1.936e21),
    10 ** 15: (2.394, 2.216, 6.026e-8, 4, 1.556e27),
    10 ** 17: (1.076, 1.261, 2.165e-10, 2, 1.373e31),
}
for t in (10 ** 12, 10 ** 15, 10 ** 17):
    pa, pk, pc, pj, pl = tilt_tail_printed[t]
    row = tilt_tail[t]
    label = f"tilt-well all parameters, equal pieces, T = {t}"
    check(f"{label}: {pa:g}", row[0], pa, 4)
    v_ok = float(f"{row[0]:.3e}") == float(f"{pa:.3e}")
    check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
    check(f"{label}: c0 = {pc:g}", row[2] if v_ok else -1, pc, 4)
    check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
    check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)

for sharp, pt, pv, label in ((False, 955, 7.11, "every split"),
                              (True, 941, 7.11, "equal pieces")):
    vm = best_tilt_all(pt - 1, sharp)[0]
    v0 = tilt_all[pt][1 if sharp else 0][5]
    vp = best_tilt_all(pt + 1, sharp)[0]
    ok = v0 > vm and v0 > vp
    check(f"tilt-well all parameters, {label}: peaks at T = {pt}", pt if ok else 0, pt, 5)
    check(f"tilt-well all parameters, {label}: peak value {pv:g}", exp(v0) if ok else 0.0, pv, 3)


def best_tilt_weights(t, sharp, eta=None, warm=None, tol=1e-10, maxiter=3000):
    """The best checked-input bound over K, c0, integer J, floor lambda and the block
    weight on the first block, with r_m < 1 and the weight split evenly within a block.
    Returns the value, K, c0, lambda, J, kappa and the first block's weight."""
    eta = ETA if eta is None else eta
    var, bend = tilt_constants(eta)
    kx = tilt_kmax(t)
    if kx <= 0.3:
        return -1e9, 0.0, 0.0, 0.0, 0, 0.0, 0.0
    lam_min = t * var * TAU ** 2 / (2 * WIDTH[1] ** 2)
    llo = max(1e-12, 1.001 * lam_min)
    lhi = max(0.5 * var * t * t, 1e5 * t * t, 100 * llo)
    klo, khi = 0.01, 0.999 * kx
    lc_lo, lc_hi = -31.0, 8.5
    ll_lo, ll_hi = log(llo), min(110.0, log(lhi))
    s_lo, s_hi = log(1e-4), log(0.5)

    def eval_w(k, c0, lam, s1):
        return tilt_eval_all(t, k, c0, lam, sharp, eta, tilt_setup(t, eta, (s1, 1 - s1)))

    def neg(x):
        k, lc, ll, ls = x
        if not (klo < k < khi and lc_lo < lc < lc_hi and ll_lo < ll < ll_hi and s_lo < ls < s_hi):
            return 1e9
        v = eval_w(k, exp(lc), exp(ll), exp(ls))[0]
        return -v if v > -1e8 else 1e9

    if warm is not None and warm[0] > 0 and warm[1] > 0 and warm[2] > 0 and len(warm) > 4:
        k0, c0_0, lam0, t0, s10 = warm
        lam0 *= (t / t0) ** 2
        starts = [s10, 0.8 * s10, 1.25 * s10, 0.0315, 0.05, 0.2, 0.4]
    else:
        base = best_tilt_all(t, sharp, eta)
        if base[0] <= -1e8:
            return -1e9, 0.0, 0.0, 0.0, 0, 0.0, 0.0
        k0, c0_0, lam0 = base[1], base[2], base[3]
        starts = [0.005, 0.015, 0.0315, 0.045, 0.07, 0.2, 0.4]
    best = None
    for s1 in starts:
        x0 = [min(max(k0, klo + 1e-9), khi - 1e-9),
              min(max(log(c0_0), lc_lo + 1e-9), lc_hi - 1e-9),
              min(max(log(lam0), ll_lo + 1e-9), ll_hi - 1e-9),
              min(max(log(s1), s_lo + 1e-9), s_hi - 1e-9)]
        _, x = nelder_mead(neg, x0, [0.2, 0.4, 0.5, 0.5],
                           [(klo, khi), (lc_lo, lc_hi), (ll_lo, ll_hi), (s_lo, s_hi)],
                           maxiter=maxiter, tol=tol)
        v = eval_w(x[0], exp(x[1]), exp(x[2]), exp(x[3]))
        r = (v[0], x[0], exp(x[1]), exp(x[2]), v[1], v[2], exp(x[3]))
        if best is None or r[0] > best[0] + 1e-15:
            best = r
        elif abs(r[0] - best[0]) <= 1e-15 and (r[4] < best[4] or (r[4] == best[4] and r[3] < best[3])):
            best = r
    if best is None or best[0] <= -1e8:
        return -1e9, 0.0, 0.0, 0.0, 0, 0.0, 0.0
    if sharp:
        thr = min(1 + 9 * t / (W * W) for W in WIDTH)
        if best[3] <= thr:
            v = eval_w(best[1], best[2], 1.0, best[6])
            best = (v[0], best[1], best[2], 1.0, v[1], v[2], best[6])
    return best


print("Checked inputs for tilt-well key parts with all five parameters, eta = 4")
print("         T | every split | K | c0 | J | lambda | s1 | equal pieces | K | c0 | J | lambda | s1")
TILT_WEIGHT_TS = TILT_ALL_TS
tilt_weights_printed = {
    (9, False): (2.274, 5.775, 0.1581, 3, 0.4879, 0.04506),
    (9, True): (2.539, 5.798, 0.1308, 3, 1, 0.04434),
    (17, False): (4.257, 5.762, 0.173, 5, 0.8518, 0.0448),
    (17, True): (5.594, 5.769, 0.1926, 5, 1, 0.04497),
    (35, False): (5.958, 5.699, 0.1716, 6, 3.292, 0.04099),
    (35, True): (6.403, 5.69, 0.184, 6, 3.27, 0.04118),
    (67, False): (6.623, 5.651, 0.1456, 6, 12.32, 0.03794),
    (67, True): (6.749, 5.649, 0.1485, 6, 12.32, 0.03796),
    (100, False): (6.844, 5.622, 0.1286, 6, 27.78, 0.03658),
    (100, True): (6.901, 5.621, 0.1297, 6, 27.78, 0.03658),
    (200, False): (7.062, 5.57, 0.102, 6, 112.8, 0.03491),
    (200, True): (7.076, 5.569, 0.1023, 6, 112.8, 0.03491),
    (500, False): (7.18, 5.497, 0.0741, 6, 712.5, 0.03356),
    (500, True): (7.182, 5.497, 0.07413, 6, 712.5, 0.03356),
    (941, False): (7.197, 5.445, 0.05913, 6, 2530, 0.03297),
    (941, True): (7.198, 5.445, 0.05913, 6, 2530, 0.03297),
    (955, False): (7.197, 5.444, 0.05881, 6, 2606, 0.03295),
    (955, True): (7.198, 5.444, 0.05882, 6, 2606, 0.03295),
    (1000, False): (7.197, 5.44, 0.05785, 6, 2857, 0.03292),
    (1000, True): (7.198, 5.44, 0.05785, 6, 2857, 0.03292),
    (2000, False): (7.175, 5.381, 0.045, 6, 1.142e4, 0.03249),
    (2000, True): (7.175, 5.381, 0.045, 6, 1.142e4, 0.03249),
    (10000, False): (7.034, 5.24, 0.02484, 6, 2.825e5, 0.03194),
    (10000, True): (7.034, 5.24, 0.02485, 6, 2.825e5, 0.03194),
    (100000, False): (6.722, 5.031, 0.01036, 6, 2.744e7, 0.03169),
    (100000, True): (6.728, 5.031, 0.01037, 6, 2.746e7, 0.03164),
    (1000000, False): (6.32, 4.812, 0.004165, 6, 2.63e9, 0.03199),
    (1000000, True): (6.374, 4.813, 0.00421, 6, 2.648e9, 0.03155),
    (10 ** 9, False): (1.651, 3.976, 8.156e-6, 2, 1.349e15, 0.2481),
    (10 ** 9, True): (5.21, 4.099, 0.0002268, 6, 2.313e15, 0.03151),
}
tilt_weights = {}
for t in TILT_WEIGHT_TS:
    rows = []
    for sharp in (False, True):
        v, k, c0, lam, j, kap, s1 = best_tilt_weights(t, sharp)
        att = exp(v) if v > -1e8 else 0.0
        rows.append((att, k, c0, j, lam, v, s1))
    tilt_weights[t] = (rows[0], rows[1])
    rw, re = tilt_weights[t]
    print(f"{t:10d} | {rw[0]:11.4g} | {rw[1]:7.4g} | {rw[2]:7.4g} | {rw[3]:2d} | {rw[4]:9.4g} | {rw[6]:8.5g} | "
          f"{re[0]:11.4g} | {re[1]:7.4g} | {re[2]:7.4g} | {re[3]:2d} | {re[4]:9.4g} | {re[6]:8.5g}")
for t in TILT_WEIGHT_TS:
    for sharp, i in ((False, 0), (True, 1)):
        pa, pk, pc, pj, pl, ps = tilt_weights_printed[t, sharp]
        row = tilt_weights[t][i]
        label = f"tilt-well all weights, T = {t}, {'equal pieces' if sharp else 'every split'}"
        check(f"{label}: {pa:g}", row[0], pa, 4)
        v_ok = float(f"{row[0]:.3e}") == float(f"{pa:.3e}")
        check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
        check(f"{label}: c0 = {pc:g}", row[2] if v_ok else -1, pc, 4)
        check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
        check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)
        check(f"{label}: s1 = {ps:g}", row[6] if v_ok else -1, ps, 4)
for t, p in ((67, 6.62), (941, 7.19), (955, 7.19), (10 ** 6, 6.31), (10 ** 9, 1.65)):
    bound(f"T = {t}, tilt-well all weights, every split: at least {p:g}",
          tilt_weights[t][0][0], p, True)
for t, p in ((67, 6.74), (941, 7.19), (955, 7.19), (10 ** 6, 6.37), (10 ** 9, 5.20)):
    bound(f"T = {t}, tilt-well all weights, equal pieces: at least {p:g}",
          tilt_weights[t][1][0], p, True)

tilt_weights_tail = {}
for t in (10 ** 12, 10 ** 15, 10 ** 17):
    v, k, c0, lam, j, kap, s1 = best_tilt_weights(t, True)
    tilt_weights_tail[t] = (exp(v) if v > -1e8 else 0.0, k, c0, j, lam, v, s1)
print("Equal pieces at large T, with the weights: " + ", ".join(
    f"T = {t:g}: {tilt_weights_tail[t][0]:.4g} (K = {tilt_weights_tail[t][1]:.4g}, "
    f"c0 = {tilt_weights_tail[t][2]:.4g}, J = {tilt_weights_tail[t][3]}, "
    f"lambda = {tilt_weights_tail[t][4]:.4g}, s1 = {tilt_weights_tail[t][6]:.4g})"
    for t in (10 ** 12, 10 ** 15, 10 ** 17)))
tilt_weights_tail_printed = {
    10 ** 12: (3.922, 3.264, 7.138e-6, 5, 1.948e21, 0.03151),
    10 ** 15: (2.414, 2.217, 6.177e-8, 4, 1.562e27, 0.03151),
    10 ** 17: (1.083, 1.263, 2.247e-10, 3, 1.373e31, 0.03151),
}
for t in (10 ** 12, 10 ** 15, 10 ** 17):
    pa, pk, pc, pj, pl, ps = tilt_weights_tail_printed[t]
    row = tilt_weights_tail[t]
    label = f"tilt-well all weights, equal pieces, T = {t}"
    check(f"{label}: {pa:g}", row[0], pa, 4)
    v_ok = float(f"{row[0]:.3e}") == float(f"{pa:.3e}")
    check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
    check(f"{label}: c0 = {pc:g}", row[2] if v_ok else -1, pc, 4)
    check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
    check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)
    check(f"{label}: s1 = {ps:g}", row[6] if v_ok else -1, ps, 4)

for sharp, pt, pv, label in ((False, 913, 7.197, "every split"),
                              (True, 899, 7.198, "equal pieces")):
    vm = best_tilt_weights(pt - 1, sharp)[0]
    v0 = best_tilt_weights(pt, sharp)[0]
    vp = best_tilt_weights(pt + 1, sharp)[0]
    ok = v0 > vm and v0 > vp
    check(f"tilt-well all weights, {label}: peaks at T = {pt}", pt if ok else 0, pt, 5)
    check(f"tilt-well all weights, {label}: peak value {pv:g}", exp(v0) if ok else 0.0, pv, 4)


def tilt_all_crossing(eta, sharp, steps=30, hidden=False):
    """The last T with a positive all-parameters bound, by doubling then bisection with warm starts.
    hidden: only the five s1 polynomials are shown."""
    t = 1000
    f = best_tilt_all(t, sharp, eta, hidden=hidden)
    if f[0] <= 0:
        return None
    warm = (f[1], f[2], f[3], t)
    lo = t
    while True:
        t *= 2
        f = best_tilt_all(t, sharp, eta, warm=warm, grid=False, hidden=hidden)
        if f[0] <= 0:
            hi = t
            break
        lo = t
        warm = (f[1], f[2], f[3], t)
        if t > 10 ** 25:
            return None
    for _ in range(steps):
        mid = (lo + hi) / 2
        fm = best_tilt_all(mid, sharp, eta, warm=warm, grid=False, hidden=hidden)
        if fm[0] > 0:
            lo = mid
            warm = (fm[1], fm[2], fm[3], mid)
        else:
            hi = mid
    return (lo + hi) / 2


tilt_all_crossing_printed = {
    (False, 1): 7.3694e10, (False, 2): 7.3697e10, (False, 3): 7.3698e10, (False, 4): 7.3698e10,
    (True, 1): 1.2549e17, (True, 2): 1.2549e17, (True, 3): 1.2549e17, (True, 4): 1.2549e17,
}
for eta in ETAS:
    for sharp, label in ((False, "every split"), (True, "equal pieces")):
        ct = tilt_all_crossing(eta, sharp)
        check(f"tilt-well all parameters, eta = {eta}, {label}: nontrivial through "
              f"T = {tilt_all_crossing_printed[sharp, eta]:g}",
              ct if ct else 0.0, tilt_all_crossing_printed[sharp, eta], 5)


def tilt_weights_crossing(eta, sharp, steps=30):
    """The last T with a positive all-weights bound, by doubling then bisection with warm starts."""
    t = 1000
    f = best_tilt_weights(t, sharp, eta)
    if f[0] <= 0:
        return None
    warm = (f[1], f[2], f[3], t, f[6])
    lo = t
    while True:
        t *= 2
        f = best_tilt_weights(t, sharp, eta, warm=warm)
        if f[0] <= 0:
            hi = t
            break
        lo = t
        warm = (f[1], f[2], f[3], t, f[6])
        if t > 10 ** 25:
            return None
    for _ in range(steps):
        mid = (lo + hi) / 2
        fm = best_tilt_weights(mid, sharp, eta, warm=warm)
        if fm[0] > 0:
            lo = mid
            warm = (fm[1], fm[2], fm[3], mid, fm[6])
        else:
            hi = mid
    return (lo + hi) / 2


tilt_weights_crossing_printed = {
    (False, 1): 1.0783e11, (False, 2): 1.0784e11, (False, 3): 1.0784e11, (False, 4): 1.0784e11,
    (True, 1): 1.2766e17, (True, 2): 1.2766e17, (True, 3): 1.2766e17, (True, 4): 1.2766e17,
}
for eta in ETAS:
    for sharp, label in ((False, "every split"), (True, "equal pieces")):
        ct = tilt_weights_crossing(eta, sharp)
        check(f"tilt-well all weights, eta = {eta}, {label}: nontrivial through "
              f"T = {tilt_weights_crossing_printed[sharp, eta]:g}",
              ct if ct else 0.0, tilt_weights_crossing_printed[sharp, eta], 5)


def opt_crossing(eta, sharp):
    """The last T with a positive best-floor bound, found by exponential then binary search."""
    lo = 2
    hi = 4
    while best_tilt_checked_opt(hi, sharp, eta)[0] > 0:
        lo, hi = hi, 2 * hi
        if hi > 10 ** 7:
            return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if best_tilt_checked_opt(mid, sharp, eta)[0] > 0:
            lo = mid
        else:
            hi = mid
    return lo


opt_crossing_printed = {False: 32236, True: 32242}
for eta in ETAS:
    for sharp, label in ((False, "every split"), (True, "equal pieces")):
        last = opt_crossing(eta, sharp)
        check(f"tilt-well best floor, eta = {eta}, {label}: nontrivial through T = {opt_crossing_printed[sharp]}",
              last, opt_crossing_printed[sharp], 5)
print("Hidden commitment: free inputs")
h_cont = hidden_shift(0.0)
h_disc = hidden_shift(SIGMA)
h_stock = hidden_gauss_shift(0.0, VAR)
h_258 = hidden_gauss_shift(SIGMA, 20 / 3)
print(f"hidden b0: hard continuous {h_cont:.5f}, hard discrete {h_disc:.5f}, "
      f"stock {h_stock:.5f}, width 2.58 {h_258:.5f}")
print("   T | hard, K = 7.9 | hard continuous, K = 8 | stock, K = 5.8 | width 2.58, K = 8")
hidden_free = {}
for t in (2, 3, 5, 9, 13, 17, 25):
    hidden_free[t] = (
        exp(log_lower(t, 7.9, SIGMA, h_disc, HIDDEN_SHARE, LOW, hidden=True)),
        exp(log_lower(t, 8, 0, h_cont, HIDDEN_SHARE, LOW, hidden=True)),
        exp(log_tilt(t, 5.8, 1.0, HIDDEN_WIDTH, hidden=True)[0]),
        exp(log_lower(t, 8, SIGMA, h_258, HIDDEN_SHARE, LOW, hidden=True)),
    )
    print(f"{t:4d} | " + " ".join(f"{x:10.4g}" for x in hidden_free[t]))
hidden_local = {}
for t in (9, 13, 17):
    hidden_local[t] = (
        exp(log_lower(t, 7.9, SIGMA, h_disc, HIDDEN_SHARE, LOW, local=True, hidden=True)),
        exp(log_tilt(t, 5.8, 1.0, HIDDEN_WIDTH, local=True, hidden=True)[0]),
        exp(log_lower(t, 8, SIGMA, h_258, HIDDEN_SHARE, LOW, local=True, hidden=True)),
    )
    print(f"hidden local, T = {t}: hard {hidden_local[t][0]:.4g}, stock {hidden_local[t][1]:.4g}, "
          f"width 2.58 {hidden_local[t][2]:.4g}")
hidden_free_printed = {
    2: (1.027, 1.026, 1.056, 1.072),
    3: (1.06, 1.061, 1.111, 1.152),
    5: (1.156, 1.167, 1.272, 1.398),
    9: (1.478, 1.539, 1.838, 2.392),
    13: (2.043, 2.221, 2.944, 4.794),
    17: (3.008, 3.451, 5.13, 10.95),
    25: (7.66, 10.06, 19.26, 79.56),
}
hidden_local_printed = {
    9: (1.476, 1.837, 2.382),
    13: (2.035, 2.939, 4.751),
    17: (2.988, 5.113, 10.78),
}
check("hidden commitment: b0 hard discrete", h_disc, 0.002472, 4)
check("hidden commitment: b0 stock", h_stock, 0.005215, 4)
check("hidden commitment: b0 width 2.58", h_258, 0.005019, 4)
for t in (2, 3, 5, 9, 13, 17, 25):
    for name, x, p in zip(("hard, K = 7.9", "hard continuous, K = 8", "stock, K = 5.8", "width 2.58, K = 8"),
                          hidden_free[t], hidden_free_printed[t]):
        check(f"hidden commitment, free inputs, T = {t}, {name}: {p:g}", x, p, 4)
for t in (9, 13, 17):
    for name, x, p in zip(("hard", "stock", "width 2.58"), hidden_local[t], hidden_local_printed[t]):
        check(f"hidden commitment, local test, T = {t}, {name}: {p:g}", x, p, 4)

print("Hidden commitment: checked inputs with the best floor, K, blur, J and lambda")
print("   T | every split | K | blur | J | lambda | equal pieces | K | blur | J | lambda")
HIDDEN_CHECKED_TS = (9, 17, 35, 67, 100, 150, 191, 207, 500, 1000, 1324, 2979, 5000, 10000,
                     100000, 1000000, 3000000)
hidden_checked_printed = {
    (9, False): (1.17, 7.308, 0.7215, 2, 0.3689),
    (9, True): (1.17, 7.308, 0.7216, 2, 1),
    (17, False): (1.34, 7.379, 0.7408, 2, 0.37),
    (17, True): (1.34, 7.38, 0.7411, 2, 1),
    (35, False): (1.84, 7.458, 0.7622, 2, 0.3725),
    (35, True): (1.84, 7.46, 0.7628, 2, 1),
    (67, False): (3.18, 7.525, 0.7808, 2, 0.3771),
    (67, True): (3.21, 7.529, 0.7819, 2, 1),
    (100, False): (5.55, 7.563, 0.7919, 2, 0.382),
    (100, True): (5.67, 7.569, 0.7933, 2, 1),
    (150, False): (12.7, 7.6, 0.8027, 2, 0.3897),
    (150, True): (13.3, 7.609, 0.8047, 2, 1),
    (191, False): (24.7, 7.619, 0.809, 2, 0.3962),
    (191, True): (26.7, 7.631, 0.8113, 2, 1),
    (207, False): (31.9, 7.626, 0.811, 2, 0.3987),
    (207, True): (35.0, 7.638, 0.8135, 2, 1),
    (500, False): (2460, 7.678, 0.8323, 5, 0.4475),
    (500, True): (4130, 7.705, 0.8365, 5, 1),
    (1000, False): (1.14e6, 7.69, 0.8476, 9, 0.5386),
    (1000, True): (7.08e6, 7.733, 0.8528, 9, 1),
    (1324, False): (3.00e7, 7.671, 0.8535, 11, 0.6199),
    (1324, True): (5.51e8, 7.734, 0.8588, 12, 1),
    (2979, False): (1.42e12, 7.636, 0.8714, 22, 1.013),
    (2979, True): (7.95e15, 7.685, 0.8736, 26, 1),
    (5000, False): (4.19e14, 7.583, 0.8837, 29, 1.744),
    (5000, True): (9.44e18, 7.594, 0.8809, 43, 1),
    (10000, False): (8.02e15, 7.5, 0.9016, 36, 5.023),
    (10000, True): (1.76e17, 7.497, 0.9003, 41, 4.079),
    (100000, False): (2.25e12, 7.202, 0.9657, 30, 635.9),
    (100000, True): (2.29e12, 7.202, 0.9657, 30, 634.7),
    (1000000, False): (3.96e7, 6.052, 0.997, 19, 1.075e5),
    (1000000, True): (4.01e7, 6.052, 0.997, 19, 1.074e5),
    (3000000, False): (3.18, 1.836, 0.997, 2, 1.05e7),
    (3000000, True): (3.19, 1.836, 0.997, 2, 1.053e7),
}
hidden_checked = {}
for t in HIDDEN_CHECKED_TS:
    rows = []
    for sharp in (False, True):
        cv, ck, cb, clam, cj = best_checked_all(t, sharp, hidden=True)
        att = exp(cv) if cv > -1e8 else 0.0
        rows.append((att, ck, cb, cj, clam, cv))
    hidden_checked[t] = (rows[0], rows[1])
    rw, re = hidden_checked[t]
    print(f"{t:7d} | {rw[0]:11.4g} | {rw[1]:7.4g} | {rw[2]:7.4g} | {rw[3]:2d} | {rw[4]:9.4g} | "
          f"{re[0]:11.4g} | {re[1]:7.4g} | {re[2]:7.4g} | {re[3]:2d} | {re[4]:9.4g}")
for t in HIDDEN_CHECKED_TS:
    for sharp, i in ((False, 0), (True, 1)):
        pa, pk, pb, pj, pl = hidden_checked_printed[t, sharp]
        row = hidden_checked[t][i]
        label = f"hidden commitment, checked inputs, T = {t}, {'equal pieces' if sharp else 'every split'}"
        check(f"{label}: {pa:g}", row[0], pa, 3)
        v_ok = float(f"{row[0]:.2e}") == float(f"{pa:.2e}")
        check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
        check(f"{label}: blur = {pb:g}", row[2] if v_ok else -1, pb, 4)
        check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
        check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)
for t, p in ((500, 2400), (1000, 1.1e6), (100000, 2.2e12), (1000000, 3.8e7)):
    bound(f"hidden commitment, T = {t}, checked inputs, every split: at least {p:g}",
          hidden_checked[t][0][0], p, True)
for t, p in ((500, 4000), (1000, 7e6), (100000, 2.2e12), (1000000, 3.9e7)):
    bound(f"hidden commitment, T = {t}, checked inputs, equal pieces: at least {p:g}",
          hidden_checked[t][1][0], p, True)
hidden_checked_peak = {}
for sharp, (pt, pv, label) in ((False, (10458, 8.10e15, "every split")),
                               (True, (5009, 9.44e18, "equal pieces"))):
    vm = best_checked_all(pt - 1, sharp, hidden=True)[0]
    v0 = best_checked_all(pt, sharp, hidden=True)[0]
    vp = best_checked_all(pt + 1, sharp, hidden=True)[0]
    ok = v0 > vm and v0 > vp
    hidden_checked_peak[sharp] = (pt, exp(v0))
    print(f"hidden checked inputs, {label}: at T = {pt}, value {v0:.4f}, attempts {exp(v0):.4g}")
    check(f"hidden commitment, checked inputs, {label}: the bound peaks at T = {pt}",
          pt if ok else 0, pt, 5)
    check(f"hidden commitment, checked inputs, {label}: peak value {pv:g}",
          exp(v0) if ok else 0.0, pv, 3)
hidden_v31 = best_checked_all(3100000, False, hidden=True)[0]
hidden_v32 = best_checked_all(3200000, False, hidden=True)[0]
print(f"hidden checked inputs: value at T = 3,100,000 is {hidden_v31:.4f}; "
      f"at T = 3,200,000 is {hidden_v32:.4f}")
check("hidden commitment, checked inputs: positive at T = 3,100,000 and not at T = 3,200,000",
      1 if hidden_v31 > 0 and hidden_v32 <= 0 else 0, 1, 2)

print("Hidden commitment: checked inputs for tilt-well key parts with all four parameters, eta = 4")
print("         T | every split | K | c0 | J | lambda | equal pieces | K | c0 | J | lambda")
HIDDEN_TILT_TS = (9, 17, 35, 67, 100, 200, 500, 941, 955, 1000, 2000, 10000, 100000, 1000000,
                  10 ** 9, 10 ** 11, 10 ** 12, 10 ** 15, 10 ** 17)
hidden_tilt_printed = {
    (9, False): (1.128, 5.46, 0.4185, 2, 0.3854),
    (9, True): (1.131, 5.464, 0.3006, 2, 1),
    (17, False): (1.277, 5.532, 0.1756, 2, 0.401),
    (17, True): (1.289, 5.541, 0.1268, 2, 1),
    (35, False): (1.835, 5.639, 0.07632, 2, 0.433),
    (35, True): (1.936, 5.655, 0.05933, 2, 1),
    (67, False): (3.615, 5.675, 0.08445, 4, 0.5622),
    (67, True): (4.387, 5.7, 0.07929, 4, 1),
    (100, False): (5.118, 5.643, 0.1025, 5, 0.9446),
    (100, True): (6.699, 5.639, 0.1258, 6, 1),
    (200, False): (6.542, 5.574, 0.1026, 6, 3.54),
    (200, True): (6.994, 5.567, 0.1109, 6, 3.526),
    (500, False): (7.058, 5.497, 0.07939, 6, 22.32),
    (500, True): (7.132, 5.496, 0.08043, 6, 22.32),
    (941, False): (7.141, 5.444, 0.06394, 6, 79.37),
    (941, True): (7.162, 5.444, 0.06419, 6, 79.37),
    (955, False): (7.142, 5.443, 0.06361, 6, 81.75),
    (955, True): (7.162, 5.443, 0.06385, 6, 81.75),
    (1000, False): (7.144, 5.439, 0.06259, 6, 89.65),
    (1000, True): (7.162, 5.439, 0.06281, 6, 89.65),
    (2000, False): (7.146, 5.381, 0.04883, 6, 358.7),
    (2000, True): (7.151, 5.38, 0.04888, 6, 358.7),
    (10000, False): (7.023, 5.24, 0.02701, 6, 8885),
    (10000, True): (7.024, 5.24, 0.02701, 6, 8885),
    (100000, False): (6.725, 5.031, 0.01129, 6, 8.645e5),
    (100000, True): (6.725, 5.031, 0.01129, 6, 8.646e5),
    (1000000, False): (6.371, 4.813, 0.004584, 6, 8.337e7),
    (1000000, True): (6.373, 4.813, 0.004585, 6, 8.34e7),
    (10 ** 9, False): (4.038, 4.086, 0.0001453, 5, 6.111e13),
    (10 ** 9, True): (5.21, 4.099, 0.0002479, 6, 7.289e13),
    (10 ** 11, False): (1.077, 3.215, 1.205e-07, 2, 6.085e17),
    (10 ** 11, True): (4.368, 3.56, 2.705e-05, 5, 6.531e17),
    (10 ** 12, False): (0.9992, 1.111, 2.986e-07, 2, 1.275e22),
    (10 ** 12, True): (3.922, 3.264, 7.848e-06, 5, 6.138e19),
    (10 ** 15, False): (0.9708, 0.01, 1.242e-06, 2, 9.999e34),
    (10 ** 15, True): (2.414, 2.217, 6.864e-08, 4, 4.922e25),
    (10 ** 17, False): (0.7272, 0.01, 5.844e-07, 2, 1e39),
    (10 ** 17, True): (1.083, 1.263, 2.54e-10, 3, 4.325e29),
}
hidden_tilt = {}
for t in HIDDEN_TILT_TS:
    rows = []
    for sharp in (False, True):
        v, k, c0, lam, j, kap = best_tilt_all(t, sharp, hidden=True)
        att = exp(v) if v > -1e8 else 0.0
        rows.append((att, k, c0, j, lam, v))
    hidden_tilt[t] = (rows[0], rows[1])
    rw, re = hidden_tilt[t]
    print(f"{t:10d} | {rw[0]:11.4g} | {rw[1]:7.4g} | {rw[2]:7.4g} | {rw[3]:2d} | {rw[4]:9.4g} | "
          f"{re[0]:11.4g} | {re[1]:7.4g} | {re[2]:7.4g} | {re[3]:2d} | {re[4]:9.4g}")
for t in HIDDEN_TILT_TS:
    for sharp, i in ((False, 0), (True, 1)):
        pa, pk, pc, pj, pl = hidden_tilt_printed[t, sharp]
        row = hidden_tilt[t][i]
        label = f"hidden commitment, tilt-well all parameters, T = {t}, {'equal pieces' if sharp else 'every split'}"
        check(f"{label}: {pa:g}", row[0], pa, 4)
        v_ok = float(f"{row[0]:.3e}") == float(f"{pa:.3e}")
        check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
        check(f"{label}: c0 = {pc:g}", row[2] if v_ok else -1, pc, 4)
        check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
        check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)
for t, p in ((100000, 6.7), (10 ** 9, 4.0), (10 ** 11, 1.05)):
    bound(f"hidden commitment, T = {t}, tilt-well all parameters, every split: at least {p:g}",
          hidden_tilt[t][0][0], p, True)
for t, p in ((100000, 6.7), (10 ** 9, 5.2), (10 ** 12, 3.9), (10 ** 15, 2.4), (10 ** 17, 1.05)):
    bound(f"hidden commitment, T = {t}, tilt-well all parameters, equal pieces: at least {p:g}",
          hidden_tilt[t][1][0], p, True)
hidden_tilt_tail_printed = {
    10 ** 12: (3.922, 3.264, 7.848e-06, 5, 6.138e19),
    10 ** 15: (2.414, 2.217, 6.864e-08, 4, 4.922e25),
    10 ** 17: (1.083, 1.263, 2.54e-10, 3, 4.325e29),
}
for t in (10 ** 12, 10 ** 15, 10 ** 17):
    pa, pk, pc, pj, pl = hidden_tilt_tail_printed[t]
    row = hidden_tilt[t][1]
    label = f"hidden commitment, tilt-well all parameters, equal pieces, T = {t}"
    check(f"{label}: {pa:g}", row[0], pa, 4)
    v_ok = float(f"{row[0]:.3e}") == float(f"{pa:.3e}")
    check(f"{label}: K = {pk:g}", row[1] if v_ok else -1, pk, 4)
    check(f"{label}: c0 = {pc:g}", row[2] if v_ok else -1, pc, 4)
    check(f"{label}: J = {pj}", row[3] if v_ok else -1, pj, 3)
    check(f"{label}: lambda = {pl:g}", row[4] if v_ok else -1, pl, 4)
for sharp, pt, pv, label in ((False, 1422, 7.15, "every split"),
                              (True, 1127, 7.16, "equal pieces")):
    vm = best_tilt_all(pt - 1, sharp, hidden=True)[0]
    v0 = best_tilt_all(pt, sharp, hidden=True)[0]
    vp = best_tilt_all(pt + 1, sharp, hidden=True)[0]
    ok = v0 > vm and v0 > vp
    print(f"hidden tilt-well all parameters, {label}: at T = {pt}, value {v0:.4f}, attempts {exp(v0):.4g}")
    check(f"hidden commitment, tilt-well all parameters, {label}: peaks at T = {pt}",
          pt if ok else 0, pt, 5)
    check(f"hidden commitment, tilt-well all parameters, {label}: peak value {pv:g}",
          exp(v0) if ok else 0.0, pv, 3)
hidden_tilt_crossing_printed = {False: 6.4700e11, True: 1.2766e17}
for sharp, label in ((False, "every split"), (True, "equal pieces")):
    ct = tilt_all_crossing(ETA, sharp, hidden=True)
    print(f"hidden tilt-well all parameters, eta = {ETA}, {label}: crossing {ct!r}")
    check(f"hidden commitment, tilt-well all parameters, eta = {ETA}, {label}: nontrivial through "
          f"T = {hidden_tilt_crossing_printed[sharp]:g}",
          ct if ct else 0.0, hidden_tilt_crossing_printed[sharp], 5)

print("Ranges")
last1 = max(t for t in range(2, 400) if log_lower(t, 7.9, SIGMA, b_disc // 1e-5 * 1e-5, SHARE, LOW, True) <= 1.5)
last2 = max(t for t in range(2, 400) if 5.8 * disc * sqrt(t) * b0 <= 2 / 3)
check("at b0 = 0.01853, kappa reaches 3/2 after T = 106", last1, 106, 3)
check("kappa reaches 2/3 after T = 18", last2, 18, 2)
late = {t: max(log_tilt(t, x / 100, 0.005, WIDE)[0] for x in range(40, 640, 2)) / t for t in (19, 25, 35, 50, 100, 300, 600)}
print("ln attempts over T, at the best K: " + ", ".join(f"{t}: {v:.3f}" for t, v in late.items()))
for t, p in ((25, 0.583), (50, 0.568), (300, 0.267)):
    check(f"beyond the cap, e^({p} T) at T = {t}", late[t], p, 3)
print("Side conditions")
check("14 T sigma^2 tau^2 stays under the narrower width squared up to T = 36,443",
      WIDTH[1] ** 2 // (14 * SIGMA ** 2 * TAU ** 2), 36443, 5)
check("r_m < 1 at lambda = 8/27 stays under it up to T = 22,222",
      int(2 * (8 / 27) * WIDTH[1] ** 2 / (VAR * TAU ** 2)), 22222, 5)
check("2 sigma^2 is 0.49 of 1.41^2", 2 * SIGMA ** 2 / LOW ** 2, 0.49, 2)
assert SIGMA >= 0.5 and all(2 * TAU * w / p < N for w, p in zip(SHARE + (0.005, 0.995, 1), POLYS + POLYS + (6,)))
check("ripple 6.3e-5", q, 6.3e-5, 2)
check("blur 1.45", exp(2.1 * COEFFS * q), 1.45, 3)
check("drift 0.017", 13 * q * SIGMA ** 2 * sqrt(COEFFS / (LOW ** 2 - SIGMA ** 2)), 0.017, 2)
check("b0 continuous 0.02028", b_cont, 0.02028, 4)
if CONTROLS:
    print(f"controls: {len(failed)} of {count} checks failed, as they must" if len(failed) == count else "CONTROLS DID NOT ALL FAIL")
    sys.exit(0 if len(failed) == count else 1)
print("failed: " + (", ".join(failed) or "none"))
sys.exit(1 if failed else 0)
