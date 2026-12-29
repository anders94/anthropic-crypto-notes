"""Numbers for proofs/lower-bounds/reject-checked.md: attempts under checked inputs, from below and from above.

Run:  python3 reject-checked.py              prints the table and checks each printed figure
      python3 reject-checked.py --controls   changes the error and the widths; each check must then fail
"""
import sys
from math import e, exp, log, pi, sqrt

CONTROLS = "--controls" in sys.argv
N, TAU = 256, 49
EPS = 2.0 ** (-56 if CONTROLS else -64)
WIDTH = (124000, 27000 if CONTROLS else 24500)
SPREAD, POLYS, SHARE = (6.3, 1.41), (5, 6), (11 / 28, 17 / 28)  # the least hard pair, block sizes, block weights
failed, count = [], 0


def check(name, x, printed, digits):
    """x, rounded to the given number of significant digits, is the printed figure."""
    global count
    count += 1
    holds = float(f"{x:.{digits - 1}e}") == float(f"{printed:.{digits - 1}e}")
    print(("ok   " if holds else "FAIL ") + name)
    if not holds:
        failed.append(name)


B0 = exp(sum(w / 2 * log(N * TAU * r * r / (s * s) * k / w) for w, r, s, k in zip(SHARE, SPREAD, WIDTH, POLYS)))
HIDDEN_SHARE, HIDDEN_POLYS, HIDDEN_SPREAD, HIDDEN_WIDTH = (1.0,), (5,), (1.41,), (WIDTH[0],)
HIDDEN_B0 = exp(sum(w / 2 * log(N * TAU * r * r / (s * s) * k / w)
                    for w, r, s, k in zip(HIDDEN_SHARE, HIDDEN_SPREAD, HIDDEN_WIDTH, HIDDEN_POLYS)))


def log_lower(t, m, k):
    """The logarithm of the lower bound on attempts, at order m and cut k."""
    gain = sqrt(t * EPS) * (1 + sqrt((k + 1 / k) * sqrt(2 * pi) * exp(k * k / 2)))
    depth = k * (1 + m / (k * k + m)) ** (1 / m)
    discount = exp(sum(w * log(1 - 2 * m * TAU * (w / p) / (N * t)) for w, p in zip(SHARE, POLYS)))
    return min(2 * m, depth * sqrt(discount) * t * B0) + 2 * log(1 - gain) if gain < 1 else -1e9


def log_joint(t):
    """The logarithm of the attempts of the joint cut test at an equal split, for every challenge, and its exponent s."""
    best = None
    for s in range(2, 200):
        a = [(s * s + s) * t * r * r / (w * w) * TAU * TAU for r, w in zip(SPREAD, WIDTH)]
        if max(a) < 1:
            log_mu = -sum(p * N / (2 * TAU) * log(1 - x) for p, x in zip(POLYS, a))
            delta = EPS * (e * s) ** 2 / (1 + EPS * (e * s) ** 2)
            v = (t * log_mu - log(delta)) / s - log(1 - delta)
            best = min(best or (v, s), (v, s))
    return best


def discount_hidden(t, m):
    """Gamma for a hidden commitment: five s1 polynomials, each with weight 1/5."""
    return exp(sum(w * log(1 - 2 * m * TAU * (w / p) / (N * t))
                   for w, p in zip(HIDDEN_SHARE, HIDDEN_POLYS)))


def log_lower_hidden(t, m, k):
    """The lower bound with a hidden commitment: only the five s1 polynomials show."""
    gain = sqrt(t * EPS) * (1 + sqrt((k + 1 / k) * sqrt(2 * pi) * exp(k * k / 2)))
    depth = k * (1 + m / (k * k + m)) ** (1 / m)
    return min(2 * m, depth * sqrt(discount_hidden(t, m)) * t * HIDDEN_B0) + 2 * log(1 - gain) if gain < 1 else -1e9


def log_joint_hidden(t):
    """The joint cut test with a hidden commitment, and its exponent s."""
    best = None
    for s in range(2, 100000):
        a = [(s * s + s) * t * r * r / (w * w) * TAU * TAU for r, w in zip(HIDDEN_SPREAD, HIDDEN_WIDTH)]
        if max(a) >= 1:
            break
        log_mu = -sum(p * N / (2 * TAU) * log(1 - x) for p, x in zip(HIDDEN_POLYS, a))
        delta = EPS * (e * s) ** 2 / (1 + EPS * (e * s) ** 2)
        v = (t * log_mu - log(delta)) / s - log(1 - delta)
        best = min(best or (v, s), (v, s))
    return best


print(f"b0 = {B0:.6f}")
print("   T  m | lower bound at K = 8, best K, exponent over T b0 | joint test: s, attempts")
rows = {}
for t, m in ((2, 2), (3, 2), (5, 2), (9, 2), (13, 2), (17, 2), (25, 3), (67, 6), (100, 9)):
    at8 = log_lower(t, m, 8)
    best = max(log_lower(t, m, k / 100) for k in range(700, 870))
    joint, s = log_joint(t)
    rows[t] = (exp(at8), exp(best), best / (t * B0), exp(joint), joint / (t * B0))
    print(f"{t:4d} {m:2d} | {exp(at8):10.4g} {exp(best):10.4g} {best / (t * B0):6.2f} | {s:3d} {exp(joint):10.4g}")

check("b0 = 0.02028", B0, 0.02028, 4)
for t, low, up in ((9, 4.13, 4.92), (13, 7.89, 10.1), (17, 15.1, 21.0), (67, 51100, 434000)):
    unit = 10.0 ** (len(str(int(rows[t][0]))) - 3)
    check(f"T = {t}: at least {low} attempts at K = 8", rows[t][0] // unit * unit, low, 3)
    check(f"T = {t}: the joint test takes {up} attempts", rows[t][3], up, 3)
check("the exponent over T b0 is 7.8 at T = 9", rows[9][2], 7.8, 2)
check("the exponent over T b0 is 8.0 at T = 67", rows[67][2], 8.0, 2)
check("the joint test's exponent over T b0 is 8.7 at T = 9", rows[9][4], 8.7, 2)
check("the joint test's exponent over T b0 is 9.6 at T = 67", rows[67][4], 9.6, 2)

print("Hidden commitment: only the five s1 polynomials show")
print(f"hidden b0 = {HIDDEN_B0:.6f}")
print("   T  m | lower bound at K = 8, best K, exponent over T b0 | joint test: s, attempts")
hidden_rows = {}
for t, m in ((9, 2), (13, 2), (17, 2), (67, 6)):
    at8 = log_lower_hidden(t, m, 8)
    best = max(log_lower_hidden(t, m, k / 100) for k in range(700, 870))
    joint, s = log_joint_hidden(t)
    hidden_rows[t] = (exp(at8), exp(best), best / (t * HIDDEN_B0), exp(joint), joint / (t * HIDDEN_B0))
    print(f"{t:4d} {m:2d} | {exp(at8):10.4g} {exp(best):10.4g} {best / (t * HIDDEN_B0):6.2f} | {s:3d} {exp(joint):10.4g}")

for t, low, up in ((9, 1.16, 1.24), (13, 1.25, 1.36), (17, 1.36, 1.50), (67, 3.98, 5.09)):
    unit = 10.0 ** (len(str(int(hidden_rows[t][0]))) - 3)
    check(f"hidden commitment, T = {t}: at least {low} attempts at K = 8",
          hidden_rows[t][0] // unit * unit, low, 3)
    check(f"hidden commitment, T = {t}: the joint test takes {up} attempts", hidden_rows[t][3], up, 3)
check("hidden commitment: the exponent over T b0 is 7.26 at T = 9", hidden_rows[9][2], 7.26, 3)
check("hidden commitment: the exponent over T b0 is 7.54 at T = 67", hidden_rows[67][2], 7.54, 3)
check("hidden commitment: the joint test's exponent over T b0 is 8.39 at T = 9", hidden_rows[9][4], 8.39, 3)
check("hidden commitment: the joint test's exponent over T b0 is 8.53 at T = 67", hidden_rows[67][4], 8.53, 3)
print(f"hidden discount: T = 9, J = 2: {discount_hidden(9, 2):.3f}; T = 67, J = 6: {discount_hidden(67, 6):.3f}")
if not CONTROLS:
    check("hidden commitment: Gamma = 0.983 at T = 9, J = 2", discount_hidden(9, 2), 0.983, 3)
    check("hidden commitment: Gamma = 0.993 at T = 67, J = 6", discount_hidden(67, 6), 0.993, 3)

if CONTROLS:
    print(f"controls: {len(failed)} of {count} checks fail")
    sys.exit(0 if len(failed) == count else 1)
sys.exit(1 if failed else 0)
