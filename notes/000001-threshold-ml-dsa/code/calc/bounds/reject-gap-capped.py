"""Figures for proofs/lower-bounds/reject-gap.md: the sampler for the capped form, Theorem 12 (6).

Run: python3 reject-gap-capped.py
The rows are the best k and h_ref of row (d) and the uniform-challenge capped row of reject-gap-shaped.out. A piece's
covariance is that of one party's response, so the mean of h is T times the mean in the units of WIDTH. The proposal is
the flat form with beta = max of the capped Upsilon = 1 / (h_ref (1 + sqrt(1 + k))^2). The second step keeps y with
chance (D / D_max) exp(g^T (Upsilon - beta) g / 2), where D = det(I - Upsilon H)^(1/2) / det(I - beta H)^(1/2) and
D_max = max over allowed h of D = ((1 + s)^2 / ((1 + s)^2 - 1))^128, s = sqrt(1 + k). Its mean is the public
1 / D_max = (1 - beta h_ref)^128. The flat draw is kept at rate (1 - beta h_max)^128 with the public h_max = 2.6 times
the mean, as in reject-gap-filtered.py. The pair factor (1 - t) / (1 - beta h) peaks at h = h_ref, which the script
checks on the grid.
"""
import math

N, POLYS, WIDTH, RHO = 256, (5, 6), (124000.0, 24500.0), (6.3, 1.41)
TAU = 49
b0 = math.sqrt(TAU * N * sum(POLYS[m] * RHO[m] ** 2 / WIDTH[m] ** 2 for m in (0, 1)))
w = [RHO[m] ** 2 / WIDTH[m] ** 2 for m in (0, 1)]
total = POLYS[0] * w[0] + POLYS[1] * w[1]
w = [x / total for x in w]
mean_h = N * total                                              # mean of h at one root, in units of WIDTH^-2
H_MAX = 2.6                                                     # public bound on h over its mean, for the draw of a
CHECK = 12.0                                                    # key check of the capped row, over its mean


def gamma_pdf(x, k, s):
    if x <= 0:
        return 0.0
    return math.exp((k - 1) * math.log(x / s) - x / s - math.lgamma(k)) / s


def distribution_of_h(n=6000, top=CHECK):
    """Points and masses of h over its mean on a grid, by convolution, as in _gap_shaped.py."""
    step = top / n
    x = [(i + 0.5) * step for i in range(n)]
    p0 = [gamma_pdf(t, POLYS[0], w[0]) for t in x]
    p1 = [gamma_pdf(t, POLYS[1], w[1]) for t in x]
    p = [0.0] * n
    for i in range(n):
        if p0[i] == 0.0:
            continue
        for j in range(n - i):
            if p1[j] == 0.0:
                continue
            p[i + j] += p0[i] * p1[j] * step * step
    s = sum(p)
    return [t + step / 2 for t in x], [v / s for v in p]


XS, PS = distribution_of_h()
assert abs(sum(x * q for x, q in zip(XS, PS)) - 1) < 1e-9
print(f"b0 {b0:.6f}; h over its mean: mean {sum(x * q for x, q in zip(XS, PS)):.6f}, "
      f"deviation {math.sqrt(sum(x * x * q for x, q in zip(XS, PS)) - 1):.4f}")

# Row (d) at T = 3, 5, 7, 9, 13 and 17, and the uniform-challenge capped row at T = 17 (reject-gap-shaped.out).
ROWS = (("every", 3, 280, 0.831), ("every", 5, 219, 0.826), ("every", 7, 187, 0.823),
        ("every", 9, 166, 0.820), ("every", 13, 139, 0.816), ("every", 17, 122, 0.813),
        ("uniform", 17, 116, 0.899))

print(f"{'row':8}{'T':>3}{'k':>5}{'par':>7}{'beta':>9}{'alpha':>7}{'bh_ref':>8}{'rate':>7}"
      f"{'bh_max':>8}{'draw':>8}{'all':>8}{'bh12':>8}")
for name, t, k, par in ROWS:
    s = math.sqrt(1 + k)
    h_ref = par * t * mean_h                                   # level, in the covariance of the piece
    beta = 1.0 / (h_ref * (1 + s) ** 2)                        # max of the capped Upsilon
    alpha = math.sqrt(beta)
    bh = lambda x: x / (par * (1 + s) ** 2)                    # beta times h, x = h / mean
    shape = lambda x: (max(1.0, x / par) - 1) / (max(1.0, x / par) + k)
    assert alpha >= 1 and bh(CHECK) < 1
    # The pair factor f = (1 - t) / (1 - beta h) peaks at x = par (h = h_ref).
    f = lambda x: (1 - shape(x)) / (1 - bh(x))
    assert max(f(x) for x in XS) <= f(par) + 1e-12
    d_max = f(par) ** 128
    rate = 1.0 / d_max
    draw = (1 - bh(H_MAX)) ** 128
    theta = (1 + 3 * math.exp(-2 * math.pi ** 2 * beta)) ** 256 - 1
    assert theta < 2.0 ** -110
    print(f"{name:8}{t:>3}{k:>5}{par:>7.3f}{beta:>9.1f}{alpha:>7.2f}{bh(par):>8.5f}{rate:>7.3f}"
          f"{bh(H_MAX):>8.5f}{draw:>8.4f}{rate * draw:>8.4f}{bh(CHECK):>8.5f}")

print("rate is the public 1/D_max = (1 - beta h_ref)^128 of Theorem 12 (6); draw is the flat draw at h_max = 2.6 mean; "
      "all is their product. bh_ref, bh_max and bh12 are beta times h at h_ref, 2.6 mean and 12 mean.")
