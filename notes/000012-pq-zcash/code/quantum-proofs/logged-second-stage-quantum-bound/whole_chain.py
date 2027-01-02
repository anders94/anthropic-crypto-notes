#!/usr/bin/env python3
# Theorem 2 of the logged proof-carrying data page for the second-stage forest:
# one run extracts a whole chain from the leaf to the top. The theorem puts
# nu = 2 + (d+1)(r alpha + 1) and multiplies T2 by d+2. Its err is eta + zeta +
# Hash(zeta) without the name term; the bound is
#   1.03 Lam^2 (eps_hat + 2 tau0) + (d+2)^2/2 err + (d+1) nu Clp(h_nm; 4T, T1).
# The block proof's reader error kappa' is added afterwards.
import sys
from math import ceil, log, log2, sqrt
from multiprocessing import Pool

import second_stage as S
import second_stage_opt as O

R, L, POS, SITES, BO = S.FOREST["r"], S.FOREST["l"], S.FOREST["pos"], S.FOREST["sites"], S.FOREST["bo"]
D, DELTA = S.D, S.DELTA
CASES = (("supply", 130.3, 7), ("theft", 125.4, 0))
CASE = dict((c[0], (c[1], c[2])) for c in CASES)
WIDTHS = ((480, 255), (576, 272), (576, 288), (600, 288))


def parts2(lq, le, b, w, wn, t0, C, z, d=D, sites=SITES, bo=BO):
    """Exact Theorem 2 bound at tau0, C and zeta = z, without the block proof's reader error."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (d + 1))) ** 2
    eh = 2.0 ** -le
    alpha = 1 + eh / t0
    nu = 2 + (d + 1) * (R * alpha + 1)
    tr = 2.0 ** bo * t0 / sites
    test = 1 + 3 / sqrt(min(2.0 ** b * t0, tr))
    search = sqrt(2 * C / tr) + 2 * C + 1
    T1 = 8 * (test + 3 * search)
    eta = 0.75 ** C + 2.0 / (2.0 ** 128 - 2)
    f = S.fill(L + 1, POS + 1, nu, z / 2)[0] + (R - 1) * S.fill(1, 1, nu, z / (2 * R))[0]
    J = ceil(log(4 * R * (POS + 1) / z) / log(1.25))
    sec = S.fill(L + 1, POS + 1, nu, z / 2)[1]
    factor = d + 2
    ext = factor * T1 * f * T
    first = ext + T1 * T
    second = T1 * sec * T
    T1a = T1 * T
    hd_err = ((J / 2) * (R + log2(L) + 1) * S.sponge(first, second) + 2 * 2.68 * (first + 1) ** 3) / 2.0 ** w
    err = eta + z + hd_err
    main = 1.03 * Lam2 * (eh + 2 * t0)
    etaterm = 0.5 * factor * factor * eta
    zterm = 0.5 * factor * factor * z
    hdterm = 0.5 * factor * factor * hd_err
    hn = (d + 1) * nu * S.two_stage(4 * T, T1a) / 2.0 ** wn
    return dict(
        total=main + etaterm + zterm + hdterm + hn, add=main + etaterm + zterm,
        main=main, etaterm=etaterm, zterm=zterm, hd=hdterm, hn=hn, err=err, hd_err=hd_err,
        nu=nu, alpha=alpha, J=J, T1=T1, f=f, sec=sec, t1=first, t2=second, ext=ext,
        first=first, second=second, eta=eta, factor=factor,
    )


def opt2(lq, le, b, w, wn, d=D, t0lo=-180.0, t0hi=-30.0, t0step=2.0,
         zlo=-80.0, zhi=0.0, zstep=1.0, cmax=200, sites=SITES, bo=BO):
    """Minimum over tau0, integer C >= 1 and zeta in (0, 1] of the exact Theorem 2 bound."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (d + 1))) ** 2
    eh = 2.0 ** -le
    factor = d + 2
    half = 0.5 * factor * factor
    phi = (sqrt(5) - 1) / 2
    best = (1e300, None)
    n0 = int(round((t0hi - t0lo) / t0step))
    nz = int(round((zhi - zlo) / zstep))
    for i in range(n0 + 1):
        t0 = 2.0 ** (t0lo + i * t0step)
        alpha = 1 + eh / t0
        nu = 2 + (d + 1) * (R * alpha + 1)
        tr = 2.0 ** bo * t0 / sites
        test = 1 + 3 / sqrt(min(2.0 ** b * t0, tr))
        nm = (d + 1) * nu
        for j in range(nz + 1):
            z = min(1.0, 2.0 ** (zlo + j * zstep))
            f = S.fill(L + 1, POS + 1, nu, z / 2)[0] + (R - 1) * S.fill(1, 1, nu, z / (2 * R))[0]
            J = ceil(log(4 * R * (POS + 1) / z) / log(1.25))
            sec = S.fill(L + 1, POS + 1, nu, z / 2)[1]
            dg = J * R / 2
            trm = J * (log2(L) + 1) / 2
            add0 = 1.03 * Lam2 * (eh + 2 * t0) + half * z

            def fc(C, add0=add0, test=test, tr=tr, nm=nm, f=f, sec=sec, dg=dg, trm=trm):
                if C < 1 or C > cmax:
                    return 1e300
                search = sqrt(2 * C / tr) + 2 * C + 1
                T1 = 8 * (test + 3 * search)
                eta = 0.75 ** C + 2.0 / (2.0 ** 128 - 2)
                first = T1 * (factor * f + 1) * T
                if first > 1e95:
                    return 1e300
                second = T1 * sec * T
                hd_err = ((dg + trm) * S.sponge(first, second) + 2 * 2.68 * (first + 1) ** 3) / 2.0 ** w
                hn = nm * S.two_stage(4 * T, T1 * T) / 2.0 ** wn
                return add0 + half * (eta + hd_err) + hn

            memo = {}

            def g(C):
                if C not in memo:
                    memo[C] = fc(C)
                return memo[C]

            a, bb = 1, cmax
            c = int(round(bb - phi * (bb - a)))
            dd = int(round(a + phi * (bb - a)))
            gc, gd = g(c), g(dd)
            while bb - a > 4:
                if gc < gd:
                    bb, dd, gd = dd, c, gc
                    c = int(round(bb - phi * (bb - a)))
                    if c == dd:
                        c -= 1
                    gc = g(c)
                else:
                    a, c, gc = c, dd, gd
                    dd = int(round(a + phi * (bb - a)))
                    if dd == c:
                        dd += 1
                    gd = g(dd)
            for C in range(max(1, a - 1), min(cmax, bb + 1) + 1):
                v = g(C)
                if v < best[0]:
                    best = (v, (t0, C, z))

    v, (t0, C, z) = best
    lt0, lz = log2(t0), log2(z)

    def fval(lt0_, C_, lz_):
        if C_ < 1 or C_ > 400 or lt0_ < -260 or lz_ > 0 or lz_ < -300:
            return 1e300
        try:
            return parts2(lq, le, b, w, wn, 2.0 ** lt0_, C_, 2.0 ** lz_, d, sites=sites, bo=bo)["total"]
        except OverflowError:
            return 1e300

    while True:
        v0 = v
        for step in (1.0, 0.5, 0.25, 0.125, 0.0625):
            go = True
            while go:
                go = False
                for which in ("t0", "z", "C"):
                    for s in ((step, -step) if which != "C" else (1, -1)):
                        if which == "t0":
                            lt0_, C_, lz_ = lt0 + s, C, lz
                        elif which == "z":
                            lt0_, C_, lz_ = lt0, C, min(0.0, lz + s)
                        else:
                            lt0_, C_, lz_ = lt0, C + s, lz
                        w_ = fval(lt0_, C_, lz_)
                        if w_ < v * (1 - 1e-12):
                            v, lt0, C, lz = w_, lt0_, C_, lz_
                            go = True
        bv = (v, lt0, C, lz)
        for dt in (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0):
            for dz in (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0):
                for dc in (-4, -2, -1, 0, 1, 2, 4):
                    if dt == 0 and dz == 0 and dc == 0:
                        continue
                    lt0_, C_, lz_ = lt0 + dt, C + dc, min(0.0, lz + dz)
                    w_ = fval(lt0_, C_, lz_)
                    if w_ < bv[0] * (1 - 1e-12):
                        bv = (w_, lt0_, C_, lz_)
        if bv[0] < v * (1 - 1e-12):
            v, lt0, C, lz = bv
        if not (v < v0 * (1 - 1e-12)):
            break
    return v, (2.0 ** lt0, C, 2.0 ** lz)


def stated2(lq, le, b, w, wn, d=D, delta=DELTA):
    """Exact Theorem 2 at the stated choices tau0 = delta/7 Lam^2, zeta = delta/(d+2)^2,
    (3/4)^C <= delta/(4 (d+2)^2), delta = 2^-3."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (d + 1))) ** 2
    t0 = delta / 7 / Lam2
    z = delta / (d + 2) ** 2
    C = ceil(log(4 * (d + 2) ** 2 / delta) / log(4 / 3))
    r = parts2(lq, le, b, w, wn, t0, C, z, d)
    return r["total"] + S.block(lq), r


def total_task2(a):
    name, lq, w, wn = a
    le, b = CASE[name]
    v, p = opt2(lq, le, b, w, wn)
    return (a, v + S.block(lq), p, S.block(lq))


def cross2(a):
    name, w, wn, target = a
    le, b = CASE[name]

    def f(lq):
        return opt2(lq, le, b, w, wn)[0] + S.block(lq)

    lo, hi = 10.0, 70.0
    while f(hi) < target and hi < 160:
        hi += 5
    for _ in range(14):
        mid = (lo + hi) / 2
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


def cross_stated2(a):
    name, w, wn, target = a
    le, b = CASE[name]

    def f(lq):
        return stated2(lq, le, b, w, wn)[0]

    lo, hi = 10.0, 70.0
    while f(hi) < target and hi < 160:
        hi += 5
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


def width_for2(a):
    name, lq, wn, target = a
    le, b = CASE[name]

    def f(w):
        return opt2(lq, le, b, w, wn)[0] + S.block(lq)

    lo, hi = 64.0, 1000.0
    if f(hi) > target:
        return (a, None)
    while f(lo) > target and lo > 8:
        lo -= 8
    for _ in range(14):
        mid = (lo + hi) / 2
        if f(mid) < target:
            hi = mid
        else:
            lo = mid
    return (a, (lo + hi) / 2)


def leaf_task(a):
    name, lq, w, wn = a
    le, b = CASE[name]
    return (a, O.opt(lq, le, b, w, wn)[0] + S.block(lq))


def waydown():
    """Theorem 2's remark for a tree: the way down must be part of each site.

    From a node the step down (n_j, c_{j-1}) is not a function of the item (z_1, c, R):
    the content R holds the child's record, so n_j = 1 for a merge child, but not its
    slot c_{j-1}, which can be any live slot of the child (up to 4); at the leaf the
    content holds the group record and the approval record, so n_1 in {1, 2} and c_0 = 1.
    Ways down from the top (level D): 4^(D-1) * 2.  A test site at the top is (z_i, c_j)
    with 4 slots times that many ways down; a read site is (z, c_j, n_j, c_{j-1}) with
    32 triples (c, n, c') times the ways down below the child.  The number of sites at a
    point grows by the ways down, so eps_hat grows by the same factor and the thresholds
    fall by it.  The merge types use the top's ways down (conservative; a lower node has
    fewer), the leaves have one way."""
    top = 4 ** (D - 1) * 2
    test = 4 * top
    read = 32 * (top // 4)
    types = ((S.TYPES["group"], 1), (S.TYPES["approval"], 1),
             (S.TYPES["merge4"], top), (S.TYPES["merge1"], top))
    eh = max(t["s"] * w * 2.0 ** -(t["b"][i] + t["err"][i])
             for t, w in types for i in range(len(t["err"])))
    tb = min(t["b"][i] - log2(t["s"] * w)
             for t, w in types for i in range(len(t["b"])))
    return dict(top=top, test=test, read=read, le=-log2(eh), b=tb, sites=read, bo=BO)


WD = waydown()


def wd_task(a):
    lq, w, wn = a
    v, p = opt2(lq, WD["le"], WD["b"], w, wn, sites=WD["sites"], bo=WD["bo"])
    return (a, v + S.block(lq), p, S.block(lq))


def wd_cross(a):
    w, wn, target = a

    def f(lq):
        return opt2(lq, WD["le"], WD["b"], w, wn, sites=WD["sites"], bo=WD["bo"])[0] + S.block(lq)

    lo, hi = 10.0, 70.0
    while f(hi) < target and hi < 160:
        hi += 5
    for _ in range(14):
        mid = (lo + hi) / 2
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


if __name__ == "__main__":
    pool = Pool(int(sys.argv[1]) if len(sys.argv) > 1 else None)

    print("stated choices for Theorem 2: tau0 = delta/7 Lam^2, zeta = delta/(d+2)^2,")
    print("(3/4)^C <= delta/(4 (d+2)^2), delta = 2^-3; additive slack is")
    print("(main + (d+2)^2/2 (eta + zeta) - 1.03 Lam^2 eps_hat) / delta, which is below 1:")
    for name, le, b in CASES:
        for lq in (60, 64):
            v, r = stated2(lq, le, b, 576, 272)
            T = 2.0 ** lq
            Lam2 = (2 * T + sqrt(R * (D + 1))) ** 2
            slack = (r["main"] + r["etaterm"] + r["zterm"] - 1.03 * Lam2 * 2.0 ** -le) / DELTA
            print(
                " %s q 2^%d 576/272: total %.6g, nu %.1f, alpha %.4f, additive slack %.4g delta;"
                " extractor 2^%.2f T, first stage 2^%.2f T, second 2^%.2f T"
                % (name, lq, v, r["nu"], r["alpha"], slack,
                   log2(r["ext"] / T), log2(r["first"] / T), log2(r["second"] / T))
            )

    print("\nstated whole-chain total (with kappa') at q = 2^60, 2^62, 2^64:")
    for name, le, b in CASES:
        for w, wn in WIDTHS:
            row = " ".join("%.4g" % stated2(lq, le, b, w, wn)[0] for lq in (60, 62, 64))
            print(" %s %d/%d: %s" % (name, w, wn, row))

    print("\nstated whole-chain 1/2 and 1 crossings:")
    tasks = [
        (name, w, wn, target)
        for name, le, b in CASES
        for w, wn in WIDTHS
        for target in (0.5, 1.0)
    ]
    stres = dict(pool.map(cross_stated2, tasks))
    for name, le, b in CASES:
        for w, wn in WIDTHS:
            print(
                " %s %d/%d: 1/2 at 2^%.2f, 1 at 2^%.2f"
                % (name, w, wn, stres[(name, w, wn, 0.5)], stres[(name, w, wn, 1.0)])
            )

    print("\noptimized whole-chain total (with kappa'):")
    tasks = [(name, lq, w, wn) for name, le, b in CASES for lq in (60, 62, 64) for w, wn in WIDTHS]
    res = {a: (v, p, blk) for a, v, p, blk in pool.map(total_task2, tasks)}
    for name, le, b in CASES:
        for w, wn in WIDTHS:
            row = " ".join("%.6g" % res[(name, lq, w, wn)][0] for lq in (60, 62, 64))
            print(" %s %d/%d: %s" % (name, w, wn, row))

    print("\noptimized breakdown at q = 2^60 (additive is main + (d+2)^2/2 (eta + zeta)):")
    for name, le, b in CASES:
        for w, wn in ((576, 272), (576, 288), (600, 288), (480, 255)):
            a = (name, 60, w, wn)
            v, p, blk = res[a]
            r = parts2(60, le, b, w, wn, p[0], p[1], p[2])
            T = 2.0 ** 60
            print(
                " %s %d/%d: total %.6g; tau0 2^%.2f, C %d, zeta 2^%.2f; nu %.1f, alpha %.4f, J %d;"
                " additive %.5g (main %.5g, zeta %.4g, eta %.4g), digests %.5g, names %.5g;"
                " extractor 2^%.2f T, first stage 2^%.2f T, second 2^%.2f T"
                % (
                    name, w, wn, v, log2(p[0]), p[1], log2(p[2]), r["nu"], r["alpha"], r["J"],
                    r["add"], r["main"], r["zterm"], r["etaterm"], r["hd"], r["hn"],
                    log2(r["ext"] / T), log2(r["first"] / T), log2(r["second"] / T),
                )
            )

    print("\noptimized whole-chain 1/2 and 1 crossings:")
    tasks = [
        (name, w, wn, target)
        for name, le, b in CASES
        for w, wn in WIDTHS
        for target in (0.5, 1.0)
    ]
    optres = dict(pool.map(cross2, tasks))
    for name, le, b in CASES:
        for w, wn in WIDTHS:
            print(
                " %s %d/%d: 1/2 at 2^%.2f, 1 at 2^%.2f"
                % (name, w, wn, optres[(name, w, wn, 0.5)], optres[(name, w, wn, 1.0)])
            )

    print("\ncomparison with the per-leaf optimized bound at q = 2^60 (with kappa'):")
    tasks = [(name, 60, w, wn) for name, le, b in CASES for w, wn in WIDTHS]
    leaf = dict(pool.map(leaf_task, tasks))
    for name, le, b in CASES:
        for w, wn in WIDTHS:
            lv = leaf[(name, 60, w, wn)]
            wv = res[(name, 60, w, wn)][0]
            print(
                " %s %d/%d: per-leaf %.6g, whole chain %.6g, ratio %.3g"
                % (name, w, wn, lv, wv, wv / lv)
            )

    print("\nwidths for an optimized whole-chain total of 0.20 at q = 2^60:")
    tasks = [(name, 60, wn, 0.20) for name, le, b in CASES for wn in (272, 288)]
    for (name, lq, wn, target), w in pool.map(width_for2, tasks):
        print(
            " %s q 2^%d, names %d: %s"
            % (name, lq, wn, "none" if w is None else "digests %.1f" % w)
        )

    print("\nmain terms at q = 2^60 and 2^64:")
    for name, le, b in CASES:
        print(
            " %s: q 2^60 %.5g, q 2^64 %.5g"
            % (name, S.forest(60, le, b)["main"], S.forest(64, le, b)["main"])
        )

    print("\nway down in the forest (the remark after Theorem 2: the way down is part of each site):")
    print(" ways down from the top 4^15 * 2 = 2^%.1f; test sites at the top 4 * 2^31 = 2^%.1f;"
          " read sites 32 * 2^29 = 2^%.1f" % (log2(WD["top"]), log2(WD["test"]), log2(WD["read"])))
    print(" eps hat 2^-%.1f (round 7 of the top four-slot merge, for both supply and theft);"
          " least test-site threshold 2^%g tau0; read-site threshold 2^%g tau0"
          % (WD["le"], WD["b"], WD["bo"] - log2(WD["sites"])))
    tasks = [(60, w, wn) for w, wn in WIDTHS]
    wres = {a: (v, p, blk) for a, v, p, blk in pool.map(wd_task, tasks)}
    for w, wn in WIDTHS:
        v, p, blk = wres[(60, w, wn)]
        r = parts2(60, WD["le"], WD["b"], w, wn, p[0], p[1], p[2], sites=WD["sites"], bo=WD["bo"])
        T = 2.0 ** 60
        print(
            " q 2^60 %d/%d: total %.6g; tau0 2^%.2f, C %d, zeta 2^%.2f; main %.5g, zeta %.4g, eta %.4g,"
            " digests %.4g, names %.4g; extractor 2^%.2f T, first stage 2^%.2f T, second 2^%.2f T"
            % (
                w, wn, v, log2(p[0]), p[1], log2(p[2]), r["main"], r["zterm"], r["etaterm"],
                r["hd"], r["hn"], log2(r["ext"] / T), log2(r["first"] / T), log2(r["second"] / T),
            )
        )
    print(" optimized way-down 1/2 crossings:")
    tasks = [(w, wn, 0.5) for w, wn in WIDTHS]
    wc = dict(pool.map(wd_cross, tasks))
    for w, wn in WIDTHS:
        print(" %d/%d: 1/2 at 2^%.2f" % (w, wn, wc[(w, wn, 0.5)]))
    pool.close()
    pool.join()
