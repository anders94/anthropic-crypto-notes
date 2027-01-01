#!/usr/bin/env python3
# Depth study for the second-stage per-leaf bound: Theorem 1 of the logged
# proof-carrying data page with the forest of second_stage.py, depth d varied.
# The design allows at most 15 ancestors (depth 16); d = 1..16 shows the cost of
# depth, and d = 64 and 1024 show how nearly depth-free the bound is.
import sys
from math import ceil, log, log2, sqrt
from multiprocessing import Pool

import second_stage as S
import second_stage_opt as O

R, L, POS, SITES, BO = S.FOREST["r"], S.FOREST["l"], S.FOREST["pos"], S.FOREST["sites"], S.FOREST["bo"]
DELTA = S.DELTA
CASES = (("supply", 130.3, 7), ("theft", 125.4, 0))
WIDTHS = ((576, 272), (576, 288), (480, 255))


def parts_d(lq, le, b, w, wn, t0, C, zp, d):
    """second_stage_opt.parts with the depth d in place of D."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (d + 1))) ** 2
    eh = 2.0 ** -le
    nu = 3 + R * (1 + eh / t0)
    tr = 2.0 ** BO * t0 / SITES
    test = 1 + 3 / sqrt(min(2.0 ** b * t0, tr))
    search = sqrt(2 * C / tr) + 2 * C + 1
    T1 = 8 * (test + 3 * search)
    eta = 0.75 ** C + 2.0 / (2.0 ** 128 - 2)
    f = S.fill(L + 1, POS + 1, nu, zp / 2)[0] + (R - 1) * S.fill(1, 1, nu, zp / (2 * R))[0]
    J = ceil(log(4 * R * (POS + 1) / zp) / log(1.25))
    sec = S.fill(L + 1, POS + 1, nu, zp / 2)[1]
    t1, t2, T1a = T1 * (f + 1) * T, T1 * sec * T, T1 * T
    dg = (d + 1) * J * R / 2
    trm = (d + 1) * J * (log2(L) + 1) / 2
    nm = (d + 1) * nu
    hd = ((dg + trm) * S.sponge(t1, t2) + 2 * (d + 1) * 2.68 * (t1 + 1) ** 3) / 2.0 ** w
    hn = nm * S.two_stage(4 * T, T1a) / 2.0 ** wn
    add = 1.03 * Lam2 * (eh + 2 * t0) + (d + 1) * zp + d * eta
    return dict(total=add + hd + hn, add=add, hd=hd, hn=hn, nu=nu, J=J, T1=T1,
                f=f, sec=sec, t1=t1, t2=t2, main=1.03 * Lam2 * eh)


def opt_d(lq, le, b, w, wn, d, t0lo=-180.0, t0hi=-30.0, t0step=2.0,
          zplo=-60.0, zphi=0.0, zpstep=1.0, cmax=200):
    """second_stage_opt.opt with the depth d in place of D."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (d + 1))) ** 2
    eh = 2.0 ** -le
    phi = (sqrt(5) - 1) / 2
    best = (1e300, None)
    n0 = int(round((t0hi - t0lo) / t0step))
    nz = int(round((zphi - zplo) / zpstep))
    for i in range(n0 + 1):
        t0 = 2.0 ** (t0lo + i * t0step)
        nu = 3 + R * (1 + eh / t0)
        tr = 2.0 ** BO * t0 / SITES
        test = 1 + 3 / sqrt(min(2.0 ** b * t0, tr))
        nm = (d + 1) * nu
        for j in range(nz + 1):
            zp = min(1.0, 2.0 ** (zplo + j * zpstep))
            f = S.fill(L + 1, POS + 1, nu, zp / 2)[0] + (R - 1) * S.fill(1, 1, nu, zp / (2 * R))[0]
            J = ceil(log(4 * R * (POS + 1) / zp) / log(1.25))
            sec = S.fill(L + 1, POS + 1, nu, zp / 2)[1]
            dg = (d + 1) * J * R / 2
            trm = (d + 1) * J * (log2(L) + 1) / 2
            add0 = 1.03 * Lam2 * (eh + 2 * t0) + (d + 1) * zp

            def fc(C, add0=add0, test=test, tr=tr, nm=nm, f=f, sec=sec, dg=dg, trm=trm):
                if C < 1 or C > cmax:
                    return 1e300
                search = sqrt(2 * C / tr) + 2 * C + 1
                T1 = 8 * (test + 3 * search)
                eta = 0.75 ** C + 2.0 / (2.0 ** 128 - 2)
                t1, t2 = T1 * (f + 1) * T, T1 * sec * T
                hd = ((dg + trm) * S.sponge(t1, t2) + 2 * (d + 1) * 2.68 * (t1 + 1) ** 3) / 2.0 ** w
                hn = nm * S.two_stage(4 * T, T1 * T) / 2.0 ** wn
                return add0 + d * eta + hd + hn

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
                    best = (v, (t0, C, zp))
    v, (t0, C, zp) = best
    lt0, lzp = log2(t0), log2(zp)

    def fval(lt0_, C_, lzp_):
        if C_ < 1 or C_ > 400 or lt0_ < -260 or lzp_ > 0:
            return 1e300
        return parts_d(lq, le, b, w, wn, 2.0 ** lt0_, C_, 2.0 ** lzp_, d)["total"]

    while True:
        v0 = v
        for step in (1.0, 0.5, 0.25, 0.125, 0.0625):
            go = True
            while go:
                go = False
                for which in ("t0", "zp", "C"):
                    for s in ((step, -step) if which != "C" else (1, -1)):
                        if which == "t0":
                            lt0_, C_, lzp_ = lt0 + s, C, lzp
                        elif which == "zp":
                            lt0_, C_, lzp_ = lt0, C, min(0.0, lzp + s)
                        else:
                            lt0_, C_, lzp_ = lt0, C + s, lzp
                        w_ = fval(lt0_, C_, lzp_)
                        if w_ < v * (1 - 1e-12):
                            v, lt0, C, lzp = w_, lt0_, C_, lzp_
                            go = True
        bv = (v, lt0, C, lzp)
        for dt in (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0):
            for dz in (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0):
                for dc in (-4, -2, -1, 0, 1, 2, 4):
                    if dt == 0 and dz == 0 and dc == 0:
                        continue
                    lt0_, C_, lzp_ = lt0 + dt, C + dc, min(0.0, lzp + dz)
                    w_ = fval(lt0_, C_, lzp_)
                    if w_ < bv[0] * (1 - 1e-12):
                        bv = (w_, lt0_, C_, lzp_)
        if bv[0] < v * (1 - 1e-12):
            v, lt0, C, lzp = bv
        if not (v < v0 * (1 - 1e-12)):
            break
    return v, (2.0 ** lt0, C, 2.0 ** lzp)


def stated_d(lq, le, b, w, wn, d, delta=DELTA):
    """second_stage_opt.exact_stated with the depth d in place of D."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (d + 1))) ** 2
    t0 = delta / 7 / Lam2
    C = ceil(log(30 * d / delta) / log(4 / 3))
    zp = delta / 3 / d
    r = parts_d(lq, le, b, w, wn, t0, C, zp, d)
    return r["total"] + (delta / 3 - zp) + S.block(lq), r


def total_task(a):
    name, le, b, w, wn, d = a
    v, p = opt_d(60, le, b, w, wn, d)
    return (a, v + S.block(60), p)


def cross_d(a):
    name, le, b, w, wn, d, target = a

    def f(lq):
        return opt_d(lq, le, b, w, wn, d)[0] + S.block(lq)

    lo, hi = 10.0, 70.0
    while f(hi) < target and hi < 160:
        hi += 5
    for _ in range(16):
        mid = (lo + hi) / 2
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


if __name__ == "__main__":
    # Validate the depth-parameterized functions at d = 16 against second_stage_opt.
    vd, _ = opt_d(60, 130.3, 7, 576, 272, 16)
    vo, _ = O.opt(60, 130.3, 7, 576, 272)
    sd, _ = stated_d(60, 130.3, 7, 576, 272, 16)
    so = O.exact_stated(60, 130.3, 7, 576, 272)
    assert abs(vd - vo) <= 1e-9 * vo, (vd, vo)
    assert abs(sd - so) <= 1e-9 * so, (sd, so)
    print("validated at d = 16 against second_stage_opt: opt %.8g vs %.8g, stated %.8g vs %.8g"
          % (vd, vo, sd, so))

    pool = Pool(int(sys.argv[1]) if len(sys.argv) > 1 else None)
    DS = (1, 2, 4, 8, 12, 16, 64, 1024)

    print("\nstated choices (tau0 = delta/7 Lam^2, zeta = delta/3, zeta' = delta/(3d)), q = 2^60,")
    print("per-leaf total with kappa'; main term is 0.003268 (supply) and 0.09757 (theft) at every d:")
    for name, le, b in CASES:
        for w, wn in ((576, 272), (480, 255)):
            row = " ".join("%.4g" % stated_d(60, le, b, w, wn, d)[0] for d in DS)
            print(" %s %d/%d: %s" % (name, w, wn, row))
    print(" columns: d = " + ", ".join(str(d) for d in DS))

    print("\nstated choices, terms at d = 1 and d = 16 (576/272), and nu:")
    for name, le, b in CASES:
        _, r1 = stated_d(60, le, b, 576, 272, 1)
        _, r16 = stated_d(60, le, b, 576, 272, 16)
        print(" %s: names %.4g at d 1, %.4g at d 16; digests %.4g, %.4g; additive %.4g, %.4g; nu %.2f, %.2f"
              % (name, r1["hn"], r16["hn"], r1["hd"], r16["hd"], r1["add"], r16["add"],
                 r1["nu"], r16["nu"]))

    print("\noptimized per-leaf total (with kappa') at q = 2^60, d = " + ", ".join(str(d) for d in DS) + ":")
    tasks = [(name, le, b, w, wn, d) for name, le, b in CASES for w, wn in WIDTHS for d in DS]
    res = {a: (v, p) for a, v, p in pool.map(total_task, tasks)}
    for name, le, b in CASES:
        for w, wn in WIDTHS:
            row = " ".join("%.4g" % res[(name, le, b, w, wn, d)][0] for d in DS)
            print(" %s %d/%d: %s" % (name, w, wn, row))

    print("\noptimized breakdown at q = 2^60, 576/272, d = 1, 8, 16:")
    for name, le, b in CASES:
        for d in (1, 8, 16):
            a = (name, le, b, 576, 272, d)
            v, p = res[a]
            r = parts_d(60, le, b, 576, 272, p[0], p[1], p[2], d)
            T = 2.0 ** 60
            print(" %s d %2d: total %.4g; additive %.4g, digests %.4g, names %.4g; C %d, zeta' 2^%.2f;"
                  " extractor 2^%.2f T, first stage 2^%.2f T, second 2^%.2f T"
                  % (name, d, v, r["add"], r["hd"], r["hn"], p[1], log2(p[2]),
                     log2(r["T1"] * r["f"]), log2(r["t1"] / T), log2(r["t2"] / T)))

    print("\noptimized 1/2 crossing in q, d = " + ", ".join(str(d) for d in (1, 2, 4, 8, 12, 16, 64)) + ":")
    DC = (1, 2, 4, 8, 12, 16, 64)
    tasks = [(name, le, b, w, wn, d, 0.5) for name, le, b in CASES for w, wn in WIDTHS for d in DC]
    cr = dict(pool.map(cross_d, tasks))
    for name, le, b in CASES:
        for w, wn in WIDTHS:
            row = " ".join("2^%.2f" % cr[(name, le, b, w, wn, d, 0.5)] for d in DC)
            print(" %s %d/%d: %s" % (name, w, wn, row))

    print("\neffect of a tighter depth cap (optimized total at q = 2^60; 1/2 crossing in q):")
    for name, le, b in CASES:
        for w, wn in ((576, 272), (576, 288)):
            t16 = res[(name, le, b, w, wn, 16)][0]
            t8 = res[(name, le, b, w, wn, 8)][0]
            t4 = res[(name, le, b, w, wn, 4)][0]
            t1 = res[(name, le, b, w, wn, 1)][0]
            c16 = cr[(name, le, b, w, wn, 16, 0.5)]
            c8 = cr[(name, le, b, w, wn, 8, 0.5)]
            c4 = cr[(name, le, b, w, wn, 4, 0.5)]
            c1 = cr[(name, le, b, w, wn, 1, 0.5)]
            print(" %s %d/%d: total %.4g (d 8), %.4g (d 4), %.4g (d 1), against %.4g (d 16);"
                  " crossing 2^%.2f, 2^%.2f, 2^%.2f against 2^%.2f"
                  % (name, w, wn, t8, t4, t1, t16, c8, c4, c1, c16))

    print("\nmain term at q = 2^60 and its relative change from d = 1 to d = 16:")
    T = 2.0 ** 60
    for name, le, b in CASES:
        m1 = 1.03 * (2 * T + sqrt(R * 2)) ** 2 * 2.0 ** -le
        s1, s16 = sqrt(R * 2), sqrt(R * 17)
        rel = (s16 - s1) * (4 * T + s16 + s1) / (2 * T + s1) ** 2
        print(" %s: %.6g, relative change d 1 to d 16 = %.3g (2^%.1f)" % (name, m1, rel, log2(rel)))
    pool.close()
    pool.join()
