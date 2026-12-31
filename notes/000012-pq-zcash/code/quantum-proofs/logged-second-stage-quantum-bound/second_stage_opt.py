#!/usr/bin/env python3
# Optimization of the free parameters of Theorem 1 for the second stage of the logged design.
# The exact Theorem 1 bound has zeta = zeta' at the optimum, since zeta appears only additively;
# the block proof's reader error is added after the optimization.
import sys
from math import ceil, log, log2, sqrt
from multiprocessing import Pool

import second_stage as S

F = S.FOREST
R, L, POS, SITES, BO = F["r"], F["l"], F["pos"], F["sites"], F["bo"]
D, DELTA = S.D, S.DELTA
CASES = (("supply", 130.3, 7), ("theft", 125.4, 0))
CASE = dict((c[0], (c[1], c[2])) for c in CASES)
WIDTHS = ((480, 255), (576, 272), (576, 288), (600, 288))


def parts(lq, le, b, w, wn, t0, C, zp):
    """Exact Theorem 1 bound at tau0, C and zeta = zeta' = zp, without the block proof's reader error."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (D + 1))) ** 2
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
    dg = (D + 1) * J * R / 2
    trm = (D + 1) * J * (log2(L) + 1) / 2
    nm = (D + 1) * nu
    hd = ((dg + trm) * S.sponge(t1, t2) + 2 * (D + 1) * 2.68 * (t1 + 1) ** 3) / 2.0 ** w
    hn = nm * S.two_stage(4 * T, T1a) / 2.0 ** wn
    add = 1.03 * Lam2 * (eh + 2 * t0) + (D + 1) * zp + D * eta
    return dict(
        total=add + hd + hn, add=add, hd=hd, hn=hn, nu=nu, J=J, T1=T1,
        f=f, sec=sec, t1=t1, t2=t2, ext=T1 * f * T, first=T1 * (f + 1) * T, second=T1 * sec * T,
        eta=eta,
    )


def opt(lq, le, b, w, wn, t0lo=-180.0, t0hi=-30.0, t0step=2.0,
        zplo=-60.0, zphi=0.0, zpstep=1.0, cmax=200):
    """Minimum over tau0, integer C >= 1 and zeta' in (0, 1] of the exact bound without the block error."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (D + 1))) ** 2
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
        nm = (D + 1) * nu
        for j in range(nz + 1):
            zp = min(1.0, 2.0 ** (zplo + j * zpstep))
            f = S.fill(L + 1, POS + 1, nu, zp / 2)[0] + (R - 1) * S.fill(1, 1, nu, zp / (2 * R))[0]
            J = ceil(log(4 * R * (POS + 1) / zp) / log(1.25))
            sec = S.fill(L + 1, POS + 1, nu, zp / 2)[1]
            dg = (D + 1) * J * R / 2
            trm = (D + 1) * J * (log2(L) + 1) / 2
            add0 = 1.03 * Lam2 * (eh + 2 * t0) + (D + 1) * zp

            def fc(C, add0=add0, test=test, tr=tr, nm=nm, f=f, sec=sec, dg=dg, trm=trm):
                if C < 1 or C > cmax:
                    return 1e300
                search = sqrt(2 * C / tr) + 2 * C + 1
                T1 = 8 * (test + 3 * search)
                eta = 0.75 ** C + 2.0 / (2.0 ** 128 - 2)
                t1, t2 = T1 * (f + 1) * T, T1 * sec * T
                hd = ((dg + trm) * S.sponge(t1, t2) + 2 * (D + 1) * 2.68 * (t1 + 1) ** 3) / 2.0 ** w
                hn = nm * S.two_stage(4 * T, T1 * T) / 2.0 ** wn
                return add0 + D * eta + hd + hn

            memo = {}

            def g(C):
                if C not in memo:
                    memo[C] = fc(C)
                return memo[C]

            a, bb = 1, cmax
            c = int(round(bb - phi * (bb - a)))
            d = int(round(a + phi * (bb - a)))
            gc, gd = g(c), g(d)
            while bb - a > 4:
                if gc < gd:
                    bb, d, gd = d, c, gc
                    c = int(round(bb - phi * (bb - a)))
                    if c == d:
                        c -= 1
                    gc = g(c)
                else:
                    a, c, gc = c, d, gd
                    d = int(round(a + phi * (bb - a)))
                    if d == c:
                        d += 1
                    gd = g(d)
            for C in range(max(1, a - 1), min(cmax, bb + 1) + 1):
                v = g(C)
                if v < best[0]:
                    best = (v, (t0, C, zp))

    v, (t0, C, zp) = best
    lt0, lzp = log2(t0), log2(zp)

    def fval(lt0_, C_, lzp_):
        if C_ < 1 or C_ > 400 or lt0_ < -260 or lzp_ > 0:
            return 1e300
        return parts(lq, le, b, w, wn, 2.0 ** lt0_, C_, 2.0 ** lzp_)["total"]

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


def exact_stated(lq, le, b, w, wn, delta=DELTA):
    """Exact Theorem 1 at the stated choices tau0 = delta/7 Lam^2, zeta = delta/3, zeta' = delta/(3d)."""
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (D + 1))) ** 2
    eh = 2.0 ** -le
    t0 = delta / 7 / Lam2
    C = ceil(log(30 * D / delta) / log(4 / 3))
    zp = delta / 3 / D
    r = parts(lq, le, b, w, wn, t0, C, zp)
    return r["total"] + (delta / 3 - zp) + S.block(lq)


def total_opt(a):
    name, lq, w, wn = a
    le, b = CASE[name]
    v, p = opt(lq, le, b, w, wn)
    return (a, v + S.block(lq), p, S.block(lq))


def cross_opt(a):
    name, w, wn, target = a
    le, b = CASE[name]

    def f(lq):
        return opt(lq, le, b, w, wn)[0] + S.block(lq)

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


def cross_stated(a):
    name, w, wn, target = a
    le, b = CASE[name]
    f = lambda lq: S.leaf_total(lq, le, b, w, wn)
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


def wb_val(a):
    name, lq, w, wn, N = a
    le, b = CASE[name]
    v = opt(lq, le, b, w, wn)[0]
    return (a, N * v + S.block(lq))


def wb_main(a):
    name, lq, N, with_delta = a
    le, b = CASE[name]
    T = 2.0 ** lq
    Lam2 = (2 * T + sqrt(R * (D + 1))) ** 2
    v = N * 1.03 * Lam2 * 2.0 ** -le + S.block(lq)
    if with_delta:
        v += DELTA
    return (a, v)


def cross_wb(a):
    name, w, wn, N, conv = a
    le, b = CASE[name]

    def f(lq):
        if conv == "stated":
            return S.whole(lq, le, b, N, w, wn)
        return N * opt(lq, le, b, w, wn)[0] + S.block(lq)

    lo, hi = 15.0, 70.0
    while f(hi) < 0.5 and hi < 160:
        hi += 5
    for _ in range(16):
        mid = (lo + hi) / 2
        if f(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


def cross_wb_main(a):
    name, N, with_delta = a
    le, b = CASE[name]

    def f(lq):
        T = 2.0 ** lq
        Lam2 = (2 * T + sqrt(R * (D + 1))) ** 2
        return N * 1.03 * Lam2 * 2.0 ** -le + S.block(lq) + (DELTA if with_delta else 0)

    lo, hi = 15.0, 90.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


def cross_wl(a):
    name, w, wn, Nstar, conv = a
    le, b = CASE[name]

    def f(lq):
        # T bounds the main line together with one decoding; each item takes at least
        # one step to decode, so the list of views holds at most T items; the cap is N*.
        N = min(Nstar, 2.0 ** lq)
        if conv == "stated":
            return S.whole(lq, le, b, N, w, wn) + (N - 1) * S.block(lq)
        return N * (opt(lq, le, b, w, wn)[0] + S.block(lq))

    lo, hi = 10.0, 70.0
    while f(hi) < 0.5 and hi < 160:
        hi += 10
    for _ in range(16):
        mid = (lo + hi) / 2
        if f(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


def cross_wl_main(a):
    name, Nstar, with_kappa, with_delta = a
    le, b = CASE[name]

    def f(lq):
        T = 2.0 ** lq
        N = min(Nstar, T)
        Lam2 = (2 * T + sqrt(R * (D + 1))) ** 2
        v = N * 1.03 * Lam2 * 2.0 ** -le + (N * S.block(lq) if with_kappa else S.block(lq))
        return v + (DELTA if with_delta else 0)

    lo, hi = 10.0, 70.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    return (a, (lo + hi) / 2)


def width_for(a):
    name, lq, wn, target = a
    le, b = CASE[name]

    def f(w):
        return opt(lq, le, b, w, wn)[0] + S.block(lq)

    lo, hi = 64.0, 1000.0
    if f(hi) > target:
        return (a, None)
    while f(lo) > target and lo > 8:
        lo -= 8
    for _ in range(18):
        mid = (lo + hi) / 2
        if f(mid) < target:
            hi = mid
        else:
            lo = mid
    return (a, (lo + hi) / 2)


if __name__ == "__main__":
    pool = Pool(int(sys.argv[1]) if len(sys.argv) > 1 else None)

    print("exact Theorem 1 bound at the stated choices, against second_stage.leaf_total, q = 2^60:")
    for name, le, b in CASES:
        for w, wn in ((576, 272), (480, 255)):
            sl = S.leaf_total(60, le, b, w, wn)
            es = exact_stated(60, le, b, w, wn)
            print(
                " %s %d/%d: leaf_total %.8g, exact %.8g, leaf_total minus exact %.5g"
                % (name, w, wn, sl, es, sl - es)
            )

    print("\noptimized per-leaf bound (with the block proof's reader error kappa'):")
    tasks = [(name, lq, w, wn) for name, le, b in CASES for lq in (60, 62, 64) for w, wn in WIDTHS]
    for (name, lq, w, wn), v, p, blk in pool.map(total_opt, tasks):
        le, b = CASE[name]
        r = parts(lq, le, b, w, wn, p[0], p[1], p[2])
        st = S.leaf_total(lq, le, b, w, wn)
        print(
            " %s q 2^%d %d/%d: total %.6g (stated %.6g); tau0 2^%.2f, C %d, zeta' 2^%.2f; "
            "additive %.5g, digests %.5g, names %.5g; stages 2^%.1f, 2^%.1f"
            % (
                name, lq, w, wn, v, st, log2(p[0]), p[1], log2(p[2]),
                r["add"], r["hd"], r["hn"], log2(r["t1"]), log2(r["t2"]),
            )
        )

    print("\noptimized per-leaf 1/2 and 1 crossings:")
    tasks = [
        (name, w, wn, target)
        for name, le, b in CASES
        for w, wn in WIDTHS + ((576, 320),)
        for target in (0.5, 1.0)
    ]
    optres = dict(((a, q) for a, q in pool.map(cross_opt, tasks)))
    stres = dict(((a, q) for a, q in pool.map(cross_stated, tasks)))
    for a in tasks:
        name, w, wn, target = a
        print(
            " %s %d/%d target %g: optimized 2^%.2f, stated 2^%.2f"
            % (name, w, wn, target, optres[a], stres[a])
        )

    print("\nmain terms at q = 2^60 and 2^64:")
    for name, le, b in CASES:
        print(
            " %s: q 2^60 %.5g, q 2^64 %.5g"
            % (name, S.forest(60, le, b)["main"], S.forest(64, le, b)["main"])
        )

    print("\nwidths for an optimized per-leaf total of 0.20:")
    tasks = [(name, lq, wn, 0.20) for name, le, b in CASES for lq in (60, 64) for wn in (272, 288, 320)]
    for (name, lq, wn, target), w in pool.map(width_for, tasks):
        print(
            " %s q 2^%d, names %d: %s"
            % (name, lq, wn, "none" if w is None else "digests %.1f" % w)
        )

    print("\nwhole block, N = 2^18 leaves (optimized, no extra delta; N times E_opt plus kappa'):")
    tasks = [(name, lq, w, wn, 2.0 ** 18) for name, le, b in CASES for lq in (50, 55, 60) for w, wn in ((576, 272), (480, 255))]
    vals = dict(((a, v) for a, v in pool.map(wb_val, tasks)))
    tasks_main = [(name, lq, 2.0 ** 18, False) for name, le, b in CASES for lq in (50, 55, 60)]
    vals_main = dict(((a, v) for a, v in pool.map(wb_main, tasks_main)))
    for name, le, b in CASES:
        for lq in (50, 55, 60):
            print(
                " %s q 2^%d: main only %.4g, 576/272 %.4g, 480/255 %.4g"
                % (
                    name, lq,
                    vals_main[(name, lq, 2.0 ** 18, False)],
                    vals[(name, lq, 576, 272, 2.0 ** 18)],
                    vals[(name, lq, 480, 255, 2.0 ** 18)],
                )
            )

    print("\nwhole block 1/2 crossings:")
    tasks = [
        (name, w, wn, N, conv)
        for name, le, b in CASES
        for w, wn in ((576, 272), (480, 255))
        for N in (2.0 ** 18, 2.0 ** 14)
        for conv in ("opt", "stated")
    ]
    wbres = dict(((a, q) for a, q in pool.map(cross_wb, tasks)))
    for name, le, b in CASES:
        for w, wn in ((576, 272), (480, 255)):
            for N in (2.0 ** 18, 2.0 ** 14):
                print(
                    " %s %d/%d N 2^%d: optimized 2^%.2f, stated 2^%.2f"
                    % (
                        name, w, wn, int(round(log2(N))),
                        wbres[(name, w, wn, N, "opt")], wbres[(name, w, wn, N, "stated")],
                    )
                )
    tasks = [(name, N, wd) for name, le, b in CASES for N in (2.0 ** 18, 2.0 ** 14) for wd in (True, False)]
    wbmain = dict(((a, q) for a, q in pool.map(cross_wb_main, tasks)))
    for name, le, b in CASES:
        for N in (2.0 ** 18, 2.0 ** 14):
            print(
                " %s main only N 2^%d: optimized (no delta) 2^%.2f, stated (with delta) 2^%.2f"
                % (
                    name, int(round(log2(N))),
                    wbmain[(name, N, False)], wbmain[(name, N, True)],
                )
            )

    print("\nwhole ledger, min(N*, T) views (N* = 2^46; T bounds the items in the output; optimized, no extra delta; N times (E_opt plus kappa')):")
    print(" 1/2 crossings:")
    tasks = [(name, 576, 272, 2.0 ** 46, conv) for name, le, b in CASES for conv in ("opt", "stated")]
    wlres = dict(((a, q) for a, q in pool.map(cross_wl, tasks)))
    for name, le, b in CASES:
        print(
            " %s 576/272: optimized 2^%.2f, stated 2^%.2f"
            % (name, wlres[(name, 576, 272, 2.0 ** 46, "opt")], wlres[(name, 576, 272, 2.0 ** 46, "stated")])
        )
    tasks = [
        (name, 2.0 ** 46, wk, wd)
        for name, le, b in CASES
        for wk in (False, True)
        for wd in (True, False)
    ]
    wlmain = dict(((a, q) for a, q in pool.map(cross_wl_main, tasks)))
    for name, le, b in CASES:
        for wk in (False, True):
            label = "with kappa' per view" if wk else "main only"
            print(
                " %s %s: optimized (no delta) 2^%.2f, stated (with delta) 2^%.2f"
                % (name, label, wlmain[(name, 2.0 ** 46, wk, False)], wlmain[(name, 2.0 ** 46, wk, True)])
            )

    print("\nwhole ledger breakdown at the optimized 576/272 1/2 crossings:")
    for name, le, b in CASES:
        lq = wlres[(name, 576, 272, 2.0 ** 46, "opt")]
        v, p = opt(lq, le, b, 576, 272)
        r = parts(lq, le, b, 576, 272, p[0], p[1], p[2])
        T = 2.0 ** lq
        N = min(2.0 ** 46, T)
        main = 1.03 * (2 * T + sqrt(R * (D + 1))) ** 2 * 2.0 ** -le
        blk = S.block(lq)
        print(
            " %s q 2^%.2f: tau0 2^%.2f, C %d, zeta' 2^%.2f; extractor 2^%.2f T, first stage 2^%.2f T, "
            "second stage 2^%.2f T"
            % (
                name, lq, log2(p[0]), p[1], log2(p[2]),
                log2(r["ext"] / T), log2(r["first"] / T), log2(r["second"] / T),
            )
        )
        print(
            "  per view: additive %.5g (main %.5g), digests %.5g, names %.5g; "
            "N times: additive %.5g, digests %.5g, names %.5g, block %.5g, total %.5g"
            % (
                r["add"], main, r["hd"], r["hn"],
                N * r["add"], N * r["hd"], N * r["hn"], N * blk, N * (v + blk),
            )
        )

    print("\nwhole ledger 576/272 at the optimized main-only 1/2 crossings:")
    for name, le, b in CASES:
        lq = wlmain[(name, 2.0 ** 46, False, False)]
        v, p = opt(lq, le, b, 576, 272)
        r = parts(lq, le, b, 576, 272, p[0], p[1], p[2])
        T = 2.0 ** lq
        N = min(2.0 ** 46, T)
        main = 1.03 * (2 * T + sqrt(R * (D + 1))) ** 2 * 2.0 ** -le
        blk = S.block(lq)
        print(
            " %s q 2^%.2f: tau0 2^%.2f, C %d, zeta' 2^%.2f; per view additive %.5g (main %.5g), "
            "digests %.5g, names %.5g; N times: main %.5g, additive %.5g, digests %.5g, block %.5g, total %.5g"
            % (
                name, lq, log2(p[0]), p[1], log2(p[2]),
                r["add"], main, r["hd"], r["hn"],
                N * main, N * r["add"], N * r["hd"], N * blk, N * (v + blk),
            )
        )
    pool.close()
    pool.join()
