#!/usr/bin/env python3
# Grinding the approval proof's three rounds in the second-stage bound.
# The approval proof's round errors and grinding bits are those of the S10 table (second_stage.TYPES).
# With g = (g1, g2, g3) bits in its three rounds, eps_hat and b come from eps_hat() and tb() over the
# block's types. The four-slot merge proof's round 7 caps eps_hat at 2^-130.3 and its round 6 caps b at 7.
# The expected grinding cost is 2^g1 + 2^g2 + 2^g3 oracle calls per approval proof; the time uses the
# 25.9 ns a call of the grinding benchmark (systems/logged-ledger-theorems-stages/grinding/grind.out).
import sys
from math import log2
from multiprocessing import Pool

import second_stage as S
import second_stage_opt as O

CALL_NS = 25.9

SCENARIOS = (
    ("supply, no approval", None),
    ("theft, no grinding", (0, 0, 0)),
    ("round 1 only, 7 bits", (7, 0, 0)),
    ("round 3 only, 7 bits", (0, 0, 7)),
    ("rounds 1 and 2, 7 bits", (7, 7, 0)),
    ("rounds 2 and 3, 5 bits", (0, 5, 5)),
    ("rounds 2 and 3, 7 bits", (0, 7, 7)),
    ("all three, 4 bits", (4, 4, 4)),
    ("all three, 5 bits", (5, 5, 5)),
    ("all three, 6 bits", (6, 6, 6)),
    ("all three, 7 bits", (7, 7, 7)),
    ("all three, 8 bits", (8, 8, 8)),
)


def types(g):
    t = [S.TYPES["group"], S.TYPES["merge4"], S.TYPES["merge1"]]
    if g is not None:
        t.append(dict(S.TYPES["approval"], b=g))
    return t


def params(g):
    t = types(g)
    return -log2(S.eps_hat(t)), S.tb(t)


PARAMS = dict((name, params(g)) for name, g in SCENARIOS)


def total(a):
    name, lq, w, wn = a
    le, b = PARAMS[name]
    v, p = O.opt(lq, le, b, w, wn)
    return (a, v + S.block(lq), p)


def cross(a):
    name, w, wn, target = a
    le, b = PARAMS[name]

    def f(lq):
        return O.opt(lq, le, b, w, wn)[0] + S.block(lq)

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


def time_str(ns):
    return "%.3g us" % (ns / 1000.0) if ns >= 1000 else "%.3g ns" % ns


if __name__ == "__main__":
    pool = Pool(int(sys.argv[1]) if len(sys.argv) > 1 else None)

    print("approval proof grinding: S10 round errors 2^-133.2, 2^-125.4, 2^-125.8 and no grinding in the design")
    print("the four-slot merge proof caps eps_hat at 2^-130.3 (round 7) and b at 7 (round 6)")
    print("eps_hat and b from eps_hat() and tb() over the block's types; cost 2^g1 + 2^g2 + 2^g3 oracle calls")
    print("per approval proof, at the benchmark's 25.9 ns a call (grinding/grind.out)")
    print("\nscenario                     g        eps_hat    b   expected calls   expected time")
    for name, g in SCENARIOS:
        le, b = PARAMS[name]
        if g is None:
            print(" %-28s %-8s 2^%-8.1f %2d  %14s   %s" % (name, "-", -le, b, "-", "-"))
        else:
            calls = sum(2.0 ** x for x in g)
            print(
                " %-28s %-8s 2^%-8.1f %2d  %14d   %s"
                % (name, ",".join(map(str, g)), -le, b, calls, time_str(calls * CALL_NS))
            )

    print("\noptimized per-leaf totals at q = 2^60 and 2^62, 576/272 (with kappa'):")
    tasks = [(name, lq, 576, 272) for name, g in SCENARIOS for lq in (60, 62)]
    tots = pool.map(total, tasks)
    vals = dict(((a, v) for a, v, p in tots))
    ps = dict(((a, p) for a, v, p in tots))
    for name, g in SCENARIOS:
        print(
            " %-28s q 2^60 %.5g, q 2^62 %.5g"
            % (name, vals[(name, 60, 576, 272)], vals[(name, 62, 576, 272)])
        )

    print("\noptimized per-leaf 1/2 crossings (with kappa'):")
    tasks = [
        (name, w, wn, 0.5)
        for name, g in SCENARIOS
        for w, wn in ((576, 272), (576, 288), (480, 255))
    ]
    res = dict(pool.map(cross, tasks))
    print(" scenario                     576/272   576/288   480/255")
    for name, g in SCENARIOS:
        print(
            " %-28s 2^%.2f  2^%.2f  2^%.2f"
            % (
                name,
                res[(name, 576, 272, 0.5)],
                res[(name, 576, 288, 0.5)],
                res[(name, 480, 255, 0.5)],
            )
        )

    print("\nbreakdown at q = 2^60, 576/272 (with kappa'):")
    print(" scenario                     total      additive   digests    names      tau0       C   zeta'")
    for name, g in SCENARIOS:
        le, b = PARAMS[name]
        p = ps[(name, 60, 576, 272)]
        r = O.parts(60, le, b, 576, 272, p[0], p[1], p[2])
        print(
            " %-28s %.5g   %.5g   %.5g   %.5g   2^%-7.2f %3d   2^%.2f"
            % (
                name, vals[(name, 60, 576, 272)], r["add"], r["hd"], r["hn"],
                log2(p[0]), p[1], log2(p[2]),
            )
        )
    pool.close()
    pool.join()
