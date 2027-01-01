#!/usr/bin/env python3
# Grinding the approval proof's three rounds in the second-stage bound.
# The approval proof's round errors and grinding bits are those of the S10 table (second_stage.TYPES).
# With g = (g1, g2, g3) bits in its three rounds, eps_hat and b come from eps_hat() and tb() over the
# block's types. The four-slot merge proof's round 7 caps eps_hat at 2^-130.3 and its round 6 caps b at 7.
# Format change for grinding: round i's 32-bit nonce x_i is the low 32 bits of its digest call number dg
# (UT(30, g<<36 | (i+1)<<32 | x_i)), stored in the body as 4 bytes per grounded round, as the reference
# prover (systems/logged-design/chain/approval/approval.h: last, gpre, gfin) already lays out. The stub
# stays 180 bytes. The validator tests that the low g_i bits of the q a query's answer block 0 are zero
# and refuses otherwise, as groupCoins does for the group proof, and does not test the nonce bound.
# The prover takes the least nonce below 2^{g_i+11}; the expected trials are 2^g1 + 2^g2 + 2^g3 and the
# worst case is 2^{g_i+11} in each grounded round (one trial in an ungrounded one). A trial is one H_dg
# call (one Keccak-p12 permutation) and one BLAKE2b compression of the query's final block: 363-364 ns
# in approval_grind/approval_grind.out (digest 135 ns, query block 225 ns).
import sys
from math import log2
from multiprocessing import Pool

import second_stage as S
import second_stage_opt as O

TRIAL_NS = (363.2, 364.4, 363.6)  # approval_grind.out, one trial of rounds 1, 2 and 3


def trials(g):
    """Expected trials and worst-case trials over the three rounds (nonce 0 in an ungrounded round)."""
    return sum(2.0 ** x if x else 1 for x in g), sum(2.0 ** (x + 11) if x else 1 for x in g)


def trial_time(g, cap):
    """Time of the expected (cap False) or worst-case (cap True) trials, by round."""
    return sum((2.0 ** (x + (11 if cap else 0)) if x else 1) * TRIAL_NS[i] for i, x in enumerate(g))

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
    if ns >= 1e9:
        return "%.3g s" % (ns / 1e9)
    if ns >= 1e6:
        return "%.3g ms" % (ns / 1e6)
    return "%.3g us" % (ns / 1000.0) if ns >= 1000 else "%.3g ns" % ns


if __name__ == "__main__":
    pool = Pool(int(sys.argv[1]) if len(sys.argv) > 1 else None)

    print("approval proof grinding: S10 round errors 2^-133.2, 2^-125.4, 2^-125.8 and no grinding in the design")
    print("the four-slot merge proof caps eps_hat at 2^-130.3 (round 7) and b at 7 (round 6)")
    print("format change: round i's nonce x_i is the low 32 bits of its digest call number dg, 4 bytes in the")
    print("body per grounded round (the stub stays 180 bytes); the validator tests the low g_i bits of the q a")
    print("query's answer block 0 are zero (as groupCoins does), and the prover takes the least x_i < 2^{g_i+11}")
    print("cost: 2^g1 + 2^g2 + 2^g3 trials expected, 2^{g_i+11} a grounded round at the cap; a trial is one H_dg")
    print("call (Keccak-p12) and one BLAKE2b compression of the query's final block, 363-364 ns in approval_grind.out")
    print("\nscenario                     g        eps_hat    b   expected trials  time      worst trials  time")
    for name, g in SCENARIOS:
        le, b = PARAMS[name]
        if g is None:
            print(" %-28s %-8s 2^%-8.1f %2d  %14s   %-9s %14s   %s" % (name, "-", -le, b, "-", "-", "-", "-"))
        else:
            e, w = trials(g)
            print(
                " %-28s %-8s 2^%-8.1f %2d  %14d   %-9s %14d   %s"
                % (
                    name, ",".join(map(str, g)), -le, b, e, time_str(trial_time(g, False)),
                    w, time_str(trial_time(g, True)),
                )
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
