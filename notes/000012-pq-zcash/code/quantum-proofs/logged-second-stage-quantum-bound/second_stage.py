#!/usr/bin/env python3
# Quantum bound for the second stage of the logged design: errors, times and sizes.
# Times are in units of T, one run of the experiment, unless said otherwise.
from math import ceil, log, log2, pi, sqrt

# S10 table: -log2 of the round errors and the grinding bits, and the number of slots of the type.
TYPES = {
    "group": dict(s=1, err=(119.5, 125, 119.7, 120.7, 115.6, 116, 111.5), b=(18, 18, 18, 18, 18, 18, 20)),
    "approval": dict(s=1, err=(133.2, 125.4, 125.8), b=(0, 0, 0)),
    "merge4": dict(s=4, err=(143.8, 126.4, 119.7, 118.4, 119.0, 124.4, 114.3, 115.5), b=(10, 20, 14, 14, 14, 9, 18, 17)),
    "merge1": dict(s=1, err=(152.5, 126.4, 119.7, 118.4, 115.7, 112.3), b=(10, 19, 14, 14, 17, 20)),
}


def eps_hat(types):
    return max(t["s"] * 2.0 ** -(t["b"][i] + t["err"][i]) for t in types for i in range(len(t["err"])))


def tb(types):
    """Least test-site threshold 2^b / s over the types and rounds, in units of tau0."""
    return min(t["b"][i] - log2(t["s"]) for t in types for i in range(len(t["b"])))


# A block's forest: r rounds at most, l columns, pos columns opened by the leaf, one slot,
# test-site threshold b (in units of tau0), bo grinding in the read round, sites test sites at a point.
FOREST = dict(r=8, l=2**16, pos=40, s=1, b=7, bo=20, sites=32)
D, DELTA = 16, 1 / 8


def fill(N, Np, nu, z):
    """Calls of one Fill, and of the Test in one of its games, in units of T1."""
    J = ceil(log(2 * Np / z) / log(1.25))
    n = 2 ** ceil(log2(28 * pi * (nu + 2) * J * N / z))
    C = ceil(log(6 * J / z) / log(4 / 3))
    return J * (n + 2 * C), 4 * (1 + 84 * (nu + 3) * J * N / z)


def times(p, nu, T1, zl, zn):
    """Extractor at accuracy zl; the two stages of the games at accuracy zn; the J of Hash."""
    r, l, t = p["r"], p["l"], p["pos"]
    f = lambda z: fill(l + 1, t + 1, nu, z / 2)[0] + (r - 1) * fill(1, 1, nu, z / 2 / r)[0]
    J = ceil(log(4 * r * (t + 1) / zn) / log(1.25))
    return dict(
        T1=T1, nu=nu, J=J, ext=T1 * f(zl), first=T1 * (f(zn) + 1), second=T1 * fill(l + 1, t + 1, nu, zn / 2)[1]
    )


def plain(p, lq, d, delta, le=128, qc=0):
    """Theorem 1 with tau0 = delta/7 Lam^2, zeta = d zeta' = delta/3."""
    Lam = 2 * 2.0**lq + sqrt(qc + p["r"] * (d + 1))
    eh, t0, D_ = p["s"] * 2.0**-le, delta / 7 / Lam**2, max(d, 1)
    nu = 3 + p["r"] * (1 + eh / t0)
    C = ceil(log(30 * D_ / delta) / log(4 / 3))
    tr = 2.0 ** p["bo"] * t0 / p["sites"]
    test = 1 + 3 / sqrt(min(2.0 ** p["b"] * t0 / p["s"], tr))
    search = sqrt(2 * C / tr) + 2 * C + 1
    # four runs a call, done and undone; one circuit for Tests, the parent's read twice and the own read
    return dict(
        times(p, nu, 8 * (test + 3 * search), delta / 3, delta / 3 / D_),
        main=1.03 * Lam**2 * eh,
        read=4 * search,
        C=C,
        shape=Lam * p["r"] * p["l"] * delta**-2.5,
    )


def block(lq, es=133.0, Ng=2.0**38.42, p0=2.0**-256):
    """Reader error of the block proof (S9), with eps_s = 2^-es, Q = q = T, and no classical queries."""
    q = 2.0**lq
    Lp = 2 * q + sqrt(q + 7 * Ng + 48)
    return (Lp * 2.0 ** (-es / 2) + 8 * sqrt(2**13 * q**3 * p0)) ** 2 + (4 * q + 29 * q**3) * p0


def forest(lq, le, b, d=D, delta=DELTA):
    return plain(dict(FOREST, b=b), lq, d, delta, le=le)


# Advantages times 2^w against an ideal hash with w-bit digests, for stages of t1 and t2 calls.
two_stage = lambda t1, t2: 2 * (t1 + 2) ** 3 + 68 * (t2 + 1) ** 2  # Lemma Y(b), page on segments
collision = lambda t: 4 / 3 * (t + 4) ** 3  # Lemma Y(a)
unruh = lambda t1, t2: 1251 * (t1 + t2) ** 3  # Unruh, Lemma 33


# Theorem M(b), capacity = digest
def sponge(t1, t2):
    a = sqrt(1.34 * 2 * (t1 + 1) ** 3)
    u = 1.74 * (t2 + 1) * sqrt(t1 + t2 + 2)
    return a * a + 6 * a * u + 3 * u * u


def hash_terms(x, lq, d, delta):
    """Widths at which the digest and name terms of Theorem 1 are 1 and delta; the stages."""
    T = 2.0**lq
    t1, t2, T1 = x["first"] * T, x["second"] * T, x["T1"] * T
    dg = (d + 1) * x["J"] * FOREST["r"] / 2
    tr = (d + 1) * x["J"] * (log2(FOREST["l"]) + 1) / 2
    nm = (d + 1) * x["nu"]
    y = log2((dg + tr) * two_stage(t1, t2) + 2 * (d + 1) * collision(t1))
    yn = log2(nm * two_stage(4 * T, T1))
    ys = log2((dg + tr) * sponge(t1, t2) + 2 * (d + 1) * 2.68 * (t1 + 1) ** 3)
    return dict(
        t1=t1, t2=t2, T1=T1, dg=dg, tr=tr, nm=nm, dg1=y, dgd=y - log2(delta),
        nm1=yn, nmd=yn - log2(delta), sp1=ys, spd=ys - log2(delta)
    )


def hash_at(x, lq, d, w, wn):
    """Digest and name terms at widths w and wn (cautious sponge bound for the digests)."""
    T = 2.0**lq
    t1, t2, T1 = x["first"] * T, x["second"] * T, x["T1"] * T
    dg = (d + 1) * x["J"] * FOREST["r"] / 2
    tr = (d + 1) * x["J"] * (log2(FOREST["l"]) + 1) / 2
    nm = (d + 1) * x["nu"]
    hashes = ((dg + tr) * sponge(t1, t2) + 2 * (d + 1) * 2.68 * (t1 + 1) ** 3) / 2.0**w
    names = nm * two_stage(4 * T, T1) / 2.0**wn
    return hashes, names


def leaf_total(lq, le, b, w, wn, d=D, delta=DELTA):
    x = forest(lq, le, b, d=d, delta=delta)
    h, n = hash_at(x, lq, d, w, wn)
    return x["main"] + delta + 2 * d / (2.0**128 - 2) + h + n + block(lq)


def whole(lq, le, b, N, w, wn, d=D, delta=DELTA):
    """Union bound over N leaves: per-leaf slack delta/N, and the block proof's reader error once."""
    x = forest(lq, le, b, d=d, delta=delta / N)
    h, n = hash_at(x, lq, d, w, wn)
    return N * (x["main"] + 2 * d / (2.0**128 - 2) + h + n) + delta + block(lq)


def crossing(f, target, lo=20.0, hi=90.0):
    for _ in range(100):
        mid = (lo + hi) / 2
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def show(name, x):
    print(
        "%s: main %.4f nu %.1f C %d J %d; read 2^%.2f, T1 2^%.2f, extractor 2^%.2f, reductions 2^%.2f; "
        "Lam r l delta^-2.5 2^%.1f"
        % (
            name, x["main"], x["nu"], x["C"], x["J"], log2(x["read"]), log2(x["T1"]), log2(x["ext"]),
            log2(x["first"] + x["second"]), log2(x["shape"]),
        )
    )


LAM = 768  # the design's round-2 weight block less a1: 64 wa + 64 wb + 64 uz + 128 UF + 64 lq + 320 s + 64 lf


def sizes(j, slots):
    """The challenge cell: A is a k1 x k2 matrix, shared by all slots, and lambda has LAM = 768 elements."""
    k, k1, k2 = 1640, 64, 13 * j
    elems = k1 * k2 + LAM
    return dict(j=j, slots=slots, k2=k2, Pi2=4 * j + 3, Pip=j, elems=elems, bytes=16 * elems, bits=128 * elems)


def verifier(j, slots):
    """Extra field multiplications: one challenge A for all slots; a right chain of its own per slot."""
    k, k1, k2 = 1640, 64, 13 * j
    Pi2, Pip = 4 * j + 3, j
    A = k1 * k2 + k1 + k  # evaluate A(xi1, xi2) and the sparse transpose W^*
    # per slot: sum P'^c over Pi1 (k1), sum P'_2^c over Pi' (5j+2), and P'_2^c(xi2) (5j+2);
    # shared: J'' at the z_c, J'' at xi5, v(xi5), inner product
    right = slots * (k1 + 2 * (5 * j + 2)) + slots * 2 * (slots - 1) + 2 * (slots - 1) + slots * k + k
    left = slots * (5 * (k1 - 1) + 1 + 5 * (Pi2 - 1) + 1 + (2 * 244 - 1) + 13 + k)
    total = A + right + left + 244
    return dict(A=A, right=right, left=left, total=total, logtotal=log2(total))


def prover(j, slots):
    k, k1 = 1640, 64
    Pi2, Pip = 4 * j + 3, j
    per_slot = k1 * j * k + (Pi2 + Pip) * (j * k + k)
    return per_slot, per_slot * slots


if __name__ == "__main__":
    supply = (TYPES["group"], TYPES["merge4"], TYPES["merge1"])
    theft = supply + (TYPES["approval"],)
    print("eps hat and tb from S10 (tau0 units):")
    print(" supply, no approvals: eps hat 2^%.1f, tb %g" % (log2(eps_hat(supply)), tb(supply)))
    print(" theft, with approvals: eps hat 2^%.1f, tb %g" % (log2(eps_hat(theft)), tb(theft)))
    for g in (5, 6, 7):
        ts = supply + (dict(s=1, err=TYPES["approval"]["err"], b=(g, g, g)),)
        print(" supply, approval grinding %d: eps hat 2^%.1f, tb %g" % (g, log2(eps_hat(ts)), tb(ts)))
    ts = supply + (dict(s=1, err=TYPES["approval"]["err"], b=(0, 6, 6)),)
    print(" theft, approval rounds 2 and 3 grinding 6 more: eps hat 2^%.1f, tb %g" % (log2(eps_hat(ts)), tb(ts)))

    print("\nforest: r %d, l 2^%d, %d columns opened, %d test sites, bo %d, d %d, delta 2^-3" % (
        FOREST["r"], log2(FOREST["l"]), FOREST["pos"], FOREST["sites"], FOREST["bo"], D))
    for name, le, b in (("supply", 130.3, 7), ("theft", 125.4, 0)):
        print("%s, eps hat 2^-%.1f, tb %g:" % (name, le, b))
        for lq in (60, 62, 64):
            show(" q 2^%d" % lq, forest(lq, le, b))

    print("\nblock proof reader error kappa' (eps_s 2^-133, N_g 2^38.42, p0 2^-256):")
    for lq in (60, 64):
        print(" q 2^%d: kappa' 2^%.1f" % (lq, log2(block(lq))))
    print(" kappa' 1/2 at q 2^%.1f, 1 at q 2^%.1f" % (crossing(block, 0.5), crossing(block, 1.0)))

    print("\nper-leaf bound, d 16, delta 2^-3, with the block proof's reader error:")
    for name, le, b in (("supply", 130.3, 7), ("theft", 125.4, 0)):
        for lq in (60, 62, 64):
            x = forest(lq, le, b)
            h = hash_terms(x, lq, D, DELTA)
            print(
                " %s q 2^%d: main %.4g, kappa' 2^%.1f; digests 1 at %.1f, delta at %.1f; "
                "names 1 at %.1f, delta at %.1f; sponge delta at %.1f; stages 2^%.1f, 2^%.1f"
                % (
                    name, lq, x["main"], log2(block(lq)), h["dg1"], h["dgd"], h["nm1"], h["nmd"], h["spd"],
                    log2(h["t1"]), log2(h["t2"]),
                )
            )
    print(" thresholds in q:")
    for name, le, b in (("supply", 130.3, 7), ("theft", 125.4, 0)):
        m = lambda lq: forest(lq, le, b)["main"]
        mk = lambda lq: forest(lq, le, b)["main"] + block(lq)
        print(
            " %s: main 1/2 at 2^%.2f, 1 at 2^%.2f; main+kappa' 1/2 at 2^%.2f, 1 at 2^%.2f; "
            "with delta 2^-3: 576/272 at 2^%.2f (1/2), 2^%.2f (1); 480/255 at 2^%.2f (1/2)"
            % (
                name, crossing(m, 0.5), crossing(m, 1.0), crossing(mk, 0.5), crossing(mk, 1.0),
                crossing(lambda lq: leaf_total(lq, le, b, 576, 272), 0.5),
                crossing(lambda lq: leaf_total(lq, le, b, 576, 272), 1.0),
                crossing(lambda lq: leaf_total(lq, le, b, 480, 255), 0.5),
            )
        )

    print("\nper-leaf total at q = 2^60 and 2^64, delta 2^-3, for width pairs (digests, names):")
    for name, le, b in (("supply", 130.3, 7), ("theft", 125.4, 0)):
        for lq in (60, 64):
            for w, wn in ((480, 255), (576, 272), (576, 288), (600, 288)):
                print(" %s q 2^%d, %d/%d: %.3g" % (name, lq, w, wn, leaf_total(lq, le, b, w, wn)))

    print("\nwhole block: leaves 2^18, per-leaf slack delta/2^18, reader error once:")
    for name, le, b in (("supply", 130.3, 7), ("theft", 125.4, 0)):
        for lq in (50, 55, 60):
            print(
                " %s q 2^%d: main only %.3g, 576/272 %.3g, 480/255 %.3g"
                % (
                    name, lq, whole(lq, le, b, 2.0**18, 1000, 1000),
                    whole(lq, le, b, 2.0**18, 576, 272), whole(lq, le, b, 2.0**18, 480, 255),
                )
            )
        print(
            " %s: main only 1/2 at 2^%.2f; 576/272 1/2 at 2^%.2f"
            % (
                name, crossing(lambda lq: whole(lq, le, b, 2.0**18, 1000, 1000), 0.5),
                crossing(lambda lq: whole(lq, le, b, 2.0**18, 576, 272), 0.5),
            )
        )

    print("\nwhole ledger: min(N*, T) views (N* 2^46; T bounds the items in the output), per-leaf slack delta/N, reader error once per view:")
    for name, le, b in (("supply", 130.3, 7), ("theft", 125.4, 0)):
        def wl(lq, w, wn, kappa):
            N = min(2.0**46, 2.0**lq)
            return whole(lq, le, b, N, w, wn) + ((N - 1) * block(lq) if kappa else 0)

        print(
            " %s: main only 1/2 at 2^%.2f; with kappa' per view 1/2 at 2^%.2f; 576/272 1/2 at 2^%.2f"
            % (
                name,
                crossing(lambda lq: wl(lq, 1000, 1000, False), 0.5),
                crossing(lambda lq: wl(lq, 1000, 1000, True), 0.5),
                crossing(lambda lq: wl(lq, 576, 272, True), 0.5),
            )
        )

    print("\nchallenge cell: A is a k1 x k2 matrix shared by all slots, plus lambda; k1 64, k2 13j, 16 bytes per element:")
    for j in (36, 35, 31):
        s = sizes(j, 4)
        print(
            " j %d: k2 %d, |Pi2| %d, |Pi'| %d; A %d + lambda %d = %d elements, %d bytes, 2^%.2f bits"
            % (j, s["k2"], s["Pi2"], s["Pip"], 64 * s["k2"], LAM, s["elems"], s["bytes"], log2(s["bits"]))
        )
    print(" lambda is the design's Weights block less a1 (wa 64, wb 64, uz 64, UF 128, lq 64, s 320, lf 64);")
    print(" the design's round-2 answer also has a1 64 and (G+3)/4 x 64 per slot for A2:")
    for j, G in ((36, 36), (35, 35), (31, 31)):
        print("  j %d, G %d: weights 832 + 4 x %d x 64 = %d elements with four slots, %d with one"
              % (j, G, (G + 3) // 4, 832 + 4 * ((G + 3) // 4) * 64, 832 + ((G + 3) // 4) * 64))

    print("\nverifier work in field multiplications (four-slot j 36, one-slot j 36):")
    for slots in (4, 1):
        v = verifier(36, slots)
        print(
            " %d slot%s: A and W^* %d, right chain %d, left chain %d, S hat 244; total %d = 2^%.2f"
            % (slots, "s" if slots > 1 else "", v["A"], v["right"], v["left"], v["total"], v["logtotal"])
        )
    cell = sizes(36, 1)["bytes"]
    print(" sponge on the challenge cell: %d permutations, 2^%.2f; Check 1,965 calls 2^%.2f" % (
        cell / 136, log2(cell / 136), log2(1965)))
    print(" AND gates: 2^14.0 per GF(2^128) product, 2^15.2 per Keccak permutation; cell 2^%.2f, Check 2^%.2f"
          % (log2(cell / 136 * 38400), log2(1965 * 38400)))
    v4, p4 = verifier(36, 4), prover(36, 4)[1]
    lv, lp, ls = v4["logtotal"], log2(p4), log2(cell / 136)
    print(" merge proofs in a run of T steps: T/2^%.1f by the verifier's multiplications, T/2^%.1f by the honest "
          "prover's extra work, T/2^%.1f by the sponge; %.1f, %.1f, %.1f at T 2^60; %.1f, %.1f, %.1f at T 2^64"
          % (lv, lp, ls, 60 - lv, 60 - lp, 60 - ls, 64 - lv, 64 - lp, 64 - ls))
    for slots in (4, 1):
        p, tot = prover(36, slots)
        print(" honest prover, %d slot%s: one slot 2^%.2f multiplications, all slots 2^%.2f"
              % (slots, "s" if slots > 1 else "", log2(p), log2(tot)))
