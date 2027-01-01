# s2_format.py: the S2' merge proof's sizes against the design's formats.
# The message lengths and Check calls are those of the reference chain's MergeType
# (code/systems/logged-design/chain/validator/proofs/merge.h), and the body is the
# layout of its NT::bio (node/engine/node_slot.h). The old counts are checked against
# the prototype's measured values (slots/run.out and times.out).
from math import log2, e

WIDE, NZ = 1640, 1768
DEP, DP, SB = 10, 8, 64
LAM = 768  # the design's round-2 weight block less a1: 64 wa + 64 wb + 64 uz + 128 UF + 64 lq + 320 s + 64 lf


def merge(one, G, s2=False):
    """The MergeType of merge.h: message lengths L, call blocks B, Check calls nc and body bytes."""
    f = 1 if one else 4
    t = 23 if one else 32
    rho = 195 if one else 697
    lm = 0 if one else 1
    mu = 1 << lm
    ps = 4 if one else 2
    ms = 243 if one else 244
    m2 = 4 * G + 3
    NG = f * (m2 - 1)
    NL = (NG + mu - 1) // mu
    cb = (8 * NL + 143) // 136
    ng = mu * WIDE + rho - 1
    za = (2 * NZ * (mu - 1) - 81) // 136 if lm else 0
    N2 = 5 * m2 - 4
    NQ = 0 if one else m2 + G - 1
    cp = t * cb
    cw = cp + t * DEP
    L = [4096,
         2 * ps * ng,
         16 * (316 * f + 127 * f) if s2 else 16 * (316 * f + 64),
         16 * (N2 * f + NQ * f) if s2 else 16 * (N2 * f + NQ),
         16 * (2 * ms - 1 + one * WIDE) * f,
         (0 if one else 16 * 17) if s2 else (0 if one else 16 * (6 * f - 4)),
         0 if one else 16 * WIDE,
         (2 * NZ * (mu - 1) + 3584) if lm else 2 * NZ]
    B = [L[0] // 128 if i == 0 else (za + 28 if i == 7 else ((L[i] + 143) // 136 if L[i] else 0))
         for i in range(8)]
    nr = sum(1 for b in B if b)
    nc = cw + sum(B) + nr * DP
    body = ((SB - t) * 64 + sum(L[1:7]) + (2 * NZ * mu if lm else 2 * NZ)
            + t * 8 * NL + 64 * t * DEP)
    rounds = 6 if one else 8
    return dict(one=one, G=G, f=f, t=t, L=L, B=B, nc=nc, body=body, NL=NL, cb=cb,
                cw=cw, N2=N2, NQ=NQ, free=body // 2 + 256 * rounds, rounds=rounds)


# Old values measured by the prototype (slots/run.out, times.out)
for one, G, nc, body, free in ((False, 31, 1965, 231888, 117992), (False, 35, 2069, 245520, 124808),
                               (False, 36, 2111, 248928, None), (True, 31, 1001, 108912, 55992),
                               (True, 35, 1033, 113136, 58104)):
    m = merge(one, G)
    assert m["nc"] == nc, (one, G, m["nc"], nc)
    assert m["body"] == body, (one, G, m["body"], body)
    if free is not None:
        assert m["free"] == free, (one, G, m["free"], free)

print("S2' merge-proof formats against the reference chain (merge.h MergeType, node_slot.h NT::bio)")
print("\nmessages (bytes) and Check calls; room is the 64G table of the proof's own slot type:")
print(" kind        G   round3  round4  round6    body   Check   room  fits")
for one, name in ((False, "four-slot"), (True, "one-slot")):
    for s2 in (False, True):
        for G in (31, 35, 36):
            m = merge(one, G, s2)
            room = 64 * G
            print(" %-10s %2s  %7d %7d %7d %7d %7d %6d  %s"
                  % (name + (" S2'" if s2 else " old"), G, m["L"][2], m["L"][3], m["L"][5],
                     m["body"], m["nc"], room, "yes" if m["nc"] <= room else "no"))

print("\nbody growth with four slots (bytes):")
for G in (31, 35, 36):
    o, n = merge(False, G), merge(False, G, True)
    print(" G %d: round 3 +%d, round 4 +%d, round 6 %d; total +%d elements, +%d bytes; body %d -> %d"
          % (G, (n["L"][2] - o["L"][2]) // 16, (n["L"][3] - o["L"][3]) // 16, (n["L"][5] - o["L"][5]) // 16,
             (n["body"] - o["body"]) // 16, n["body"] - o["body"], o["body"], n["body"]))
for G in (31, 35):
    o, n = merge(True, G), merge(True, G, True)
    print(" one slot, G %d: round 3 +%d elements; body %d -> %d (+%d bytes)"
          % (G, (n["L"][2] - o["L"][2]) // 16, o["body"], n["body"], n["body"] - o["body"]))

print("\nCheck calls against the room:")
for G in (31, 32, 33, 34, 35, 36):
    m = merge(False, G, True)
    print(" four-slot S2', G %d: %d calls, room %d, %s" % (G, m["nc"], 64 * G, "fits" if m["nc"] <= 64 * G else "does not fit"))
print(" one-slot S2', G 31: %d calls, room %d; G 35: %d calls, room %d"
      % (merge(True, 31, True)["nc"], 64 * 31, merge(True, 35, True)["nc"], 64 * 35))
print(" group proofs (slots/run.out): K 128 group 1202, with approval 1553; K 256 1413, 1764;")
print(" K 512 1876, 2227; all fit 64 x 35 = 2240")
print(" so the four-slot merge proof must use the j = 35 tables at every capacity")

print("\ntest equations and symbols:")
print(" test equations: four-slot old 54 -> S2' 63 (+9: the 4 single right-chain tests become 4 + 4 + 4 per slot and 1 single);")
print(" one-slot 29 -> 29")
for one, name in ((False, "four-slot"), (True, "one-slot")):
    for G in ((35,) if not one else (31, 35)):
        o, n = merge(one, G), merge(one, G, True)
        print(" %s G %d: tested symbols %d; free symbols %d -> %d (+%d)"
              % (name, G, 32 * o["rounds"], o["free"], n["free"], n["free"] - o["free"]))

# Log and query bytes: block_bytes.py's mean log bytes per merge node.
U = 1 / (e - 1) + 1 - 6
G4 = (10, 20, 14, 14, 14, 9, 18, 17)
G1 = (10, 19, 14, 14, 17, 20)
N4 = 20 + sum(b + U for b in G4) / 8
N1 = 20 + sum(b + U for b in G1) / 8
print("\nlog and query bytes:")
print(" log entry mean bytes per node: four-slot %.2f, S2' %.2f (+48); one-slot %.2f, unchanged"
      % (N4, N4 + 48, N1))
print(" the 20-byte base holds ty/reg 1, mk 1, the evaluation omb 16 and the root placement; omb becomes 4 x 16 = 64 with four slots")
print(" round-3 query: y 16 bytes -> 64 bytes with four slots (+48); 16 unchanged with one slot")
print(" block proof's merge item: om 16 -> 64 bytes (+48), and the round-2 digest input grows by 48")
print(" the shared digest block (513 bytes per batch) and the nonce bits are unchanged")


def cell(j):
    elems = 64 * 13 * j + LAM
    return elems, 16 * elems


print("\nchallenge cell (A a 64 x 13j matrix shared by all slots, plus lambda 768 elements, 16 bytes each):")
for j in (31, 35, 36):
    elems, b = cell(j)
    print(" j %d: A %d x %d = %d + %d = %d elements, %d bytes, 2^%.2f bits; sponge %d perms, 2^%.2f"
          % (j, 64, 13 * j, 64 * 13 * j, LAM, elems, b, log2(8 * b), b // 136, log2(b / 136)))
print(" old cell at j = 36: a has 64 + 4 x 468 = 1936 elements (532 with one slot), and the old lambda estimate is 1584,")
print(" giving 3520 elements, 2^%.2f bits with four slots and 2116, 2^%.2f with one"
      % (log2(8 * 16 * (64 + 4 * 468 + 1584)), log2(8 * 16 * (64 + 468 + 1584))))

print("\nverifier extra multiplications and honest prover work (second_stage.py):")
for j in (35, 36):
    k, k1 = 1640, 64
    Pi2, Pip = 4 * j + 3, j
    A = k1 * 13 * j + k1 + k
    for slots in (4, 1):
        right = slots * (k1 + 2 * (5 * j + 2)) + slots * 2 * (slots - 1) + 2 * (slots - 1) + slots * k + k
        left = slots * (5 * (k1 - 1) + 1 + 5 * (Pi2 - 1) + 1 + (2 * 244 - 1) + 13 + k)
        total = A + right + left + 244
        per_slot = k1 * j * k + (Pi2 + Pip) * (j * k + k)
        print(" j %d, %d slot%s: A and W* %d, right %d, left %d, S hat 244; total %d = 2^%.2f; prover %d per slot = 2^%.2f, four slots 2^%.2f"
              % (j, slots, "s" if slots > 1 else "", A, right, left, total, log2(total),
                 per_slot, log2(per_slot), log2(per_slot * slots)))
