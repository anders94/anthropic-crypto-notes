#!/usr/bin/env python3
# The long challenge and the sponge indifferentiability bound.
# The challenge cell's size is from s2_format.py: A (64 x 13j elements) plus
# lambda (768), at 16 bytes each. The sponge is TurboSHAKE256: rate 136 bytes,
# capacity 512 bits, N = 2^1600. Theorem 1 of
# sponge-quantum-indifferentiability.md gives
#   delta(s) = 22 s^{3/2} 2^{-c/2} + 9 s^{3/2} N^{-1/2},
# where s counts one per primitive query and 2k-1 per construction query of
# length k. Theorem 25 gives the same order for prefix-free Merkle-Damgard
# chains over a random function, not for a block-cipher compression function
# such as BLAKE2b's.
from math import ceil, log2

RATE = 136          # TurboSHAKE256 rate, bytes
CAP = 512           # capacity, bits
NBITS = 1600        # N = 2^1600
LAM = 768           # lambda elements kept by S2'


def cell(j):
    """Bytes in the challenge cell at slot count j: A plus lambda, 16 bytes an element."""
    return 16 * (64 * 13 * j + LAM)


def log2_delta(s, c=CAP, n=NBITS):
    """log2 of Theorem 1's delta(s), summed in the log to avoid overflow."""
    a = log2(22) + 1.5 * s - c / 2
    b = log2(9) + 1.5 * s - n / 2
    m = max(a, b)
    return m + log2(2.0 ** (a - m) + 2.0 ** (b - m))


def void(c=CAP):
    """s where the first term of delta is 1."""
    return (2.0 ** (c / 2) / 22) ** (2 / 3)


def capacity(s, target):
    """Capacity c such that 22 s^{3/2} 2^{-c/2} = target."""
    return 2 * (log2(22) + 1.5 * s - log2(target))


def main():
    print("The long challenge and the sponge indifferentiability bound")
    print("Theorem 1 of sponge-quantum-indifferentiability.md: delta(s) = 22 s^{3/2} 2^{-c/2} + 9 s^{3/2} N^{-1/2}")
    print("TurboSHAKE256: rate 136 bytes, capacity 512 bits, N = 2^1600; s counts primitive queries, 2k-1 per construction query of length k")
    print()
    print("The challenge cell (A of 64 x 13j elements plus lambda's 768, 16 bytes each):")
    for j in (31, 35, 36):
        b = cell(j)
        out = ceil(b / RATE)
        full = b // RATE
        k1 = out               # one block for the point, then k-1 zero blocks to squeeze out blocks
        k5 = out + 4
        print(" j=%2d: %d bytes = 2^%.2f bits; %d full blocks of %d bytes, %d output blocks (2^%.2f)"
              % (j, b, log2(8 * b), full, RATE, out, log2(out)))
        print("       one answer is a construction query of k=%d blocks (1 input block), cost 2k-1=%d = 2^%.2f;"
              % (k1, 2 * k1 - 1, log2(2 * k1 - 1)))
        print("       with 5 input blocks, k=%d, cost %d = 2^%.2f" % (k5, 2 * k5 - 1, log2(2 * k5 - 1)))
    print()
    print("At the design's 136-byte rate the answer is about 3,516 full blocks at j=35 (3,614 at j=36), the note's sponge cost")
    print()
    print("Theorem 1's bound at capacity 512:")
    print(" void (first term = 1) at s = 2^%.2f; the N term is negligible at these sizes" % log2(void()))
    for e in (60, 64, 78, 130, 150, 167.69, 168.8, 173.2, 182.3):
        print("  s = 2^%-7.2f  delta = 2^%.2f" % (e, log2_delta(e)))
    print()
    print("Capacity needed for delta <= 2^-3 (and for delta < 1):")
    for e in (78, 168.8, 173.2, 182.3):
        print("  s = 2^%-7.2f  c >= %.1f bits (delta <= 2^-3), %.1f bits (delta < 1)" % (e, capacity(e, 2.0 ** -3), capacity(e, 1.0)))
    print()
    print("A run of T steps reading the challenge cell at the time-model limit T/2^11.78 times:")
    for T in (60, 64):
        q = T - log2(3516)
        cost = q + log2(7033)
        print("  T = 2^%d: 2^%.2f answers, each k=3,517 blocks, 2k-1=7,033 primitive queries, total 2^%.2f" % (T, q, cost))
    print("The attacker's q = 2^60 answers at the challenge point cost 2^%.2f primitive queries; with the extractor's C = 36 runs, 2^%.2f"
          % (60 + log2(7033), 60 + log2(7033) + log2(36)))
    print()
    print("The design's G is a chain of one-block BLAKE2b-512 calls, whose compression function is built from a block cipher;")
    print("Theorem 25 covers a chain only with each call a random function and says nothing about the block cipher.")
    print("The reduction's first hash stage at q=2^60, 576/272 supply is 2^182.3 calls (2^173.2 at the stated choices), above the void threshold 2^167.69.")
    print("Theorem 1 composes only with single-stage games; the extraction rewinds the attacker and reads the challenge cell in superposition.")


main()
