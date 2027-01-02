#!/usr/bin/env python3
# Honest work at the optimized 1/2 crossings of the second stage.
# A four-slot merge proof's honest prover does 2^25.83 extra field
# multiplications (all slots; one slot 2^23.83, second_stage.out), so a run of
# T = 2^q steps allows 2^(q - 25.83) merge proofs. A block has at most 2^14
# leaves and 2^14 - 1 merges, cost 2^39.83; a full chain has at most 2^31
# block proofs times 2^13 items = 2^44 merges, cost 2^69.83 (the note's
# figures). The crossings are the optimized 1/2 values of second_stage_opt.out
# and whole_chain.out.
MERGE = 25.83
BLOCK = 14 + MERGE
CHAIN = 44 + MERGE

CROSSINGS = [
    ("per-leaf 480/255", "supply", 52.46), ("per-leaf 480/255", "theft", 50.96),
    ("per-leaf 576/272", "supply", 61.84), ("per-leaf 576/272", "theft", 60.11),
    ("per-leaf 576/288", "supply", 63.39), ("per-leaf 576/288", "theft", 61.09),
    ("per-leaf 600/288", "supply", 63.43), ("per-leaf 600/288", "theft", 61.13),
    ("whole block N 2^18 480/255", "supply", 34.57), ("whole block N 2^18 480/255", "theft", 33.18),
    ("whole block N 2^14 480/255", "supply", 38.42), ("whole block N 2^14 480/255", "theft", 37.02),
    ("whole block N 2^18 576/272", "supply", 50.56), ("whole block N 2^18 576/272", "theft", 49.14),
    ("whole block N 2^14 576/272", "supply", 54.13), ("whole block N 2^14 576/272", "theft", 52.48),
    ("whole chain 480/255", "supply", 46.18), ("whole chain 480/255", "theft", 44.71),
    ("whole chain 576/272", "supply", 60.82), ("whole chain 576/272", "theft", 59.24),
    ("whole chain 576/288", "supply", 61.72), ("whole chain 576/288", "theft", 59.92),
    ("whole chain 600/288", "supply", 63.14), ("whole chain 600/288", "theft", 60.93),
    ("way down 480/255", "both", 38.57),
    ("way down 576/272", "both", 48.06), ("way down 576/288", "both", 48.06), ("way down 600/288", "both", 48.12),
    ("whole ledger 576/272", "supply", 34.60), ("whole ledger 576/272", "theft", 33.92),
    ("whole ledger main only", "supply", 42.42), ("whole ledger main only", "theft", 40.79),
]


def main():
    print("Honest work at the optimized 1/2 crossings (T = 2^q steps)")
    print("A four-slot merge proof's honest prover does 2^%.2f extra field multiplications; a run allows 2^(q - %.2f) merge proofs" % (MERGE, MERGE))
    print("A block: at most 2^14 - 1 merges, cost 2^%.2f; a full chain: at most 2^44 merges, cost 2^%.2f" % (BLOCK, CHAIN))
    print()
    print("%-28s %-6s %6s %8s %5s %6s %6s" % ("crossing", "case", "q", "merges", "one", "block", "chain"))
    for name, case, q in CROSSINGS:
        print("%-28s %-6s %6.2f %8.2f %5s %6s %6s"
              % (name, case, q, q - MERGE,
                 "yes" if q >= MERGE else "no",
                 "yes" if q >= BLOCK else "no",
                 "yes" if q >= CHAIN else "no"))
    print()
    for label, lim in (("one merge", MERGE), ("a block's merges", BLOCK), ("a full chain's merges", CHAIN)):
        ok = sum(1 for _, _, q in CROSSINGS if q >= lim)
        print("%-22s fit at %2d of %d crossings" % (label, ok, len(CROSSINGS)))
    print()
    print("Per-leaf crossings all fit one merge; the 480/255 per-leaf crossings (2^52.46, 2^50.96) fit a block's merges.")
    print("Whole-block 480/255 crossings (2^34.57, 2^38.42, 2^33.18, 2^37.02) do not fit a block's merges.")
    print("Whole-chain crossings (2^44.71 to 2^63.14) fit a block's merges but none fits a full chain's.")
    print("Way down: 480/255 at 2^38.57 fits %.2f merges, less than a block's; the others at 2^48.06 fit a block's, not a chain's." % (38.57 - MERGE))
    print("Whole ledger 576/272 at 2^34.60 and 2^33.92 fit %.2f and %.2f merges, less than a block's; the main-only ones fit a block's, not a chain's." % (34.60 - MERGE, 33.92 - MERGE))


main()
