# Code for the quantum bound for the second stage of the logged design

These programs evaluate the bounds of [the main page](../../../notes/quantum-proofs/logged-second-stage-quantum-bound.md). They need Python only. Run each from this folder. The `.out` files hold their outputs.

| Program | What it does |
|-|-|
| `second_stage.py` | Takes the round errors and grinding of the group, approval and merge proofs from Theorem S10, forms ε̂ and the least test-site threshold, and evaluates Theorem 1 for the forest of a block: main term, times, digest and name lengths, the block proof's reader error κ', per-leaf totals and crossings, and the union bounds over a block's leaves and a run's views (the whole-ledger factor is min(N*, T), since a run of T steps outputs at most T distinct items). It also counts the challenge cells, the verifier's extra work and the sponge's cost |
| `second_stage_opt.py` | Searches over the free parameters τ0, C and ζ' of Theorem 1 (with ζ = ζ', which is optimal since ζ appears only additively) for each case, query size and hash width. It validates the exact bound against `second_stage.py` at the stated choices, and prints optimized per-leaf totals, parameters and crossings, digest widths for a 0.20 total, and the optimized whole-block and whole-ledger union bounds with the block proof's reader error |
