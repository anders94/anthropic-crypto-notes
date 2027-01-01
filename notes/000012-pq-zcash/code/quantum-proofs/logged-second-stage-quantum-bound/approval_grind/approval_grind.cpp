// approval_grind.cpp: time one trial of grinding an approval proof round, with the reference prover's own
// code (chain/approval/approval.h: the round loop of Prove, last() for the digest, gpre() and gfin() for the
// query and its answer block 0), on one core. One trial is one digest call H_dg (one Keccak-p12 permutation)
// and one BLAKE2b compression of the query's final block; the query's chaining blocks are fixed per round.
// The prover searches the least nonce below 2^{b+11} whose query answer block 0 has b zero low bits.
// The loop is scalar: unlike the merge prover's vectorized grind(), it hashes one nonce at a time.
#include "approval.h"
#include <chrono>
#include <cmath>

static double seconds() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int main() {
    PQ P{};
    P.dw = 60, P.s = 1, P.nr = 2, P.l = 2; // enough for cl(): 18, 624 and 12 bytes of coins
    memcpy(P.ty, "approval type", 13);
    Rec base{};
    base.g = 1;
    memset(base.x, 0x11, 32);
    memset(base.lk, 0x22, 32);
    u8 stub[180], cs[128], dg[64];
    for (int i = 0; i < 180; i++) stub[i] = i;
    for (int i = 0; i < 128; i++) cs[i] = i;
    double trial[3], expected = 0, worst = 0;
    for (int rd = 0; rd < 3; rd++) {
        Rec c = base;
        for (int j = 0; j < 3; j++) memcpy(c.d[j], stub + 60 * j, 60);
        GO g = gpre(P, c, rd);
        P.b[rd] = 16; // gfin tests the low 16 bits, as a 16-bit search does
        int runs = 64;
        u64 tries = 0;
        double t = seconds();
        for (int r = 0; r < runs; r++) {
            u32 x = 0;
            for (;; x++) {
                if (x >> 27) break; // the prover's cap x < 2^{b+11}, for b = 16
                last(c, rd, x, cs, dg);
                memcpy(g.last60(), dg, P.dw);
                if (gfin(P, c, rd, g)) break;
            }
            tries += x + 1;
        }
        t = seconds() - t;
        P.b[rd] = 0;
        trial[rd] = 1e9 * t / tries;
        printf("round %d: %d searches at 16 bits, mean nonce 2^%.2f, %.1f ns a trial\n", rd + 1, runs,
               log2((double)tries / runs), trial[rd]);
        expected += 128 * trial[rd];            // 7 bits: 2^7 trials expected in this round
        worst += (double)(1 << 18) * trial[rd]; // the cap 2^{7+11} a round
    }
    printf("7 bits in all three rounds: expected 384 trials, %.3g us; worst case 3 * 2^18 trials, %.3g ms\n",
           expected / 1e3, worst / 1e6);
    Rec c = base;
    for (int j = 0; j < 3; j++) memcpy(c.d[j], stub + 60 * j, 60);
    GO g = gpre(P, c, 0);
    int N = 2000000;
    u64 sink = 0;
    u32 o;
    double t = seconds();
    for (int i = 0; i < N; i++) last(c, 0, i, cs, dg), sink += dg[0];
    t = seconds() - t;
    double td = 1e9 * t / N;
    t = seconds();
    for (int i = 0; i < N; i++) g.at(0, &o, 4), sink += o;
    t = seconds() - t;
    printf("split of a round-1 trial: digest H_dg %.1f ns, query block 0 %.1f ns\n", td, 1e9 * t / N);
    if (!sink) printf("unused %u\n", o);
}
