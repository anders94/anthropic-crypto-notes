# A quantum bound for the second stage of the logged design

The logged design of [the PQ Zcash note](../../12-quantum-proofs.md) has two stages. In the first stage a block proof checks each wallet's proof directly, and [the quantum bound for that stage](../systems/logged-ledger-theorems-stages.md) applies. The *switch* starts the second stage. From then on strangers merge proofs into trees up to sixteen levels deep and cut payments with no new proof. A block holds a log of merge proofs, shared roots and block proofs, but no head or body of a merged group ([the design](../systems/logged-design.md)). The first-stage bound ends at the first block of the second stage, even for notes made before it: a head gives the extractor no body to rewind, and one false bundle creates value. [The stages page](../systems/logged-ledger-theorems-stages.md) and [the design](../systems/logged-design.md) call a quantum bound on safety in the second stage an open problem.

This note gives one. It is heuristic, in the same sense as [the quantum bound for logged proof-carrying data](logged-pcd-quantum-bound.md): the hashes are treated as ideal, and the oracle $G$ is held in superposition. It extracts the witness of *one named leaf* of the forest, not a whole chain jointly. With the modified merge proof below, the main term reaches $1/2$ at about $2^{63.6}$ queries for supply and $2^{61.2}$ for theft. The block proof's reader adds a small error at those sizes. The hash terms are evaluated at the extractor's and reductions' times from Theorem 1 of [the logged proof-carrying data page](logged-pcd-quantum-bound.md); optimizing its free parameters lowers the per-leaf bound at $q=2^{60}$ with 576-bit digests and 272-bit names to 0.040 for supply and 0.43 for theft, and 288-bit names raise the $1/2$ thresholds to about $2^{63.4}$ and $2^{61.1}$. The design's 480-bit digests and 255-bit names are not enough even after optimization: the per-leaf bound reaches $1/2$ only at about $2^{52.5}$ for supply and $2^{51.0}$ for theft. The bound also has two other limits. The challenge that the extractor reads is a full $64\times 455$ matrix at $j=35$ (about 478 kB; $64\times 468$ and 492 kB at $j=36$), and its derivation from $G$ is assumed rather than proved. And the theorem names one leaf by an efficient rule; the ledger's safety argument needs a witness for some group or approval proof, so a whole-ledger bound by this route is a union bound over all leaves and views, and is much weaker.

## 1. The obstacle

The logged proof-carrying data theorem ([Theorem 1](logged-pcd-quantum-bound.md)) applies to a forest of proofs whose types meet two hypotheses, (L) for the leaves and (N) for the nodes. The ledger's group and approval proofs meet (L) by column knowledge. The obstacle is (N).

Recall (N). A node type has $r$ rounds, and in some round $i^\circ<r$ the challenge is $\rho_{i^\circ}=(a,a')$, where $a$ is uniform in $K^k$. The next clear part holds a *symbol* $y_c\in K$ for each slot $c$. A *word* $\Omega\in K^k$ has a slice for each child, and a predicate says whether $\Omega$ is valid for the node's point, slot and content $R$; validity implies that every slice passes Check. The prefix up to round $i^\circ$, which includes the committed string $f$, determines a single word $\Omega^*(\mathrm{pre}_{i^\circ})$. For every good pair, $\Omega^*$ is valid and $y_c=\langle a,\Omega^*\rangle$.

The ledger's merge proof, Theorem S2 of [the soundness page](../systems/logged-ledger-theorems-soundness.md) and Theorem S5 of [its Keccak instance](../recursion/merging-cutting-proofs-instance.md), does not meet (N). Its word is a $k_1\times k_2$ matrix per slot: each slot's bodies are packed into a block $\Omega_c$ of $k_1k_2$ field elements, with $k_1=64$ and $k_2=13j$, so $k_1k_2=29{,}952$ at $j=36$. Its round-2 challenge is a rank-one pair $(a,a')$ with $a\in K^{k_1}$ and $a'\in K^{\bar c k_2}$, and the prover logs a single evaluation

```math
\omega=a\Omega a'=\sum_c a\Omega_c a',
```

for all slots together. The challenge has $k_1+\bar c k_2$ elements, 1,936 with four slots and 532 with one, and the challenge cell holds $(a,a',\lambda)$ in about $2^{18.78}$ bits (56 kB) with four slots or $2^{18.05}$ bits (34 kB) with one. A single $\omega$ is not a symbol per slot, and $(a,a')$ has far too few entries to be uniform over the $k_1k_2$-element word. The logged theorem's read site is $(z_{i^\circ},c_j,n_j,c_{j-1})$: it reads slot $c$'s symbol and the challenge $a$ from the cell at the node's point, and tests the Fourier value of $a$ at a candidate word. With a rank-one challenge and one bilinear evaluation, the read cannot recover $\Omega_c$: many words give the same $\omega$ at a fixed $(a,a')$, and $\omega$ mixes the slots. The cut slots make it worse: the original right chain reads no native value, but its single $\omega$ serves all slots, cut ones included.

## 2. A merge proof that logs a full matrix

We modify the round-2 challenge and the right-hand chain of the merge proof. Call the result S2'. The rows, gates, grid, packing, equations, left-hand chain and the last tests stay as in [the soundness page](../systems/logged-ledger-theorems-soundness.md). The change is in the challenge, the symbols and the right chain.

**Packing.** A row is a vector $r\in K^k$ with $k=1{,}640$. Its 13 *packs* are the elements of $K$ given by the Keccak layout of [the instance page](../recursion/merging-cutting-proofs-instance.md): twelve packs of 128 state bits and one pack of the 64 remaining state bits and the selector. Write $\mathrm{pack}(r)\in K^{13}$. Let

```math
W^*\colon K^{13}\to K^k,\qquad \langle W^*B,r\rangle=\langle B,\mathrm{pack}(r)\rangle.
```

This defines $W^*$ uniquely; it is $K$-linear. On the state entries $i<1{,}600$ it sends $B$ to $\beta_{i\bmod 128}B_{\lfloor i/128\rfloor}$, on the selector entry $1{,}620$ to $B_{12}$, and on the remaining entries to 0.

**Challenge and symbol.** In round 2 the challenge is $(A,\lambda)$, where $A\in K^{k_1\times k_2}$ is uniform and *shared by all slots*, and $\lambda$ are the equation weights as before. There is no $a'$. In round 3 the prover sends, for each slot $c$, its $P_1^c$ as before, and in addition

```math
P'^c(Z_1)=\sum_{\pi_2\in\Pi'}\Phi^{A,c}(Z_1,\pi_2),\qquad y_c=\langle A,\Omega_c\rangle.
```

Here $\Omega_c[{\pi_1},{\pi_2}]=\mathrm{pack}(r^c_{\pi_1,\pi_2})$ for $\pi_1\in\Pi_1$, $\pi_2\in\Pi'$, and

```math
U^A_{\pi_1,\pi_2}=W^*\big(A[{\pi_1},{\pi_2}]\big),\qquad \Phi^{A,c}=\langle U^A,r^c\rangle,
```

with $U^A$ interpolated on $\Pi_1\times\Pi'$ (degree at most $k_1-1=63$ in $Z_1$ and $|\Pi'|-1=j-1$ in $Z_2$) and $r^c$ interpolated on $\Pi_1\times\Pi_2$. Then

```math
\sum_{\pi_1\in\Pi_1}P'^c(\pi_1)
=\sum_{\pi_1\in\Pi_1}\sum_{\pi_2\in\Pi'}\langle U^A_{\pi_1,\pi_2},r^c_{\pi_1,\pi_2}\rangle
=\sum_{\pi_1,\pi_2}\langle A[{\pi_1},{\pi_2}],\Omega_c[{\pi_1},{\pi_2}]\rangle
=\langle A,\Omega_c\rangle=y_c.
```

**Right chain, per slot.** The degrees follow from those of $U^A$ and $r^c$. Since $r^c$ has degree at most $|\Pi_2|-1=4j+2$ in $Z_2$, $\Phi^{A,c}$ has degree at most $2(k_1-1)=126$ in $Z_1$ and at most $|\Pi_2|+|\Pi'|-2=5j+1=181$ in $Z_2$. The prover sends:

- round 3: $P'^c$, of degree at most 126 in $Z_1$, and $y_c$;
- round 4: $P'^c_2(Z_2)=\Phi^{A,c}(\xi_1,Z_2)$, of degree at most 181;
- round 6: $J''(Z)$, which interpolates $\Phi^{A,c}(\xi_1,\xi_2)$ at the points $z_c$ (degree at most $\bar c-1=3$), and $v(Z)$, which interpolates $r^c(\xi_1,\xi_2)$ at the $z_c$ (degree below $\bar c=4$).

The value $U^A(\xi_1,\xi_2)$ is a single field element, the same for all slots, which the verifier computes from $A$; the prover does not send it. The right tests are

| Round | Test, for each slot $c$ |
| --- | --- |
| 3 | $\sum_{\pi_1\in\Pi_1}P'^c(\pi_1)=y_c$ |
| 4 | $\sum_{\pi_2\in\Pi'}P'^c_2(\pi_2)=P'^c(\xi_1)$ |
| 6 | $P'^c_2(\xi_2)=J''(z_c)$ |
| 7 | $J''(\xi_5)=\langle U^A(\xi_1,\xi_2),v\rangle$ |

The left chain is unchanged: $\sum_{\Pi_1}P_1^c=0$, $\sum_{\Pi_2}P_2^c=P_1^c(\xi_1)$, the middle coefficient of $J^c$ is $P_2^c(\xi_2)$, $J^c(\xi_4)=nv_cJ'(z_c)$ and $\hat S(\xi_4;v)=J'(\xi_5)$, with the correct native value $nv_c=\hat\Gamma^c(\xi_4)$. The last tests tie $v$ to the commitment as before.

The per-slot round-6 test is necessary. A single summed test $\sum_cJ''(z_c)=\sum_cP'^c_2(\xi_2)$ would let a prover cancel a false $P'^c_2(\xi_2)$ in one slot against another slot. The round-7 test is single because $U^A(\xi_1,\xi_2)$ is shared; it catches $v\ne v^*$ through $J''(\xi_5)$.

With one slot, the six-round proof of Theorem 2 of [the merging page](../recursion/merging-cutting-proofs.md) is modified the same way. Round 2 challenges $(A,\lambda)$; round 3 sends $P_1$, $P'$, $y$; the challenge is $(\xi_1,\xi_3)$; round 4 sends $P_2=(\Phi+\xi_3\Phi^A)(\xi_1,Z)$; the challenge is $\xi_2$; round 5 sends $v$, $J$; the challenge is $(\xi_4,\xi_5,\theta)$; round 6 sends $\mathsf{g}'$ and the strata. The tests are

```math
\sum_{\Pi_1}P_1=0,\quad \sum_{\Pi_1}P'(\pi_1)=y,\quad
\sum_{\Pi_2}P_2=(P_1+\xi_3P')(\xi_1),
```

```math
[\text{middle coefficient of }J+\langle(U+\xi_3U^A)(\xi),v\rangle]=P_2(\xi_2),
```

```math
J(\xi_4)=nv\cdot\hat S(\xi_4;v),\quad \mathrm{Tr}(\mathsf{g}')(\theta)=v(\theta),
```

and the fitting tests. The combined polynomial in $(\xi_1,\xi_3)$ has degree at most 315.

**Soundness.** The errors are those of Theorem S2.3. With four slots, rounds 2 to 8 have errors

```math
\frac{3}{|K|},\quad\frac{5(k_1-1)}{|K|}=\frac{315}{|K|},\quad
\frac{5(|\Pi_2|-1)}{|K|}=\frac{730}{|K|},\quad\frac{2\bar m-2}{|K|}=\frac{486}{|K|},\quad
\frac{4(\bar c-1)}{|K|}=\frac{12}{|K|},
```

```math
\frac{k+16\bar r-1}{|K|-2^{64}}=\frac{12{,}775}{|K|-2^{64}},\qquad \left(\frac{\Theta}{\ell}\right)^t,
```

with $\Theta=2k+3\bar r-1$ and $\bar r=696$. With one slot the errors are $3/|K|$, $315/|K|$, $730/|K|$, $\max(2\bar m-2,k+16\bar r-1)/(|K|-2^{64})=4{,}743/(|K|-2^{64})$ and $(\Theta/\ell)^{23}$, with $\bar r=194$ and $\Theta=k+3\bar r-1=2{,}221$.

*Why they do not grow.* Suppose slot $c$ holds and $y_c$ is false. The round-3 test forces $P'^c\ne P'^{c,*}$. Off the at most 126 roots of $P'^c-P'^{c,*}$, $P'^c(\xi_1)\ne P'^{c,*}(\xi_1)$, so the round-4 test forces $P'^c_2\ne P'^{c,*}_2$. Off the at most 181 roots of $P'^c_2-P'^{c,*}_2$, $P'^c_2(\xi_2)\ne J''^*(z_c)$, so the per-slot round-6 test forces $J''(z_c)\ne J''^*(z_c)$ for some slot $c$, hence $J''\ne J''^*$. Off the at most 3 roots of $J''-J''^*$, $J''(\xi_5)\ne\langle U^A(\xi_1,\xi_2),v^*(\xi_5)\rangle$, so the round-7 test forces $v\ne v^*$. (If $U^A(\xi_1,\xi_2)=0$, the round-7 test cannot pass off the bad set, so there is no special case.) The last test catches $v\ne u$ through $\tilde D(v-u)$, of degree below $k+16\bar r$. The right chain reads no native value. Whether slot $c$ fails is settled before $\rho_2$, since the rows are fixed by $f$, $\rho_1$ and $\mathsf g$, so the two cases' errors do not add. The degrees 126, 181 and 3 lie within the errors 315, 730 and 12 that the first case pays in the same rounds. The one-slot proof is the same with the combined polynomial of degree at most 315.

**Costs.** The challenge cell grows. $A$ has $k_1k_2=29{,}952$ elements at $j=36$. The design's round-2 answer holds the weight block in 832 elements: 64 are $a_1$, the vector $a$, and the remaining 768 are $\lambda$, the uniform elements the equation weights are monomials in (64 `wa`, 64 `wb`, 64 `uz`, 128 `UF`, 64 `lq`, 320 `s` and 64 `lf`; of the 64 `lf` entries only `lf[0]` and `lf[20]` enter the weights). The same answer also holds the per-slot $A_2$ planes, $((G+3)/4)\cdot 64$ elements per slot: 512 at $j=31$ and 576 at $j=35$ and $j=36$, so with four slots the implemented answer has 2,880 elements at $j=31$ and 3,136 at $j=35$ and $j=36$ (1,344 and 1,408 with one). S2' replaces $a_1$ and the $A_2$ planes with the shared $A$ and keeps $\lambda$. At 16 bytes per element the cell is 30,720 elements, 491,520 bytes, or $2^{21.91}$ bits at $j=36$. At $j=35$ it is 29,888 elements and $2^{21.87}$ bits; at $j=31$, 26,560 elements and $2^{21.70}$ bits. The original cell had 3,520 elements and $2^{18.78}$ bits with four slots, and 2,116 elements and $2^{18.05}$ bits with one slot. So the cell is about 9 times larger with four slots and 15 times larger with one. The [script](../../code/quantum-proofs/logged-second-stage-quantum-bound/second_stage.py) evaluates these counts.

The verifier's extra work is linear in the challenge. In field multiplications it is 31,656 for $A$ and $W^*$, 9,942 for the right chain with four slots (3,708 with one), 12,748 for the left chain with four slots (3,187 with one), and 244 for $\hat S$: totals 54,590 $=2^{15.74}$ with four slots and 38,795 $=2^{15.24}$ with one. At $j=35$ the totals are 53,638 $=2^{15.71}$ with four slots and 37,933 $=2^{15.21}$ with one. The honest prover does about $k_1jk+(|\Pi_2|+|\Pi'|)(jk+k)\approx 14{,}883{,}000=2^{23.83}$ extra multiplications per slot, or $2^{25.83}$ with four slots (at $j=35$, $14{,}182{,}720=2^{23.76}$ per slot, or $2^{25.76}$ with four slots).

The sponge cost of the challenge cell is 478,208 bytes at $j=35$ (491,520 at $j=36$), at 136 bytes per permutation, or 3,516 permutations $=2^{11.78}$ (3,614 $=2^{11.82}$ at $j=36$). Check of a four-slot merge proof uses 1,965 calls at $j=31$ (2,069 at $j=35$) for the old proof, or $2^{10.94}$, and 2,072 at $j=31$ (2,183 at $j=35$, 2,227 at $j=36$) for S2', or $2^{11.09}$. At $2^{14.0}$ AND gates per $GF(2^{128})$ product and $2^{15.2}$ per Keccak permutation, the cell costs $2^{27.01}$ gates at $j=35$ ($2^{27.05}$ at $j=36$) and Check $2^{26.32}$ (2,183 calls). In a run of $T$ steps, the time model therefore allows at most $T/2^{15.7}$ merge proofs by the verifier's multiplications, $T/2^{25.8}$ by the honest prover's extra work, and $T/2^{11.8}$ by the sponge. At $T=2^{60}$ these are $2^{44.3}$, $2^{34.2}$ and $2^{48.2}$; at $T=2^{64}$ they are $2^{48.3}$, $2^{38.2}$ and $2^{52.2}$.

The body grows by about 15.5 kB at $j=35$. With four slots, round 3's $P'^c$ has degree 126, or 127 elements per slot (508 in all), against 64 for the old $P'$, a gain of 444; round 4's $P'^c_2$ has degree $5j+1$, or $5j+2$ elements per slot, against a single shared $P'_2$ of $5j+2$ elements: 177 per slot (708 in all) against 177 at $j=35$, a gain of 531; at $j=31$ the gain is 471 and at $j=36$, 546; round 6's $J''$ has degree 3, or 4 elements, against 7, a loss of 3. The total at $j=35$ is 972 elements, 15,552 bytes. A four-slot merge body grows from 245,520 to 261,072 bytes, about 245 kB to 261 kB. At $j=31$ it grows by 912 elements and 14,592 bytes (231,888 to 246,480), and at $j=36$ by 987 elements and 15,792 bytes (248,928 to 264,720). With one slot, round 3 gains 63 elements and round 4 is unchanged, so the body grows by 1,008 bytes (108,912 to 109,920 at $j=31$; 113,136 to 114,144 at $j=35$).

**Slot fit and the log.** Under S2' the four-slot merge proof no longer fits its own $64\times 31$ slot table at $K=128$ and $K=256$: Check uses 2,072 calls against 1,984 cells, and the next tables also fail (2,116 against 2,048 at $j=32$; 2,128 against 2,112 at $j=33$; 2,172 against 2,176 at $j=34$ fits numerically but is not measured). At $j=35$ Check uses 2,183 calls against 2,240 cells, so the design must use the $j=35$ tables for second-stage merge proofs at every capacity. The group proofs' Check fits $64\times 35$ at every capacity (1,202 and 1,553 with approval at $K=128$; 1,413 and 1,764 at $K=256$; 1,876 and 2,227 at $K=512$), so only the block proof's slot table moves to $j=35$ at $K=128$ and $K=256$. The log grows in one field: the node's evaluation `omb`, which is the log entry's $y$ and the block proof's merge item `om`, holds the four-slot $y_c$, so 16 bytes become 64, the log entry's mean size grows from 30.08 to 78.08 bytes, and a round-3 query's $y$ and the block proof's merge item (with its round-2 digest input) each grow by 48 bytes. The shared 513-byte digest block and the nonce bits are unchanged, and with one slot the log and queries are unchanged. The test equations of a four-slot merge proof grow from 54 to 63 (the old four single right-chain tests become four per-slot tests in rounds 3, 4 and 6 plus the single round-7 test), and with one slot they stay at 29; the tested symbols are 256 (four slots) and 192 (one slot). The free symbols grow by 7,776 at $j=35$ with four slots (124,808 to 132,584) and by 504 with one slot (55,992 to 56,496 at $j=31$; 58,104 to 58,608 at $j=35$). The [script](../../code/quantum-proofs/logged-second-stage-quantum-bound/s2_format.py) reproduces these counts from the reference chain's types ([merge.h](../../code/systems/logged-design/chain/validator/proofs/merge.h), [node_slot.h](../../code/systems/logged-design/chain/node/engine/node_slot.h)), checks the old sizes against the prototype's measured Check counts and free symbols ([slots/run.out](../../code/systems/logged-ledger-theorems-soundness/slots/run.out)) and body bytes ([times.out](../../code/systems/logged-design/chain/times.out)), and its output is [s2_format.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/s2_format.out).

## 3. The hypotheses for S2'

**(L) for the leaves.** The group and approval proofs meet (L) by column knowledge: the prefix includes the full committed string $f$, and the short proof's decoder finds a witness from the transcript and these columns alone ([the random-modulus page](../short-proofs/random-modulus-rows.md)). The body need not reveal the witness. (The Ligero variant of [the logged theorem](logged-pcd-quantum-bound.md) instead has a body that shows combinations of its wires, the witness included; the ledger's proofs are not of that kind.)

**(N) for S2'.** Take $K=\mathbb F_{2^{128}}$ and $i^\circ=2$. The challenge is $(A,\lambda)$; the $K^k$ part is $A$ with $k=k_1k_2=29{,}952$, and $\lambda$ is the rest. The next clear part, round 3, holds $y_c=\langle A,\Omega_c\rangle$ for each slot $c$. The word $\Omega_c\in K^{k_1k_2}$ is the packed block of slot $c$'s rows; the slice for child $n$ is the child's packed bodies, and validity is the efficient predicate that the rows decode and every child record passes Check and $\varphi$. The prefix $(c,R,f,z_2,m_1,m_2,\rho_1)$ determines the rows (Theorem S2.3': the rows are fixed by $f$, $\rho_1$ and $\mathsf g$), hence the packs and $\Omega_c$. For every good pair, $\Omega_c$ is valid and $y_c=\langle A,\Omega_c\rangle$. The challenge $A$ is shared by all slots, but the prefix includes $c$, so the single word $\Omega^*(\mathrm{pre}_{i^\circ})$ is $\Omega_c$ for that slot. The read site $(z_2,c_j,n_j,c_{j-1})$ reads $y_c$ and $A$ from the cell at the node's point, and the Fourier test on $A$ recovers $\Omega_c$. The right chain reads no native value, and the left chain reads only $nv_c$, so cut slots are handled.

The read site's threshold uses the grinding of round 2 and the number of triples $(c,n,c')$. The test sites' threshold uses $b_i$ and the number of slots. In the forest below we take $b$ to be the minimum of $b_i-\log_2 s_i$ over types and rounds, so $2^b\tau_0$ is the smallest test-site threshold, and we take 32 read sites at a point (a path shows at most 17 proofs, so this is conservative). With $b_0=20$ for the read site, $2^{20}\tau_0/32=2^{15}\tau_0$, which is larger than the test-site threshold $2^7\tau_0$ for supply, so the test sites dominate and using the minimum $b$ is conservative.

## 4. The forest and the theorem

The second-stage forest has a block proof at the top and merge proofs as nodes. A block proof is over $G'$, which is independent of $G$ ([the main page](../systems/logged-ledger-theorems.md)): $G$ gives the challenges and derives the keys, $G'$ serves the block proofs, and $G''$ the constants. The log's proofs are over $G$. The block proof's body and its head items are read by its reader (Theorem S4.3(a) of [the main page](../systems/logged-ledger-theorems.md)), which reads the log of $G'$ queries and returns the body of the top merge proof. In the quantum reduction the reader reads from the oracle, so its error is the $\kappa$ of step 1 of S9 of [the stages page](../systems/logged-ledger-theorems-stages.md),

```math
\kappa=\big(\Lambda'\sqrt{\varepsilon_{\mathrm s}}+8\sqrt{2^{13}Q^3p_0}\big)^2+(4Q+29Q^3)p_0,\qquad
\Lambda'=2q+\sqrt{q_c+7N_g+48},
```

with $\varepsilon_{\mathrm s}=2^{-133}$, $N_g\le2^{38.42}$ and $p_0=2^{-256}$. This is $2^{-11.0}$ at $q=2^{60}$, $2^{-3.0}$ at $q=2^{64}$, $1/2$ at $2^{65.0}$ and 1 at $2^{65.5}$. The fixed-$G'$ reader bound (Se) is much smaller ($\varepsilon_{\mathrm s}EQ'+2(T+1)^2p_0\approx2^{-73}$ at $q=2^{60}$), but it is not the error of reading the block proof from the oracle, so the script uses $\kappa$ and calls it $\kappa'$. It is paid once per block proof, or once per view in the whole-ledger union bound.

The top merge proof's body and heads come from this reader. A head item proves Open and Tie for the merged group: Open tests the head against the stub, and Tie tests the ports against the bundle and the on-chain names. The leaf's extracted body has ports, and its head's ports agree with them up to a collision of $h_{\mathrm{dg}}$, which the Hash term pays. The merge proofs are nodes of S2' and meet (N); the leaves are group proofs (7 rounds) or approval proofs (3 rounds) and meet (L) by column knowledge. The depth is at most 16 (Rule 5 of the design allows at most 15 ancestors; genesis has depth 15).

The forest parameters are the maxima over the types on a path:

| Parameter | Value | Where it comes from |
| --- | --- | --- |
| $r$ | 8 | four-slot merge proof (group 7, approval 3, one-slot merge 6) |
| $\ell$ | $2^{16}$ | merge and group proofs (approval $2^{10}$) |
| columns opened | 40 | group proof (approval 37, merge 32 or 23) |
| $d$ | 16 | V7 and Rule 5 |
| $\delta$ | $2^{-3}$ | slack in Theorem 1 |
| $b$ | 7 supply, 0 theft | minimum of $b_i-\log_2 s_i$ over types and rounds |
| $b_0$ | 20 | round-2 grinding of the four-slot merge proof (one-slot 19) |
| read sites | 32 | conservative (a path shows at most 17 proofs) |
| slots | folded into $\hat\varepsilon$ | see below |

The error $\hat\varepsilon$ and the threshold $b$ come from the S10 table of [the stages page](../systems/logged-ledger-theorems-stages.md). For supply (a block with no approval proofs) the largest $s\,2^{-b_i}\varepsilon_i$ is the four-slot merge proof's round 7: error $2^{-114.3}$, grinding 18 bits, four slots, so $\hat\varepsilon=2^{-130.3}$. The smallest test-site threshold is round 6 of the same proof: 9 bits of grinding over four slots, so $b=9-2=7$. For theft (a block with approvals) the approval proof's round 2 has error $2^{-125.4}$ and no grinding, so $\hat\varepsilon=2^{-125.4}$, and its round 1 has no grinding, so $b=0$. Grinding the approval proof changes the balance: with 5, 6 or 7 bits in all three rounds, $\hat\varepsilon=2^{-130.3}$ (the merge proof's round 7 caps it) and $b=5,6,7$ (its round 6 caps $b$ at 7); with 5 bits in rounds 2 and 3 only, $\hat\varepsilon=2^{-130.3}$ but $b$ stays 0 because round 1 is ungrounded; with 7 bits in all three rounds, theft reaches the supply figures ($\hat\varepsilon=2^{-130.3}$, $b=7$). The script [grinding.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/grinding.py) quantifies the variants. At 576/272 the optimized per-leaf total at $q=2^{60}$ falls from 0.431 to 0.0619, 0.0494 and 0.0405 for 5, 6 and 7 bits in all three rounds, and the 1/2 crossing rises from $2^{60.11}$ to $2^{61.53}$, $2^{61.69}$ and $2^{61.84}$ (the supply figure); with rounds 2 and 3 only it falls to 0.258 and the crossing to $2^{60.48}$, and grinding a single round does nothing, since the other rounds then set $\hat\varepsilon$ or $b$. At 576/288 the crossing rises from $2^{61.09}$ to $2^{63.36}$, $2^{63.38}$ and $2^{63.39}$ for 5, 6 and 7 bits in all three rounds (supply: $2^{63.39}$), and rounds 2 and 3 only already reach $2^{63.15}$ because $\hat\varepsilon$ is then the merge proof's; at 480/255 the three-round 5, 6 and 7-bit crossings are $2^{52.11}$, $2^{52.28}$ and $2^{52.46}$ (supply: $2^{52.46}$). **The format change.** The approval proof's queries have no nonce field ([the design](../systems/logged-design.md)), so grinding needs a change to the digest call, as the merge proof has. The reference prover [approval.h](../../code/systems/logged-design/chain/approval/approval.h) already has the machinery: a grinding width $b_i$ per round; a 32-bit nonce $x_i$ in the low bits of the digest call number, $\mathsf{dg}=2^{32}i+2^{36}g[i=1]+x_i$ (as the $\mathsf{oct}$ number of a group proof has one); the prover searches the least $x_i<2^{b_i+11}$ for which the low $b_i$ bits of the `q a` query's answer block 0 are zero; and the nonce is stored in the body as 4 bytes per grounded round, after the key and port for round 1, after the $q$ values for round 2 and after the $A$ words for round 3 (the body length already includes $4(\mathbf 1_{b_0>0}+\mathbf 1_{b_1>0}+\mathbf 1_{b_2>0})$ bytes). The stub stays 180 bytes, the link is still bytes 32–64 of answer block 0, and the query is unchanged: $x_i$ enters the query only through the stub digest $d_i$ it produces. The changes needed in the logged design are: set $b=(7,7,7)$ (the reference test sets $b=0$); skip the 4-byte nonces when the slot's body parser reads the body ([approval_lib.cpp](../../code/systems/logged-design/chain/node/approval_lib.cpp)); read $x_i$ in the slot's check and add it to the digest call number, with the $g2^{36}$ term of round 1 as now ([approval_slot.h](../../code/systems/logged-design/chain/node/approval_slot.h)); and test the grinding bits in the validator's `approvalCoins`, refusing with `vderive` unless the low $b_i$ bits of the first 4 bytes of answer block 0 are zero, as `groupCoins` does ([approval.h](../../code/systems/logged-design/chain/validator/proofs/approval.h), [group.h](../../code/systems/logged-design/chain/validator/proofs/group.h)). The validator need not test the nonce bound, as for the group proof, though $x_i$ is visible in the body.

The expected cost is $2^{g_1}+2^{g_2}+2^{g_3}$ trials per approval proof: 384 trials for 7 bits in all three rounds, about 140 $\mu$s at the 363–364 ns a trial of [approval_grind.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/approval_grind/approval_grind.out). A trial is one $H_{\mathrm{dg}}$ call (one Keccak-p12 permutation, 135 ns) and one BLAKE2b compression of the query's final block (225 ns), which holds $d_i$ in all three rounds so the query's chaining blocks are fixed during a search; the reference prover's loop is scalar, unlike the merge prover's vectorized search at 25.9 ns a candidate ([the grinding benchmark](../../code/systems/logged-ledger-theorems-stages/grinding/grind.out)). At the prover's cap $x_i<2^{b_i+11}$ the worst case is $3\cdot2^{18}$ trials, about 286 ms. Beyond 7 bits the merge proof's round 7 and round 6 cap $\hat\varepsilon$ and $b$, so there is no further gain.

**Named leaf or whole ledger.** Theorem 1 extracts the leaf named by the efficient rule that the experiment uses. The ledger's classical safety proof (Theorem A of [the main page](../systems/logged-ledger-theorems.md)) selects all groups for supply; for theft it goes to the named bundle, or the first mined bundle that shows a nullifier of one of the entry's real inputs, and there selects the untouched approval proofs and recalls the others. This rule selects a set of leaves, not one. The logged theorem's open problem "Naming the leaf" is about naming a leaf with no witness; here the issue is different: the safety event does not name a single leaf. So the per-leaf bound below is for any efficient rule fixed in advance (for example, the first leaf on the path, or the leaf of a named slot), and the whole-block and whole-ledger figures are union bounds over all leaves or views. In those, the optimized per-leaf bound is multiplied by the number of leaves or views, and the block proof's reader error is paid once per block or once per view; the stated evaluation instead gave each leaf slack $\delta/N$. The block union bound uses $N=2^{18}$ leaves; this is conservative, since a block proof has at most $2^{13}$ items ([the design](../systems/logged-design.md)) and so at most $2^{14}$ leaves, and the largest shape holds about 1,170 groups with approvals at $K=256$. The whole-ledger bound uses the cap $N^*=2^{46}$ of [the main page](../systems/logged-ledger-theorems.md) on slots, groups, approval proofs and items in all views, and also at most $T$ leaves and views: $T$ bounds the main line together with one decoding, each item takes at least one step to decode, and each view has at least one item, so the list of views holds at most $T$ items. The factor is therefore $\min(N^*,T)$, which is $T$ at the crossings below since $T<2^{46}$. The $N=2^{14}$ crossings are also given below.

**The long challenge.** The cell that holds $A$ is about 478 kB at $j=35$ (492 kB at $j=36$). It may be split into blocks $G(z,1),G(z,2),\ldots$, and the time model counts one step per block, so the size is allowed. But deriving $A$ as the answer to a single point $z$ from $G$ is an assumption: hashing $z$ first would need an indifferentiability argument, like Theorem 4 of Zhandry, which the logged theorem does not include. [The logged theorem](logged-pcd-quantum-bound.md) lists this as the open problem "The long challenge". Our $A$ is a full-rank uniform matrix, not a low-rank one, so the other open problem there ("low-rank matrix in place of $a$") does not arise.

## 5. The numbers

The scripts [second_stage.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/second_stage.py) and [second_stage_opt.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/second_stage_opt.py) evaluate the bound, [grinding.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/grinding.py) the approval-proof grinding variants, [s2_format.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/s2_format.py) the modified proof's message, Check, body, log and challenge sizes, and [depth_study.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/depth_study.py) how the per-leaf bound varies with the forest's depth; their outputs are [second_stage.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/second_stage.out), [second_stage_opt.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/second_stage_opt.out), [grinding.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/grinding.out), [s2_format.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/s2_format.out) and [depth_study.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/depth_study.out). The benchmark [approval_grind.sh](../../code/quantum-proofs/logged-second-stage-quantum-bound/approval_grind/approval_grind.sh) times a grinding trial against the reference approval prover, and its output is [approval_grind.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/approval_grind/approval_grind.out). The first evaluates Theorem 1 at its stated choices $\tau_0=\delta/(7\Lambda^2)$, $\zeta=\delta/3$, $\zeta'=\delta/(3d)$, $\delta=2^{-3}$; the second optimizes $\tau_0$, $C$ and $\zeta'$ for each case and width. Times in the *extractor* and *reductions* columns are in units of $T$, one run of the experiment; the *stages* columns are absolute call counts, $t_1=\text{first}\cdot T$ and $t_2=\text{second}\cdot T$, the first and second stages of the hash games in Hash. For example, at the stated choices and $q=2^{60}$ supply the extractor is $2^{108.80}T$, which is $2^{168.80}$ calls, and the reductions are $2^{113.28}T=2^{173.28}$; the stages are $2^{173.2}$ and $2^{169.1}$.

The per-leaf bound at the stated choices (one named leaf, depth 16, $\delta=2^{-3}$, with $\kappa'$):

| Case | $q$ | main | $\kappa'$ | digests $1/\delta$ | names $1/\delta$ | sponge $\delta$ | stages $t_1,t_2$ |
| --- | --: | --: | --: | --: | --: | --: | --: |
| supply | $2^{60}$ | 0.00327 | $2^{-11.0}$ | 534.2 / 537.2 | 264.9 / 267.9 | 538.1 | $2^{173.2}$, $2^{169.1}$ |
| supply | $2^{62}$ | 0.0523 | $2^{-7.0}$ | 549.2 / 552.2 | 274.4 / 277.4 | 553.2 | $2^{178.2}$, $2^{174.4}$ |
| supply | $2^{64}$ | 0.8366 | $2^{-3.0}$ | 573.2 / 576.2 | 285.8 / 288.8 | 577.0 | $2^{186.2}$, $2^{181.7}$ |
| theft | $2^{60}$ | 0.0976 | $2^{-11.0}$ | 549.2 / 552.2 | 273.0 / 276.0 | 553.1 | $2^{178.2}$, $2^{174.0}$ |
| theft | $2^{62}$ | 1.561 | $2^{-7.0}$ | 573.2 / 576.2 | 284.7 / 287.7 | 577.0 | $2^{186.2}$, $2^{181.6}$ |
| theft | $2^{64}$ | 24.98 | $2^{-3.0}$ | 597.2 / 600.2 | 296.7 / 299.7 | 601.0 | $2^{194.2}$, $2^{189.6}$ |

The *digests* column is the width (in bits) at which the digest and collision terms equal 1 and $\delta=2^{-3}$, with the sponge as the yardstick; the *names* column is the same for the name hash; the *sponge* column is the digest width at which the sponge term alone equals $\delta$. The main term reaches $1/2$ at $q=2^{63.63}$ for supply and $2^{61.18}$ for theft; with $\kappa'$, at $2^{63.53}$ and $2^{61.18}$. At the stated choices with 576/272, the whole per-leaf bound reaches $1/2$ at $2^{61.24}$ for supply and $2^{59.52}$ for theft (and 1 at $2^{61.50}$ and $2^{59.76}$), because the 272-bit names then limit. With the design's 480/255, the stated per-leaf bound reaches $1/2$ at $2^{50.59}$ for supply and $2^{49.09}$ for theft. Wider hashes move the stated per-leaf $1/2$ thresholds:

| Widths (digests/names) | supply $1/2$ | supply 1 | theft $1/2$ | theft 1 |
| --- | --: | --: | --: | --: |
| 576/272 | $2^{61.24}$ | $2^{61.50}$ | $2^{59.52}$ | $2^{59.76}$ |
| 576/288 | $2^{63.30}$ | $2^{63.82}$ | $2^{60.96}$ | $2^{61.56}$ |
| 600/288 | $2^{63.30}$ | $2^{63.83}$ | $2^{60.96}$ | $2^{61.56}$ |
| 576/320 | $2^{63.32}$ | $2^{63.87}$ | $2^{60.97}$ | $2^{61.57}$ |

So 288-bit names bring the stated per-leaf threshold close to the main term's.

**Optimizing the free parameters.** In Theorem 1, $\zeta$ appears only in the additive term $+\zeta$, and the Hash terms depend on $\zeta'$ with $0<\zeta'\le\zeta$, so the optimum has $\zeta=\zeta'$. Writing $z=\zeta=\zeta'$, the exact bound without the block proof's reader error (which is added afterwards) is

```math
E(q;\tau_0,C,z)=1.03\Lambda^2(\hat\varepsilon+2\tau_0)+(d+1)z+d\Big(\Big(\frac34\Big)^C+\frac{2}{|K|-2}\Big)+\text{digests}+\text{names},
```

where the digests and names are the two Hash terms evaluated at the times from `times` with extractor and reduction accuracy $z$. At the stated choices the exact bound plus $\kappa'$ differs from `second_stage.py`'s total by 0.001071 at 576/272 (the script replaces the exact additive $2\cdot1.03\delta/7+\zeta+d\zeta'+d(3/4)^C=0.12393$ by $\delta=0.125$); at 480/255 the hash term dominates and the difference is below display precision. `second_stage_opt.py` searches a grid in $\log_2\tau_0$ (step 2 over $[-180,-30]$) and $\log_2 z$ (step 1 over $[-60,0]$), finds the best integer $C$ by golden-section search, and refines $\log_2\tau_0$, $\log_2 z$ and $C$ by coordinate and box search.

The optimized per-leaf total (with $\kappa'$) at $q=2^{60}$, $2^{62}$ and $2^{64}$:

| Widths | supply $2^{60}$ | supply $2^{62}$ | supply $2^{64}$ | theft $2^{60}$ | theft $2^{62}$ | theft $2^{64}$ |
| --- | --: | --: | --: | --: | --: | --: |
| 480/255 | 101 | $2.04\times10^{3}$ | $5.60\times10^{4}$ | $1.24\times10^{3}$ | $3.37\times10^{4}$ | $9.38\times10^{5}$ |
| 576/272 | 0.0405 | 0.617 | 9.34 | 0.431 | 6.85 | 109 |
| 576/288 | 0.00693 | 0.0802 | 1.13 | 0.116 | 1.71 | 26.8 |
| 600/288 | 0.00444 | 0.0689 | 1.09 | 0.105 | 1.67 | 26.7 |

For comparison, the stated totals at $q=2^{60}$ and $2^{64}$ are 0.136 and $1.45\times10^4$ (supply) and 2.24 and $3.1\times10^7$ (theft) for 576/272, and $3.89\times10^{16}$ and $1.99\times10^{28}$ (supply) and $1.24\times10^{21}$ and $3.24\times10^{35}$ (theft) for 480/255.

The optimal parameters and breakdown at $q=2^{60}$ (*additive* is the first three terms of $E$, before the hash terms; *digests* and *names* are the two Hash terms):

| Case | Widths | $\log_2\tau_0$ | $C$ | $\log_2\zeta'$ | additive | digests | names | $t_1$ |
| --- | --- | --: | --: | --: | --: | --: | --: | --: |
| supply | 576/272 | $-128.69$ | 36 | $-16.31$ | 0.02397 | $1.012\times10^{-4}$ | 0.01592 | $2^{182.3}$ |
| supply | 576/288 | $-132.25$ | 48 | $-14.00$ | 0.006013 | $4.183\times10^{-4}$ | $9.808\times10^{-6}$ | $2^{183.0}$ |
| supply | 600/288 | $-134.44$ | 52 | $-17.00$ | 0.003774 | $1.303\times10^{-5}$ | $1.669\times10^{-4}$ | $2^{189.3}$ |
| theft | 576/272 | $-125.38$ | 36 | $-15.00$ | 0.2972 | $1.534\times10^{-4}$ | 0.1330 | $2^{182.5}$ |
| theft | 576/288 | $-129.69$ | 51 | $-11.25$ | 0.1146 | $8.921\times10^{-4}$ | $3.636\times10^{-4}$ | $2^{183.4}$ |
| theft | 600/288 | $-130.94$ | 51 | $-15.75$ | 0.1021 | $1.104\times10^{-4}$ | $1.979\times10^{-3}$ | $2^{190.3}$ |

For 480/255 the optimizer sets $z=1$ ($C=3$ supply, $C=1$ theft); the additive and digest terms are then tens to hundreds, and the total at $q=2^{60}$ is 101 (supply) and $1.24\times10^3$ (theft). At 576/272 the optimized name term at $q=2^{60}$ is 0.016 for supply and 0.133 for theft; the 272-bit names still matter, and the additive term carries most of the rest. The optimized per-leaf thresholds are:

| Widths (digests/names) | supply $1/2$ | supply 1 | theft $1/2$ | theft 1 |
| --- | --: | --: | --: | --: |
| 480/255 | $2^{52.46}$ | $2^{53.48}$ | $2^{50.96}$ | $2^{52.03}$ |
| 576/272 | $2^{61.84}$ | $2^{62.35}$ | $2^{60.11}$ | $2^{60.61}$ |
| 576/288 | $2^{63.39}$ | $2^{63.91}$ | $2^{61.09}$ | $2^{61.61}$ |
| 600/288 | $2^{63.43}$ | $2^{63.94}$ | $2^{61.13}$ | $2^{61.63}$ |
| 576/320 | $2^{63.42}$ | $2^{63.95}$ | $2^{61.10}$ | $2^{61.62}$ |

Optimization gains about 0.6 bits for 576/272, 0.1–0.2 bits for the wider names, and about 1.9 bits for 480/255, which is still far below the main term. The optimized bound at $q=2^{60}$ reaches 0.20 with 533.7-bit digests and 272-bit names for supply (533.4-bit digests with 288-bit names), and with 555.2-bit digests and 288-bit names for theft; with 272-bit names theft cannot reach 0.20 even with unlimited digests (the minimum is 0.430). At $q=2^{64}$ the main term alone is 0.837 (supply) and 25.0 (theft), so no widths reach 0.20.

**The depth.** The forest's depth is at most 16 (Rule 5 of the design allows at most 15 ancestors). In Theorem 1 the depth enters in three places: in $\Lambda=2q+\sqrt{r(d+1)}$, which changes the main term by $2^{-57.1}$ relative at $q=2^{60}$ from $d=1$ to $d=16$ (the main term is 0.003268 for supply and 0.09757 for theft at every $d$); in the additive terms $(d+1)z+d((3/4)^C+2/(|K|-2))$, which are linear in $d$; and in the Hash terms, which carry $d+1$ in their coefficients and are evaluated at the reductions' accuracy $\zeta'$. At the stated choices $\zeta'=\delta/(3d)$, so the reductions slow as $d$ grows; at the optimized choices $\zeta'$ stays near $2^{-16}$ for supply and $2^{-15}$ for theft, so the extractor and the reductions hardly move: at $q=2^{60}$ with 576/272 supply the extractor is $2^{121.78}T$ at $d=1$, $2^{122.46}T$ at $d=8$ and $2^{122.25}T$ at $d=16$, and the first hash stage at $d=16$ is $2^{122.25}T$. The depth cost at the optimum is the additive and name terms: at $q=2^{60}$ the optimized total with 576/272 rises from 0.0177 at $d=1$ to 0.0311 at $d=8$ and 0.0405 at $d=16$ (supply), and from 0.240 to 0.354 and 0.431 (theft); with 576/288 from 0.00481 to 0.00601 and 0.00693 (supply) and 0.104 to 0.111 and 0.116 (theft); with 480/255 from 33.5 to 71.2 and 101 (supply) and 517 to 954 and 1,240 (theft). The optimized $1/2$ crossings in $q$:

| Case | Widths | $d=1$ | 2 | 4 | 8 | 12 | 16 | 64 |
| --- | --- | --: | --: | --: | --: | --: | --: | --: |
| supply | 576/272 | $2^{62.45}$ | $2^{62.34}$ | $2^{62.20}$ | $2^{62.04}$ | $2^{61.93}$ | $2^{61.84}$ | $2^{61.41}$ |
| supply | 576/288 | $2^{63.47}$ | $2^{63.46}$ | $2^{63.45}$ | $2^{63.43}$ | $2^{63.41}$ | $2^{63.39}$ | $2^{63.29}$ |
| supply | 480/255 | $2^{55.06}$ | $2^{54.52}$ | $2^{53.87}$ | $2^{53.19}$ | $2^{52.88}$ | $2^{52.46}$ | $2^{50.97}$ |
| theft | 576/272 | $2^{60.53}$ | $2^{60.46}$ | $2^{60.37}$ | $2^{60.25}$ | $2^{60.17}$ | $2^{60.11}$ | $2^{59.77}$ |
| theft | 576/288 | $2^{61.14}$ | $2^{61.14}$ | $2^{61.13}$ | $2^{61.11}$ | $2^{61.10}$ | $2^{61.09}$ | $2^{61.02}$ |
| theft | 480/255 | $2^{53.53}$ | $2^{52.99}$ | $2^{52.35}$ | $2^{51.68}$ | $2^{51.38}$ | $2^{50.96}$ | $2^{49.49}$ |

So the design's cap of 16 costs 0.61 bits for supply at 576/272 and 0.42 for theft against depth 1, and 2.6 bits at 480/255; a tighter cap of 8 would recover 0.20 and 0.14 bits at 576/272 and 0.73 and 0.72 at 480/255. With 288-bit names the depth cost is 0.08 bits (supply) and 0.05 (theft), because the additive term then dominates. Beyond the cap the bound is nearly depth-free: at $d=64$ the supply 576/272 crossing is $2^{61.41}$ and the total at $q=2^{60}$ is 0.0733, and at $d=1024$ the total is 0.279. The stated choices show the depth dependence more sharply because $\zeta'=\delta/(3d)$: at $q=2^{60}$ with 576/272 the total rises from 0.128 at $d=1$ to 0.135 at $d=16$ and 0.639 at $d=1024$ for supply, and from 0.455 to 2.24 and 125 for theft, where the name term (which scales with $(d+1)\nu$) dominates; with 480/255 it rises from $3.3\times10^{11}$ to $3.9\times10^{16}$ and $1.8\times10^{25}$ for supply, where the digest term dominates because the reductions slow as $\zeta'$ shrinks. [depth_study.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/depth_study.py) computes these figures and its output is [depth_study.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/depth_study.out).

The whole-block union bound ($N=2^{18}$ leaves, optimized per-leaf bound times $N$, reader error once; no extra $\delta$):

| Case | $q$ | main only | 576/272 | 480/255 |
| --- | --: | --: | --: | --: |
| supply | $2^{50}$ | 0.000817 | 0.3395 | $2.383\times10^{4}$ |
| supply | $2^{55}$ | 0.8366 | 18.97 | $6.651\times10^{5}$ |
| supply | $2^{60}$ | 857 | $1.048\times10^{4}$ | $2.659\times10^{7}$ |
| theft | $2^{50}$ | 0.02439 | 0.9683 | $6.745\times10^{4}$ |
| theft | $2^{55}$ | 24.98 | 129.3 | $1.758\times10^{6}$ |
| theft | $2^{60}$ | $2.56\times10^{4}$ | $1.128\times10^{5}$ | $3.25\times10^{8}$ |

The *main only* column is $N$ times the main term plus $\kappa'$, with no $\delta$; the stated evaluation added $\delta$ once to the union bound (and evaluated the times at per-leaf slack $\delta/N$). With 576/272 the optimized whole-block bound reaches $1/2$ at $2^{50.56}$ supply and $2^{49.14}$ theft (stated: $2^{48.79}$ and $2^{47.40}$); with 480/255 it reaches $1/2$ at $2^{34.57}$ and $2^{33.18}$ (stated: $2^{32.79}$ and $2^{31.40}$). The main-only $1/2$ crossings are $2^{54.63}$ supply and $2^{52.18}$ theft without $\delta$ (stated with $\delta$: $2^{54.42}$ and $2^{51.97}$). With the design's cap of $N=2^{14}$ leaves, the main-only crossings are $2^{56.63}$ and $2^{54.18}$, and 576/272 gives $2^{54.13}$ and $2^{52.48}$ (stated: $2^{52.59}$ and $2^{51.17}$; 480/255: $2^{38.42}$ and $2^{37.02}$). So the conservative $N=2^{18}$ costs about 2 bits in $q$ for the main term and about 3.5 bits for 576/272.

The whole-ledger union bound ($\min(N^*,T)$ views, optimized per-view bound times that number, reader error once per view; no extra $\delta$):

| Case | main only | with $\kappa'$ per view | 576/272 |
| --- | --: | --: | --: |
| supply | $2^{42.42}$ | $2^{42.35}$ | $2^{34.60}$ |
| theft | $2^{40.79}$ | $2^{40.78}$ | $2^{33.92}$ |

These are the optimized crossings; the stated evaluation, with per-leaf slack $\delta/N$ for $N=\min(N^*,T)$ and $\delta$ added once, gave $2^{42.28}$ and $2^{42.21}$ (supply), $2^{40.65}$ and $2^{40.65}$ (theft), and $2^{33.79}$ and $2^{33.00}$ for 576/272 (the main-only figures there include $\delta$). The optimized 576/272 whole-ledger crossing is dominated by the additive term, not the main term: at supply $q=2^{34.60}$ the optimizer chooses $\tau_0=2^{-109.75}$, $C=115$, $\zeta'=2^{-40.56}$, the extractor is $2^{139.1}T$, the first hash stage $2^{139.1}T$, and the second $2^{133.9}T$; the additive term is $1.57\times10^{-11}$ per view (main $1.7\times10^{-18}$), the digest term $3.48\times10^{-12}$ and the name term $2.1\times10^{-23}$; times $T$ these are 0.409, 0.091, $6\times10^{-13}$ and block $7\times10^{-9}$, total 0.5. At theft $q=2^{33.92}$ the total is 0.5, with additive 0.431 and digests 0.069. At the main-only crossing $q=2^{42.42}$ supply the per-view digest term is $1.43\times10^{-9}$ and times $T$ it is $8.4\times10^3$, while the whole bound is $3.4\times10^4$; at theft $q=2^{40.79}$ they are $8.9\times10^{-10}$ times $T$ $1.7\times10^3$, and $8.6\times10^3$. The whole-ledger union bound is therefore not useful at the query sizes of interest; the per-leaf and single-block bounds are the meaningful figures.

**The honest work.** The time model counts the honest prover's work, because the reduction reruns it. A four-slot merge proof's honest prover does $2^{25.83}$ extra field multiplications, so a run of $T=2^{60}$ steps allows only $2^{34.2}$ merge proofs, and $T=2^{64}$ allows $2^{38.2}$. A full chain has at most $2^{31}$ block proofs ([the soundness page](../systems/logged-ledger-theorems-soundness.md)) and each block proof at most $2^{13}$ items ([the design](../systems/logged-design.md)), so at most $2^{44}$ merge proofs; at $2^{25.83}$ each, a full chain's merges cost $2^{69.8}$, more than $T=2^{60}$ or $2^{64}$. A single block has at most $2^{14}$ leaves and $2^{14}-1$ merges, which cost at most $2^{39.8}$, within $T=2^{60}$. So the per-leaf and single-block figures at $T=2^{60}$ are meaningful, but the whole-ledger figures at $q=2^{42.4}$ or $2^{34.6}$ for supply and $2^{40.8}$ or $2^{33.9}$ for theft assume less honest merge work than a full chain: at $T=2^{42.4}$ a run allows at most $2^{16.6}$ merge proofs, and at $T=2^{34.6}$ at most $2^{8.8}$. This is the same kind of limit as in the first stage: there a full chain filled to capacity needs $T>2^{67}$ ([the stages page](../systems/logged-ledger-theorems-stages.md)), and a full chain without mining needs about $2^{68}$ steps. Increasing $T$ from $2^{60}$ to $2^{70}$ adds about 30 bits to the digest widths (the collision term is cubic in $T$) and about 20 bits to the name widths (square in $T$); from $2^{60}$ to $2^{68}$, about 24 and 16 bits.

**Comparison with the first stage.** The first-stage table of [the stages page](../systems/logged-ledger-theorems-stages.md) reaches $1/2$ near $q=2^{63.7}$ for supply and $2^{60.7}$ for theft with the design's 480-bit digests and 255-bit names. Those are optimized values: the first-stage script [quantum_digits.py](../../code/systems/logged-ledger-theorems-stages/quantum_digits.py) searches over the free parameters of Theorem S9.6 (its $y,e,d_e,z,C,b_b,l,J,d_l,m_d$), and at $q=2^{60}$ the supply total is 0.00224, with main term 0.00186 and hash terms negligible at 512 bits in its reduction games. The second-stage figures above are optimized in the same way, over $\tau_0$, $C$ and $\zeta'$ of Theorem 1 of [the logged theorem](logged-pcd-quantum-bound.md); its reductions are slower (at $q=2^{60}$ supply the first hash stage is $2^{182.3}$, against about $2^{160.6}$ for the first-stage extractor's programs), and the design's 480-bit digests are then too few for the slower reductions. With the design's widths the optimized second-stage per-leaf bound at $q=2^{60}$ is still 101 for supply and $1.24\times10^3$ for theft, and it reaches $1/2$ only at $2^{52.46}$ and $2^{50.96}$, far worse than the first stage; with 576/272 it is 0.040 and 0.43 at $q=2^{60}$ and reaches $1/2$ at $2^{61.84}$ and $2^{60.11}$, about 2 bits below the first-stage supply threshold and 0.6 below theft, while 288-bit names bring it to $2^{63.39}$ and $2^{61.09}$, close to the main term's. The optimized per-leaf bound reaches 0.20 at $q=2^{60}$ only with about 534-bit digests (272-bit names) for supply or about 555-bit digests (288-bit names) for theft. The first-stage note's worked instance (Ligero, $\ell=2^{25}$, depth 64) also needed 576/272 to reach 0.20, so the second stage's need for wider hashes is not out of line with that instance, though it is worse than the first stage's ledger bound.

## 6. What is still open

- **The long challenge.** The matrix $A$ is assumed to be a single uniform answer of $G$ at the round-2 point, with the cell split into blocks. A derivation by hashing the point first would need indifferentiability, which is open in [the logged theorem](logged-pcd-quantum-bound.md).
- **Naming the leaf.** The per-leaf bound applies to a leaf named by an efficient rule. The ledger's safety argument needs a witness for some group or for the named bundle's approval proofs, and the classical selection rule selects a set. A proof of whole-ledger safety by this route needs either an efficient rule that names a failing leaf from the accepted event (then the per-leaf figures apply directly) or the union bound, which is much weaker. "Naming the leaf" is open in [the logged theorem](logged-pcd-quantum-bound.md).
- **One leaf, not a whole chain.** Theorem 2 of [the logged theorem](logged-pcd-quantum-bound.md), which extracts a whole accepted chain, needs nodes with efficient extractors that give a valid word meeting a predicate. S2' meets (N), not that stronger condition. The bound here is for one leaf.
- **The modified proof.** S2' changes the round-2 challenge, the round-3 symbol and the right chain of the merge proof; it must be implemented in the circuit, the log format and the verifier. The challenge cell grows to about 478 kB at $j=35$ ($2^{21.87}$ bits), but it is the oracle $G$'s answer, not part of the log or the body: the log entry, the round-3 query and the block proof's merge item each grow by 48 bytes with four slots (the entry's $y$ from 16 to 64 bytes), and are unchanged with one slot. The body grows by 15,552 bytes with four slots at $j=35$ (245,520 to 261,072) and by 1,008 bytes with one slot. The verifier's work grows to 53,638 $=2^{15.71}$ field multiplications with four slots at $j=35$. Check of a four-slot merge proof grows from 1,965 to 2,072 calls at $j=31$, which no longer fits its $64\times 31$ table, so the second-stage merge proofs need the $j=35$ tables at every capacity (2,183 calls against 2,240 cells). The $\lambda$ count is 768 elements, the design's round-2 weight block less $a_1$. [s2_format.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/s2_format.py) gives the counts.
- **Ideal hashes and oracle.** The hash terms are evaluated with an ideal sponge and ideal random functions, and $G$ is held in superposition. The figures are heuristic, as in [the logged theorem](logged-pcd-quantum-bound.md).
- **The block proof's reader.** The script uses the $\kappa$ of step 1 of S9, the error of reading the block proof from the oracle, paid once per leaf or once per view. The fixed-$G'$ reader bound (Se) is much smaller but is not the relevant error in the quantum reduction. The block proof's own parameters ($\varepsilon_{\mathrm s}=2^{-133}$, $N_g$, $p_0$) are taken from the stages page.
- **Grinding.** The theft figures use the approval proof's ungrounded round 2 ($\hat\varepsilon=2^{-125.4}$) and round 1 ($b=0$). Grinding all three approval rounds by 7 bits lifts theft to the supply figures ($\hat\varepsilon=2^{-130.3}$, $b=7$); 5 or 6 bits in all three rounds also reach $\hat\varepsilon=2^{-130.3}$ but leave $b=5$ or 6, and grinding rounds 2 and 3 only lowers $\hat\varepsilon$ but leaves $b=0$; grinding a single round does nothing. The expected cost is $2^{g_1}+2^{g_2}+2^{g_3}$ trials per approval proof, 384 trials (about 140 $\mu$s at 363–364 ns a trial) for 7 bits in all three rounds, and the worst case at the prover's cap $x_i<2^{b_i+11}$ is $3\cdot2^{18}$ trials, about 286 ms. The approval proof's queries have no nonce field, so grinding needs a format change, as the merge proof has: a 32-bit nonce in the low bits of the digest call number, 4 bytes per grounded round in the body, and a grinding-bit test in the validator's `approvalCoins`; the reference prover already has the machinery, and the changes needed in the logged design are listed above. Beyond 7 bits the merge proof's round 7 and round 6 cap $\hat\varepsilon$ and $b$. [grinding.py](../../code/quantum-proofs/logged-second-stage-quantum-bound/grinding.py) gives the variants and [approval_grind.out](../../code/quantum-proofs/logged-second-stage-quantum-bound/approval_grind/approval_grind.out) the trial cost.
