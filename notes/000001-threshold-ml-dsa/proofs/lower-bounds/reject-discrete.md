# The bound survives on the integers, and for key parts drawn like ML-DSA keys

*This file extends [the bound for local Gaussian nonces](reject-gauss.md) to distributions that can be sampled. It keeps that file's model, notation and numbered steps, and records only the changes. The symbols $`g`$, $`h`$, $`r`$, $`s`$, $`v`$, $`y`$, $`\delta`$, $`\zeta`$, $`\theta`$, $`\xi`$, $`\psi`$, $`\Delta`$, $`P`$ and $`S`$ are local to this file.*

Real Gaussians cannot be sampled, and ML-DSA keys are uniform on a short interval. The cost of about $`\exp(0.15 \cdot T^{1.5})`$ attempts (an attempt being one nonce paired with one challenge) does not rely on the continuous model.

Here the bound is proved on the integers for key parts with discrete Gaussian coefficients and for key parts distributed like an ML-DSA-65 key. A third theorem covers checked inputs for the first kind of key part, and a fourth covers checked inputs for the second kind, up to the signer counts where its square term stays below one. Each is a bound on proofs. All four also hold with a hidden commitment, where only the five polynomials on $`\mathbf{s}_1`$ are revealed; the counts there are much smaller and are given [below](#hidden-commitment). Consider $`T`$ signers, each of which draws its own discrete Gaussian piece of the nonce (the short part known to the signer that drew it). Let them run any test, local or joint, and suppose inputs are free. With all signers but one corrupt and the commitment opened, a key-free proof then needs the attempts of Table 1 for each pass.

No estimate of hardness enters the second proof. Because it fixes the distribution of each key part, the group's key is $`\sqrt{T}`$ times the width of a key of unmodified FIPS 204. Bounded parts that are narrower give smaller counts.

Both proofs start by adding real noise to the response. This cannot make a simulation worse, and it turns the response into a real vector with density bounded by a Gaussian. After that, one needs, at each response, a weight that favours the key parts under which that response is unlikely. The first proof puts this weight on a real centre from which the key part is drawn, and the second puts it on the key part itself.

## The model

Conditions 4 to 6 of the continuous model stay, with sums over integer responses in the place of integrals. So do condition 1, but for the matrix, and the independence in condition 2: all coefficients of all key parts and pieces are independent of each other and of $`\mathsf{pub}`$. Responses are read over the integers. In short, $`T`$ parties sign and all but one may be corrupt. The proof of security is key-free, so it must produce the honest party's accepted response without its key part. Inputs are free, so a corrupt party may pick any state it could hold after seeing the challenge. A *discrete Gaussian* of width $`s`$ gives the integer $`i`$ a chance proportional to $`\exp(-i^2/2s^2)`$. Three things change.

- The challenge matrix $`\mathbf{C}`$ has integer entries, and their squares sum to $`n\tau`$ exactly. It still stretches no vector by more than $`\tau`$.
- On polynomial $`m`$, party $`j`$'s piece has independent discrete Gaussian coefficients of width $`s_{jm} \ge 3`$, and $`\sum_j s_{jm}^2 \le \sigma_m^2`$. So a nonce narrower than $`\sigma_m`$ is covered too.
- Key parts have independent integer coefficients, of a kind that each theorem names.

When the commitment is opened, so that a pass reveals the responses on both $`\mathbf{s}_1`$ and $`\mathbf{s}_2`$, the total is $`\bar{n}`$ coefficients, 2,816 for ML-DSA-65. With a hidden commitment only the five polynomials of $`\mathbf{s}_1`$ are revealed, and $`\bar{n} = 1,280`$. The theorems, like those of the continuous case, limit key-free proofs under free inputs and break no scheme.

| Attempts at least | $`T = 9`$ | $`T = 13`$ | $`T = 17`$ | Evidence |
|-|-|-|-|-|
| hard key parts, real Gaussian | 66 | 1,500 | 60,000 | Lean |
| hard key parts, discrete Gaussian | 44 | 740 | 20,000 | Lean |
| key parts uniform on $`[-4, 4]`$ | 40 | 580 | 12,000 | Lean |
| discrete Gaussian of the same deviation, 2.58 | 328 | 24,600 | 3,890,000 | computed |

**Table 1.** Error $`2^{-64}`$, opened commitment, width 24,500 on the $`\mathbf{s}_2`$ block, any distribution of challenges. The width on the $`\mathbf{s}_1`$ block is 124,000, except in the third row, which allows any width up to $`2^{19}`$. The last row is Theorem 1 at $`K = 8`$ and $`\varsigma = 0.7`$, with each polynomial's share of the shift as its weight. The widths are premises. The first two rows judge the hardness of key parts by [an estimate](reject-gauss.md#from-hard-key-parts-to-b_0).<sup>estimated</sup> All rows are also [computed](../../code/calc/bounds/reject-discrete.py).

## Noise on the response

Fix the data and a play in which $`j`$ is honest, and average over the other parties as in step 1 of the continuous proof. Now add independent real Gaussian noise of variance $`v_{jm} - s_{jm}^2`$ to each coefficient of the response, where

```math
v_{jm} = \max\Big(s_{jm}^2 + 9, \frac{8\sigma_m^2}{27T}\Big).
```

The same noise acts on $`F_\mathbf{u}`$, on $`G`$ and on the error's integrand. Minkowski's inequality keeps $`\lvert\sqrt{F_\mathbf{u}} - \sqrt{G}\rvert \le \sqrt{e_\mathbf{u}}`$, and all masses stay. Completing the square turns the noisy density of one coefficient into a real Gaussian of variance $`v = v_{jm}`$ times the ratio of $`\theta_{s'}(a)/s'`$ to $`\theta_s(0)/s`$. Here $`\theta_s(a) = \sum_i \exp(-(i - a)^2/2s^2)`$ is a sum over the integers, $`s = s_{jm}`$, and $`s'^2 = s^2(v - s^2)/v`$ is at least 4.5, since $`s \ge 3`$ and $`v - s^2 \ge 9`$. By Poisson summation that ratio is at most $`1 + 2^{-112}`$. So $`F_\mathbf{u}(\mathbf{z}) \le Me^{\bar{n}/2^{112}}\phi(\mathbf{z})e^{\langle\mathbf{a}, \mathbf{u}\rangle}`$, where $`\phi`$ is the Gaussian density of variances $`v_{jm}`$ and $`\mathbf{a}_m = \mathbf{C}^\top\mathbf{z}_m/v_{jm}`$.

The second entry of the maximum widens narrow pieces, which keeps all later corrections small whatever the split. It costs nothing. A widened piece has $`Tv_{jm}/\sigma_m^2 = 8/27 \lt 1/e`$, so $`\hat\alpha_{jm} \le \exp(\alpha'_{jm} - 1)`$ holds in both cases, for $`\hat\alpha_{jm} = Tv_{jm}/\sigma_m^2`$ and $`\alpha'_{jm} = T(s_{jm}^2 + 9)/\sigma_m^2`$. That is all step 6 needs, since the $`\alpha'_{jm}`$ have mean at most $`1 + 9T/\sigma_m^2`$ over the parties. Theorem 3 below instead takes the second entry as $`\lambda\sigma_m^2/T`$ for a free $`\lambda \gt 0`$; the Poisson summation step above needs only $`v_{jm} - s_{jm}^2 \ge 9`$, which holds for every $`\lambda`$.

## Discrete Gaussian key parts

Let the key part have width $`\rho_{jm} \ge \rho_0`$. Choose $`\varsigma \ge 1/2`$ with $`2\varsigma^2 \le \rho_0^2`$ and $`14T\varsigma^2\tau^2 \le \sigma_m^2`$, and let condition 7 hold with $`\rho_{jm}^2 - \varsigma^2`$ in the place of $`\rho_{jm}^2`$. As before, $`\varepsilon`$ is the error, $`p`$ the chance of a pass and $`K \gt 0`$ a cut-off, which fixes $`L`$ and $`V`$, while the weights fix $`\Gamma`$. With $`r = e^{-2\pi^2\varsigma^2}`$, put

```math
x = \sqrt{\varepsilon}\big(1 + \sqrt{Ve^{2.1\bar{n}r}}\big), \qquad
\Delta = 13r\varsigma^2\sqrt{\frac{\bar{n}}{\rho_0^2 - \varsigma^2}}, \qquad
\xi = T(1.7n\tau\varsigma^2 + 7)\sum_m\sigma_m^{-2} + \frac{\bar{n}}{2^{112}}.
```

**Theorem 1.** If $`\Delta \lt K`$, $`x \lt 1`$ and $`0 \le \kappa \le \min(3/2, L(1 - \Delta/K)\sqrt{\Gamma T}b_0)`$, then $`p \le \big(e^{\xi - \kappa}/(1 - x)^2\big)^T`$.<sup>[Lean](../../lean/LowerBounds/Reject/Discrete/Main.lean)</sup>

**Draw the key in two steps.** Draw a real centre $`\bar{\mathbf{u}}`$ with Gaussian coefficients of variance $`\rho_{jm}^2 - \varsigma^2`$, and then an integer vector from the discrete Gaussian of width $`\varsigma`$ around $`\bar{\mathbf{u}}`$. Since $`\theta_\varsigma(a)`$ lies within a factor $`1 \pm 2.015r`$ of $`\varsigma\sqrt{2\pi}`$, this draw gives each integer vector at most $`e^{2.1\bar{n}r}`$ times its true chance. The condition $`2\varsigma^2 \le \rho_0^2`$ bounds the normalising sum $`\theta_\rho(0)`$ here. Let $`\chi^2 = \sum_i(\rho_{jm}^2 - \varsigma^2)a_i^2`$, the variance of $`\langle\mathbf{a}, \bar{\mathbf{u}}\rangle`$. Put the weight $`W`$ of step 2 on the centre, through the standard normal $`Y = -\langle\mathbf{a}, \bar{\mathbf{u}}\rangle/\chi`$. Cauchy and Schwarz then bound the weighted error with $`Ve^{2.1\bar{n}r}`$ in the place of $`V`$.

**The integer step moves little.** For one coefficient, the mean of $`e^{\zeta u}`$ around the centre $`\bar{u}`$ is $`e^{\zeta\bar{u} + \zeta^2\varsigma^2/2}\theta_\varsigma(\bar{u} + \zeta\varsigma^2)/\theta_\varsigma(\bar{u})`$. Term $`i`$ of Poisson's series moves at rate $`2\pi i`$ with the centre, which bounds the last ratio by $`e^{13r\varsigma^2\lvert\zeta\rvert}`$. Take $`\zeta = a_i/2`$, multiply over coefficients, and use $`\sum\lvert a_i\rvert \le \chi\sqrt{\bar{n}/(\rho_0^2 - \varsigma^2)}`$. Where $`W \gt 0`$ we have $`Y \gt K`$, so the mean of $`e^{\langle\mathbf{a}, \mathbf{u}\rangle/2}`$ is at most $`\exp(-\chi(1 - \Delta/K)Y/2 + \varsigma^2\lVert\mathbf{a}\rVert^2/8)`$.

**The rest.** Step 3 applies with $`L(1 - \Delta/K)`$ for $`L`$. Hölder's inequality with exponents $`2/\kappa`$ and $`2/(2 - \kappa)`$ separates $`\chi^{-\kappa}`$ from $`e^{\varsigma^2\lVert\mathbf{a}\rVert^2/4}`$. Step 4 bounds the first, with $`\rho_{jm}^2 - \varsigma^2`$ and $`v_{jm}`$ as the variances of key part and piece, and an eigenbasis bounds the second by $`\exp(\sum_m n\tau\varsigma^2/2v_{jm})`$, which the widening bounds by the first part of $`\xi`$. The conditions $`14T\varsigma^2\tau^2 \le \sigma_m^2`$ and $`\kappa \le 3/2`$ and the exact sum $`n\tau`$ keep this product finite and small. Steps 5 and 6 end the proof, and the 9 added to each variance gives the term with 7, which is $`9\kappa/2 \le 6.75`$ rounded up. $`\square`$

For the second row of Table 1 each party's key part has one width on each block. We ask that both are at least 1.41 and that the two form a hard pair by the estimate of hardness.<sup>estimated</sup> We take $`\varsigma = 0.7`$ and $`K = 7.9`$. Then $`r = 6.3 \cdot 10^{-5}`$, $`e^{2.1\bar{n}r} = 1.45`$ and $`\Delta = 0.017`$. The line that supports the hard pairs at $`(\rho_2, \rho_1) = (1.41, 6.3)`$ forces $`\rho_2 \ge 1.63`$ when $`\rho_1 \le 5`$, and $`\rho_2 \ge 2.56`$ when $`\rho_1 \le 2.5`$. With the range $`\rho_1 \ge 5`$ this makes three cases, and they give $`b_0 \ge 0.01853`$, against 0.02028 on the reals. Nearly all of the loss is the 0.49 taken from $`1.41^2`$. The power $`T^{1.5}`$ holds up to $`T = 106`$, where $`\kappa`$ reaches $`3/2`$.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

## Key parts drawn like ML-DSA keys

A bounded key has no Gaussian centre, so we tilt it directly. Let $`\mathcal{M}(\zeta) = \mathbb{E}e^{\zeta u}`$ for one coefficient. Say that its distribution *tilts well* with constants $`\rho`$ and $`\delta`$ if some function $`g`$ satisfies, for all real $`\zeta`$ and $`h`$,

```math
\mathcal{M}(\zeta + h) \le \mathcal{M}(\zeta)e^{hg(\zeta) + \rho^2h^2/2}, \qquad \zeta g(\zeta) \ge \max\big(0, \rho^2\zeta^2 - \delta\rho^4\zeta^4\big).
```

One may read $`g(\zeta)`$ as the mean after reweighting by $`e^{\zeta u}`$, although the definition requires only some function satisfying the two inequalities. Under that reading, the first inequality holds when no such reweighting pushes the variance above $`\rho^2`$, and the second states that this mean agrees with a Gaussian's up to a cubic term.

**Lemma.** Let $`\eta \ge 1`$ be an integer, and let $`u`$ be uniform on $`\{-\eta, \dots, \eta\}`$. Then $`u`$ tilts well with

```math
\rho^2 = \frac{\eta(\eta+1)}{3}, \qquad
\delta = \frac{(\eta + 1/2)^4 - (1/2)^4}{45\rho^4}.
```

For $`\eta = 4`$ this is $`\rho^2 = 20/3`$ and $`\delta = 0.205`$.<sup>[Lean](../../lean/LowerBounds/Reject/Discrete/Main.lean)</sup>

**Proof.** Put $`a = \eta + 1/2`$. Then $`\mathcal{M}(\zeta) = \sinh(a\zeta)/((2\eta+1)\sinh(\zeta/2))`$, and $`v = (\ln\mathcal{M})''`$ is

```math
v(\zeta) = \frac14\operatorname{csch}^2(\zeta/2) - a^2\operatorname{csch}^2(a\zeta).
```

At zero, $`v(0) = a^2/3 - 1/12 = \rho^2`$. Since $`v'(\zeta) = 2a^3\varphi(a\zeta) - \frac14\varphi(\zeta/2)`$ with $`\varphi(x) = \operatorname{csch}^2x\coth x`$, putting $`\zeta = 2x`$ gives $`v'(2x) = \frac14x^{-3}(\psi(2ax) - \psi(x))`$, where $`\psi(x) = x^3\cosh x/\sinh^3x`$. And $`\psi`$ decreases: $`\psi'/\psi = -F(x)`$ with $`F(x) = 3\coth x - 3/x - \tanh x = 2[(\cosh y + 2)/\sinh y - 3/y]`$ for $`y = 2x`$, while $`H(y) = y(\cosh y + 2) - 3\sinh y`$ has $`H(0) = H'(0) = H''(0) = 0`$ and $`H'''(y) = y\sinh y \ge 0`$. Hence $`v`$ decreases, and $`v(\zeta) \le \rho^2`$.

For the other side, the Laurent series $`\operatorname{csch}^2x = x^{-2} - 1/3 + x^2/15 - 2x^4/189 + \cdots`$ alternates with decreasing terms for $`0 \lt x \le \sqrt5 \lt \pi`$. So $`\operatorname{csch}^2x \le x^{-2} - 1/3 + x^2/15`$ there, and $`\operatorname{csch}^2x \ge x^{-2} - 1/3 + x^2/15 - 2x^4/189`$ for $`x \le 1/\sqrt2`$. Apply the first to $`a\zeta`$ and the second to $`\zeta/2`$; this gives

```math
v(\zeta) \ge \rho^2 - c\zeta^2 - \zeta^4/6048 \ge \rho^2 - c\zeta^2, \qquad c = a^4/15 - 1/240.
```

This uses $`a\zeta \le \sqrt5`$ and $`\zeta/2 \le 1/\sqrt2`$, which hold when $`\zeta^2 \le \rho^2/c`$, because $`a^2\rho^2/c = 5a^2/(a^2 + 1/4) \le 5`$ and $`\rho^2/(4c) = 5/(4a^2 + 1) \le 1/2`$. For $`\zeta^2 \gt \rho^2/c`$ the bound is trivial since $`v \ge 0`$. Thus $`v \ge \rho^2 - c\zeta^2`$ for all $`\zeta`$. Integrating $`g(\zeta) = \int_0^\zeta v`$ gives $`\ln\mathcal{M}(\zeta+h) - \ln\mathcal{M}(\zeta) - hg(\zeta) = \int_0^h (h-t)v(\zeta+t)\,dt \le \rho^2h^2/2`$ and $`\zeta g(\zeta) = \zeta\int_0^\zeta v(t)\,dt \ge \rho^2\zeta^2 - \frac{c}{3}\zeta^4`$. With $`\delta = c/(3\rho^4) = (a^4 - 1/16)/(45\rho^4)`$ this is the lemma. $`\square`$

**Sum.** If independent $`u_i`$ tilt well with $`(\rho_i, \delta_i)`$, then $`\sum_i u_i`$ tilts well with $`\rho^2 = \sum_i\rho_i^2`$ and $`\delta\rho^4 = \sum_i\delta_i\rho_i^4`$. The functions $`\mathcal{M}`$ multiply, so $`g = \sum_i g_i`$ and the first inequality adds. For the second, $`\zeta g(\zeta) = \sum_i\zeta g_i(\zeta) \ge \sum_i\max(0, \rho_i^2\zeta^2 - \delta_i\rho_i^4\zeta^4) \ge \max(0, \rho^2\zeta^2 - \delta\rho^4\zeta^4)`$.

Let all coefficients on polynomial $`m`$ tilt well with $`\rho_m`$ and $`\delta`$. Put $`B_m = n\tau\rho_m^2/\sigma_m^2`$, take weights $`w_m \gt 0`$ that sum to 1, with $`2\tau w_m \lt n`$ and $`b_0^2 \le \prod_m(B_m/w_m)^{w_m}`$, and assume that each column of $`\mathbf{C}`$ has squared length at most $`\tau`$ and that $`57T\rho_m^2\tau^2 \le \sigma_m^2`$. In this part $`K`$ is the size of the tilt in deviations, and $`x`$ changes with it. Put $`x = \sqrt{\varepsilon}(1 + e^{K^2/2})`$ and

```math
U = e^{-\kappa + \frac{9}{32}\kappa(1/\Gamma - 1) + 3T\sum_m\sigma_m^{-2}}
+ \frac{4.67\delta K^3}{n}\sum_mw_m^2\sqrt{\frac{27T B_m}{8w_m}}
+ \big(e^{0.87T\sum_m B_m} - 1\big).
```

**Theorem 2.** If $`x \lt 1`$ and $`0 \lt \kappa \le \min(2/3, K\Gamma\sqrt{T}b_0)`$, then $`p \le \big(Ue^{\bar{n}/2^{112}}/(1 - x)^2\big)^T`$.<sup>[Lean](../../lean/LowerBounds/Reject/Discrete/Main.lean)</sup>

**The weight.** Let $`\psi_m^2 = n\tau\rho_m^2/(v_{jm}w_m)`$, and scale the coefficients to $`\hat{a}_i = \rho_ma_i/\psi_m`$, so that polynomial $`m`$ holds the share $`w_m`$ of $`Q = \sum\hat{a}_i^2`$ on average and $`\mathbb{E}Q = 1`$. This spreads the tilt over all polynomials, however the variance was split. Put $`\tilde\chi^2 = \max(Q, 3/4)`$, $`\zeta_i = K\hat{a}_i/(\rho_m\tilde\chi)`$ and $`W = \prod_ie^{-\zeta_iu_i}/\mathcal{M}(-\zeta_i)`$. Then $`\mathbb{E}W = 1`$. The first inequality at $`h = \pm\zeta_i`$ gives $`\mathcal{M}(-2\zeta_i) \le \mathcal{M}(-\zeta_i)^2e^{\rho^2\zeta_i^2}`$, so $`\mathbb{E}W^2 \le e^{K^2}`$.

**What is kept at one response.** The first inequality at $`h = a_i/2`$ gives $`(\mathbb{E}[We^{\langle\mathbf{a}, \mathbf{u}\rangle/2}])^2 \le ye^{S/4}`$, with $`S = \sum\rho^2a_i^2`$ and $`y = \exp(\sum a_ig(-\zeta_i))`$. The second gives $`y \le 1`$ and $`y \le e^{A' - A}`$, for $`A = (K/\tilde\chi)P`$ with $`P = \sum\psi_m\hat{a}_i^2`$, and $`A' = \delta(K/\tilde\chi)^3\sum\psi_m\hat{a}_i^4`$. Hence $`ye^{S/4} \le e^{-A} + A' + (e^{S/4} - 1)`$, the three terms of $`U`$.

**The means.** Step 3 gives $`e^{-A} \le e^{-\kappa}(\kappa/K)^\kappa P^{-\kappa}\tilde\chi^\kappa`$, and Hölder's inequality with weights $`\kappa`$, $`\kappa/2`$ and $`1 - 3\kappa/2`$ bounds the mean of $`P^{-\kappa}\tilde\chi^\kappa`$ by $`(\mathbb{E}P^{-1})^\kappa(\mathbb{E}\tilde\chi^2)^{\kappa/2}`$. Step 4 gives $`\mathbb{E}P^{-1} \le 1/(\Gamma\prod\psi_m^{w_m})`$ and $`\mathbb{E}Q^{-1} \le 1/\Gamma`$. So $`\Gamma`$ stands where Theorem 1 has $`\sqrt{\Gamma}`$, since $`\mathbb{E}P^{-1}`$ is raised to $`\kappa`$. From $`(3/4 - Q)^+ \le \frac{9}{16}(Q + 1/Q - 2)`$ we get $`\mathbb{E}\tilde\chi^2 \le 1 + \frac{9}{16}(1/\Gamma - 1)`$. Each $`\hat{a}_i`$ is normal of variance at most $`w_m/n`$, its fourth moment is 3 times the squared variance (Lean uses 3.03), and $`\tilde\chi^{-3} \le 1.54`$. The widening bounds $`\psi_m^2`$ by $`27T B_m/8w_m`$, which settles $`A'`$ and $`e^{S/4}`$.

**All splits.** Since $`\prod_m\psi_m^{w_m} \ge b_0\sqrt{T}\prod_m\hat\alpha_{jm}^{-w_m/2}`$, the main term of party $`j`$ carries the factor $`\prod_m\hat\alpha_{jm}^{\kappa w_m/2}`$. It is at most $`\sum_mw_m(1 + \frac{\kappa}{2}(\alpha'_{jm} - 1))`$, also for a widened piece, since $`(8/27)^{\kappa/2} \le 1 - \kappa/2`$ when $`\kappa \le 2/3`$. This is linear in the variances, so the shares kept have mean at most $`U`$ over the parties, and their product is at most $`U^T`$. Step 5 ends the proof. $`\square`$

The third row of Table 1 uses $`K = 5.8`$, at which $`x = 0.0047`$. It puts weight $`1/200`$ on the $`\mathbf{s}_1`$ block, spread evenly over its polynomials, and the remaining weight on the $`\mathbf{s}_2`$ block. This gives $`b_0 = 0.02891`$ and an exponent of about $`4.7 \cdot T^{1.5}b_0`$, valid up to roughly $`T = 18`$, where $`\kappa`$ reaches $`2/3`$. For larger $`T`$, taking the best $`K`$ for each $`T`$, the bound gives about $`e^{0.57T}`$ up to $`T = 50`$ and weakens after that. Since the bound comes from the $`\mathbf{s}_2`$ block, its width matters. With $`K`$ and weight chosen as the best on a grid, the counts are roughly 30, 340 and 5,700 at width 27,000, and roughly 21, 200 and 2,500 at width 30,000.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

The $`\mathbf{s}_1`$ block can be left out. Its states average out, and six polynomials at equal weights give the same three counts.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup> Hence the third row holds for any nonce on $`\mathbf{s}_1`$, a box included, and also when a wide piece wraps modulo $`q`$.

For a tilt by $`K`$ deviations, $`\mathbb{E}W^2`$ is close to $`e^{K^2}`$, whereas for a cut at $`K`$ it is about $`e^{K^2/2}`$. This reduces $`K`$ by a factor of roughly $`\sqrt{2}`$, from 8 to 5.8. The main term then has the constant $`K\Gamma = 5.4`$, and the other terms of $`U`$ and the factor $`(1 - x)^2`$ bring it down to 4.7. The size of this loss can be gauged from the last row of Table 1. At that row's width of 124,000 on the $`\mathbf{s}_1`$ block, the third row gives 45, 706 and 16,400 with the grid's best $`K`$ and weight.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

## Checked inputs

A third theorem covers checked inputs on the integers, for key parts with discrete Gaussian coefficients. Let the key part at party $`j`$ have width $`\rho_{jm} \ge \rho_0`$ on polynomial $`m`$. Choose $`\varsigma \ge 1/2`$ with $`2\varsigma^2 \le \rho_0^2`$, and fix a floor $`\lambda \gt 0`$ with $`14T\varsigma^2\tau^2 \le (27\lambda/8)\sigma_m^2`$ for every $`m`$. With that floor, put $`v_{jm} = \max(s_{jm}^2 + 9, \lambda\sigma_m^2/T)`$. Let weights $`w_m \ge 0`$ sum to 1, with $`2J\tau w_m \lt nT`$ for an integer $`J \ge 2`$, and ask that each party's key part be wide in the sense

```math
\prod_m \Big(\frac{n\tau(\rho_{jm}^2 - \varsigma^2)}{\sigma_m^2 w_m}\Big)^{w_m} \ge b_0^2.
```

Put $`r = e^{-2\pi^2\varsigma^2}`$, $`\beta = e^{2.1T\bar{n}r}`$, $`V = (K + 1/K)/\varphi(K)`$ and

```math
x = \sqrt{T\varepsilon}\big(1 + \sqrt{V\beta}\big), \qquad
L = K\Big(1 + \frac{J}{K^2 + J}\Big)^{1/J}, \qquad
\Gamma = \prod_m \Big(1 - \frac{2J\tau w_m}{nT}\Big)^{w_m},
```
```math
\Delta = 13r\varsigma^2\sqrt{\frac{T\bar{n}}{\rho_0^2 - \varsigma^2}}, \qquad
\xi = \frac{T\bar{n}}{2^{112}} + \frac{n\tau\varsigma^2}{2}\sum_{j,m}\frac{1}{v_{jm}}, \qquad
c = \frac{T^2}{\prod_{j,m}(T\sigma_m^2/v_{jm})^{w_m/T}}.
```

**Theorem 3.** If $`\Delta \lt K`$, $`x \lt 1`$ and $`0 \le \kappa \le \min(2J, L(1 - \Delta/K)\sqrt{\Gamma}\,Tb_0/\sqrt{c})`$, then $`p \le e^{\xi - \kappa}/(1 - x)^2`$.

The model and the conditions on $`\rho`$ and the widths are those of Theorem 1, the condition on $`\varsigma`$ is the one above, and the error is at most $`\varepsilon p`$ for each party under honest play, as in [the continuous checked file](reject-checked.md). The quantities $`\xi`$ and $`c`$ are bounded without regard to how the nonce's variance is split:

```math
c \le M(\lambda)\prod_m\Big(1 + \frac{9T}{\sigma_m^2}\Big)^{w_m}, \qquad
\xi \le \frac{T\bar{n}}{2^{112}} + \frac{T^2}{\lambda}\cdot\frac{n\tau\varsigma^2}{2}\sum_m\frac{1}{\sigma_m^2}.
```

When every piece has its equal share, $`s_{jm}^2 = \sigma_m^2/T`$, put $`M_m = \max(1 + 9T/\sigma_m^2, \lambda)`$. Then $`v_{jm} = (\sigma_m^2/T)M_m`$, and the definitions give $`c = \prod_m M_m^{w_m}`$ and $`\xi = T\bar{n}/2^{112} + (n\tau\varsigma^2/2)\sum_m T^2/(\sigma_m^2 M_m)`$ exactly. When $`\lambda \le 1 + 9T/\sigma_m^2`$ for every $`m`$, $`M_m = 1 + 9T/\sigma_m^2`$, which recovers $`c = \prod_m(1 + 9T/\sigma_m^2)^{w_m}`$ and $`\xi = T\bar{n}/2^{112} + (n\tau\varsigma^2/2)\sum_m T^2/(\sigma_m^2 + 9T)`$; the bound on $`c`$ is sharp for every split.

**The lift.** Add real Gaussian noise of variance $`v_{jm} - s_{jm}^2`$ to each response coefficient, as in the free-input proof. The noisy density of the whole response is at most $`e^{T\bar{n}/2^{112}}\phi(\mathbf{z})e^{\langle\mathbf{a},\mathbf{u}\rangle}`$, with $`\phi`$ the product Gaussian of variances $`v_{jm}`$ and $`\mathbf{a}_{jm} = \mathbf{C}^\top\mathbf{z}_{jm}/v_{jm}`$. The same noise acts on the simulations and on the error, and Minkowski's inequality keeps the error at most $`T\varepsilon p`$. Draw a real centre $`\bar{\mathbf{u}}`$ with independent Gaussian coefficients of variance $`\rho_{jm}^2 - \varsigma^2`$, and then an integer key part from the discrete Gaussian of width $`\varsigma`$ around the centre. The two-step draw gives every integer key part at most $`\beta`$ times its true chance. Let $`\chi^2 = \sum_{j,m}(\rho_{jm}^2 - \varsigma^2)\lVert\mathbf{a}_{jm}\rVert^2`$, the variance of $`\langle\mathbf{a},\bar{\mathbf{u}}\rangle`$, and let $`Y = -\langle\mathbf{a},\bar{\mathbf{u}}\rangle/\chi`$ be standard normal. Weight the centre by $`W = Y/\varphi(K)`$ where $`Y \gt K`$ and by 0 elsewhere. Then $`\mathbb{E}W = 1`$ and $`\mathbb{E}W^2 \le V`$. Let $`G(\mathbf{z})`$ be the square of $`\Psi_0`$ from the Efron–Stein step and $`e_{\mathbf{u}}(\mathbf{z}) = (\sqrt{\Phi_{\mathbf{u}}(\mathbf{z})} - \sqrt{G(\mathbf{z})})^2`$. The two-step draw bounds the mean of $`e_{\mathbf{u}}(\mathbf{z})`$ under the centre and integer draw by $`\beta`$ times its mean over the true key part. The pointwise inequality of [the continuous file](reject-checked.md#step-3-rare-key-parts-bound-the-density), with the lift, then gives at each response

```math
\mathbb{E}_{\mathbf{u}}\Phi_{\mathbf{u}}(\mathbf{z})
\le (1 + \eta)\Big(\int W(\bar{\mathbf{u}})\int\sqrt{\Phi_{\mathbf{u}}(\mathbf{z})}\,d k_{\bar{\mathbf{u}}}\,d\gamma\Big)^2
+ \Big(1 + \frac{1}{\eta}\Big)(1 + \sqrt{V\beta})^2\,\mathcal{E}(\mathbf{z})
```

for every $`\eta \gt 0`$, where $`\mathcal{E}(\mathbf{z})`$ is the true mean of $`e_{\mathbf{u}}(\mathbf{z})`$, and the outer average is over the true key part. This is the lift lemma of Lean.<sup>[Lean](../../lean/LowerBounds/Reject/Discrete/Proof/Lift.lean)</sup>

**The integer step.** For one coefficient, the mean of $`e^{\zeta u}`$ around a centre $`\bar{u}`$ is $`e^{\zeta\bar{u} + \zeta^2\varsigma^2/2}\theta_\varsigma(\bar{u} + \zeta\varsigma^2)/\theta_\varsigma(\bar{u})`$. As in the proof of Theorem 1, the last ratio is at most $`e^{13r\varsigma^2\lvert\zeta\rvert}`$, and $`\sum_{j,m}\lVert\mathbf{a}_{jm}\rVert_1 \le \chi\sqrt{T\bar{n}/(\rho_0^2 - \varsigma^2)}`$. With $`\zeta = a_i/2`$ this bounds the inner integral by $`\exp(-\chi(1 - \Delta/K)Y/2 + \varsigma^2\lVert\mathbf{a}\rVert^2/8)`$ where $`W \gt 0`$. The rest of step 3 of the continuous proof, with $`L(1 - \Delta/K)`$ for $`L`$, then bounds the square of the weighted integral by

```math
e^{T\bar{n}/2^{112}}\phi(\mathbf{z})\,e^{\varsigma^2\lVert\mathbf{a}\rVert^2/4}\,
e^{-\kappa}\Big(\frac{\kappa}{L(1 - \Delta/K)\chi}\Big)^{\kappa}.
```

**Absorbing the tilt.** Under $`\phi`$, the factor $`e^{\varsigma^2\lVert\mathbf{a}\rVert^2/4}`$ tilts each response Gaussian of variance $`v_{jm}`$ to one of covariance $`v_{jm}A_{jm}^{-1}`$, with $`A_{jm} = I - \varsigma^2\mathbf{C}\mathbf{C}^\top/(2v_{jm})`$. The eigenvalues of $`A_{jm}`$ lie in $`[197/224, 1]`$, since $`\mathbf{C}\mathbf{C}^\top`$ has eigenvalues in $`[0,\tau^2]`$ and $`14T\varsigma^2\tau^2 \le (27\lambda/8)\sigma_m^2`$ gives $`\varsigma^2\tau^2/(2v_{jm}) \le \varsigma^2\tau^2T/(2\lambda\sigma_m^2) \le 27/224`$; hence $`\det(A_{jm})^{-1/2} \le e^{n\tau\varsigma^2/(2v_{jm})}`$. The tilt changes $`\chi^2`$ to $`\sum_{j,m}\vartheta_{jm}\lVert\mathbf{C}^\top A_{jm}^{-1/2}\mathbf{w}_{jm}\rVert^2`$ with $`\vartheta_{jm} = (\rho_{jm}^2 - \varsigma^2)/v_{jm}`$ and $`\mathbf{w}_{jm}`$ standard normal, which is at least $`\sum_{j,m}\vartheta_{jm}\lVert\mathbf{C}^\top\mathbf{w}_{jm}\rVert^2`$ because $`A_{jm}`$ commutes with $`\mathbf{C}\mathbf{C}^\top`$ and $`A_{jm}^{-1} \ge I`$. So the integral over $`\mathbf{z}`$ is at most

```math
e^{\xi}\,e^{-\kappa}\Big(\frac{\kappa}{L(1 - \Delta/K)}\Big)^{\kappa}\,
\mathbb{E}\,Q^{-\kappa/2},
```

where $`Q = \sum_{j,m}\vartheta_{jm}\lVert\mathbf{C}^\top\mathbf{w}_{jm}\rVert^2`$ and $`\mathbf{w}_{jm}`$ are standard normal, and $`\xi`$ includes $`T\bar{n}/2^{112}`$ and the determinant factor. Step 4 of the continuous proof, applied with $`\vartheta_{jm}`$ and weights $`w_m/T`$, gives $`\mathbb{E}Q^{-J} \le I^J`$ with

```math
\frac{1}{I} = \Gamma\prod_{j,m}\Big(\frac{n\tau(\rho_{jm}^2 - \varsigma^2)}{\sigma_m^2 w_m}\cdot\frac{T\sigma_m^2}{v_{jm}}\Big)^{w_m/T}
\ge \frac{\Gamma T^2 b_0^2}{c}.
```

The first product is at least $`b_0^2`$ by the key-wide condition, and the second is $`T^2/c`$ by the definition of $`c`$. Jensen's inequality then bounds $`\mathbb{E}Q^{-\kappa/2}`$ by $`I^\kappa \le (c/(\Gamma T^2 b_0^2))^\kappa`$ since $`\kappa \le 2J`$. The hypothesis on $`\kappa`$ makes the factor at most 1, so the weighted square integrates to at most $`e^{\xi - \kappa}`$.

**The constants.** Put $`x_{jm} = T(s_{jm}^2 + 9)/\sigma_m^2`$, so $`x_{jm} \ge a_m = 9T/\sigma_m^2`$ and $`\sum_j x_{jm} \le T(1 + a_m)`$. Since $`v_{jm} = (\sigma_m^2/T)\max(x_{jm}, \lambda)`$, we have $`T\sigma_m^2/v_{jm} = T^2/\max(x_{jm}, \lambda)`$, so $`c = \prod_{j,m}\max(x_{jm}, \lambda)^{w_m/T}`$. The lemma below, with $`a = a_m`$, gives $`\prod_j\max(x_{jm}, \lambda) \le M(\lambda)^T(1 + a_m)^T`$. Raising to $`w_m/T`$, multiplying over $`m`$, and using $`\sum_m w_m = 1`$ gives $`c \le M(\lambda)\prod_m(1 + 9T/\sigma_m^2)^{w_m}`$. The bound on $`\xi`$ follows from $`1/v_{jm} \le T/(\lambda\sigma_m^2)`$, which summed over the $`T`$ parties gives the stated bound. At $`\lambda = 8/27`$ one has $`M(\lambda) = 1`$, and the bounds reduce to $`c \le \prod_m(1 + 9T/\sigma_m^2)^{w_m}`$ and $`\xi \le T\bar{n}/2^{112} + (27T^2/8)(n\tau\varsigma^2/2)\sum_m 1/\sigma_m^2`$. For equal pieces, $`v_{jm} = (\sigma_m^2/T)M_m`$, which gives the stated $`c`$ and $`\xi`$.

**Lemma.** For $`\lambda \gt 0`$ put $`M(\lambda) = \max_{0 \le r \le 1} r^{-r}\lambda^{1-r}`$. If $`a \ge 0`$ and $`x_1, \dots, x_T \ge a`$ satisfy $`\sum_j x_j \le T(1 + a)`$, then $`\prod_j\max(x_j, \lambda) \le M(\lambda)^T(1 + a)^T`$. Explicitly, $`M(\lambda) = 1`$ for $`\lambda \le 1/e`$ and $`M(\lambda) = \lambda e^{1/(e\lambda)}`$ for $`\lambda \gt 1/e`$.

**Proof.** The logarithmic derivative of $`r^{-r}\lambda^{1-r}`$ is $`-\ln r - 1 - \ln\lambda`$, so its maximum on $`[0,1]`$ is at $`r = 1/(e\lambda)`$ when this lies in the interval, giving $`\lambda e^{1/(e\lambda)}`$, and at $`r = 1`$ otherwise, giving 1. In particular $`M(\lambda) \ge \max(1, \lambda)`$. If $`a \ge \lambda`$, then $`\max(x_j, \lambda) = x_j`$ and AM-GM gives the claim. Suppose $`a \lt \lambda`$. Let $`A = \{j : x_j \ge \lambda\}`$ and $`r = |A|/T`$. If $`r = 0`$ the left side is $`\lambda^T \le M(\lambda)^T`$; if $`r = 1`$ AM-GM again gives the claim. For $`0 \lt r \lt 1`$, the terms outside $`A`$ contribute $`\lambda`$, while $`\sum_{j \in A}x_j \le T(1 + a) - (T - |A|)a = T(1 + ra)`$, so AM-GM on $`A`$ gives $`\prod_j\max(x_j, \lambda) \le ((1 + ra)/r)^{rT}\lambda^{(1-r)T}`$. Since $`(1 + ra)^r \le 1 + ra \le 1 + a`$ and $`r^{-r}\lambda^{1-r} \le M(\lambda)`$, the right side is at most $`((1 + a)M(\lambda))^T`$. $`\square`$

**The end.** Steps 2 to 4 give $`p \le (1 + \eta)e^{\xi - \kappa} + (1 + 1/\eta)(1 + \sqrt{V\beta})^2 T\varepsilon p`$. Take $`\eta = x/(1 - x)`$. Then $`1 + \eta = 1/(1 - x)`$ and the second term is $`xp`$, because $`x = \sqrt{T\varepsilon}(1 + \sqrt{V\beta})`$. Hence $`p \le e^{\xi - \kappa}/(1 - x)^2`$. $`\square`$

At $`\varepsilon = 2^{-64}`$, widths 124,000 and 24,500, the hard pair $`(6.3, 1.41)`$, block shares $`11/28`$ and $`17/28`$ split evenly over their 5 and 6 polynomials, $`\varsigma = 0.8`$ and $`K = 8`$, Theorem 3 at $`\lambda = 8/27`$ gives at least 3.4, 5.9, 10.3 and 6,400 attempts at $`T = 9, 13, 17, 67`$ for every split, and at least 3.4, 6.0, 10.6 and 10,000 at equal pieces. The order is $`J = 2`$ for the first three and $`J = 6`$ for $`T = 67`$. At $`T = 67`$ both splits have $`\kappa = 9.72`$, $`x = 0.146`$, $`b_0 = 0.01793`$ and $`c = 1.0000006`$; $`\xi = 0.628`$ for every split and $`0.186`$ for equal pieces. The side conditions hold: $`2\varsigma^2 = 1.28 \le 1.41^2`$, and at $`\lambda = 8/27`$ the condition $`14T\varsigma^2\tau^2 \le (27\lambda/8)\cdot 24,500^2`$ holds up to $`T = 27,901`$. At fixed $`J`$ and $`\lambda = 8/27`$, the best $`K`$ and $`\varsigma`$ on a grid from 7.90 to 8.08 and 0.75 to 0.85 raise the counts by under 2%.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

**Best floor.** Choosing the integer $`J`$ and the floor $`\lambda`$ to maximize the bound gives Table 2. At $`T = 9, 13, 17, 67`$ this is at least 3.43, 5.98, 10.4 and 7,500 attempts for every split, and at least 3.45, 6.06, 10.6 and 10,000 at equal pieces. The order is $`J = 2, 2, 2, 5`$, with $`\lambda = 0.373, 0.375, 0.378, 0.406`$ for every split. At equal pieces the bound is flat for $`\lambda \le 1 + 9T/\sigma_m^2`$, so the floor is inactive and we quote $`\lambda = 1`$. At $`T = 67`$ the best split has $`\kappa = 9.70`$, $`\xi = 0.458`$, $`x = 0.146`$, $`b_0 = 0.01793`$ and $`c = 1.0048`$, while equal pieces have $`\kappa = 9.72`$, $`\xi = 0.186`$ and $`c = 1.0000006`$. The side condition is weaker than at $`\lambda = 8/27`$: at $`\lambda = 0.373`$ it holds up to $`T = 35,124`$, and at $`\lambda = 1`$ up to $`T = 94,168`$. The bound grows with $`T`$ to a peak of $`9.44 \cdot 10^8`$ attempts at $`T = 191`$ for every split and $`7.78 \cdot 10^9`$ at $`T = 193`$ at equal pieces, with $`J = 14`$ and $`\lambda = 0.479`$ or $`1`$. It stays positive through $`T = 207`$ for every split and at equal pieces, and fails at $`T = 208`$ because $`x = 1.001 \gt 1`$; the floor does not change this range. At $`T = 207`$ the best $`J`$ is 15, with $`\kappa = 29.4`$, $`\xi = 3.63`$ and $`x = 0.989`$ for every split, and $`\xi = 1.78`$ at equal pieces, giving $`1.7 \cdot 10^7`$ and $`1.9 \cdot 10^8`$ attempts.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

| $`T`$ | every split | $`J`$ | $`\lambda`$ | equal pieces | $`J`$ | $`\lambda`$ |
|-|-|-|-|-|-|-|
| 9 | 3.43 | 2 | 0.373 | 3.45 | 2 | 1.00 |
| 13 | 5.99 | 2 | 0.375 | 6.06 | 2 | 1.00 |
| 17 | 10.4 | 2 | 0.378 | 10.6 | 2 | 1.00 |
| 25 | 31.2 | 2 | 0.382 | 32.6 | 2 | 1.00 |
| 35 | 120 | 3 | 0.388 | 130 | 3 | 1.00 |
| 67 | 7,510 | 5 | 0.406 | 10,100 | 5 | 1.00 |
| 100 | 393,000 | 8 | 0.425 | 740,000 | 8 | 1.00 |
| 150 | 73,200,000 | 11 | 0.455 | 281,000,000 | 11 | 1.00 |
| 191 | 944,000,000 | 14 | 0.479 | 7,570,000,000 | 14 | 1.00 |
| 193 | 932,000,000 | 14 | 0.480 | 7,780,000,000 | 14 | 1.00 |
| 200 | 599,000,000 | 15 | 0.484 | 5,740,000,000 | 15 | 1.00 |
| 207 | 17,400,000 | 15 | 0.489 | 193,000,000 | 15 | 1.00 |

**Table 2.** Attempts for one pass under checked inputs for discrete Gaussian key parts, choosing the integer $`J`$ and the floor $`\lambda`$ to maximize. The parameters are those of the paragraph above. At equal pieces the floor is inactive and we quote $`\lambda = 1`$. Entries are rounded to three significant figures.

**All four parameters.** Choosing $`K`$, $`\varsigma`$, the integer $`J`$ and the floor $`\lambda`$ to maximize the bound gives Table 3. The best blur $`\varsigma`$ rises with $`T`$ and sits at the upper limit $`\rho_0/\sqrt{2} = 0.9970`$ from about $`T = 10^6`$ onward. The best $`J`$ grows with $`T`$ up to a few hundred at $`T \approx 10^3`$ and then falls back to 2, while the best $`K`$ rises from about 7.8 at small $`T`$ to just over 8 at $`T = 207`$ and then falls, reaching about 1.2 at the cutoff. The bound peaks at $`5.41 \cdot 10^{40}`$ attempts at $`T = 1324`$ for equal pieces, with $`K = 7.85`$, $`\varsigma = 0.868`$, $`J = 91`$ and $`\lambda = 1`$, and at $`4.72 \cdot 10^{34}`$ attempts at $`T = 2979`$ for every split, with $`K = 7.76`$, $`\varsigma = 0.892`$, $`J = 78`$ and $`\lambda = 6.25`$. It stays above one through $`T = 1,517,834`$ for every split and through $`T = 1,518,514`$ at equal pieces, and fails at the next $`T`$ in each case, at $`0.99997`$ and $`0.99996`$ attempts. At the last $`T`$ the best parameters are $`K \approx 1.17`$, $`\varsigma = \rho_0/\sqrt{2}`$, $`J = 2`$ and $`\lambda \approx 8.2 \cdot 10^7`$, with $`x = 0.667 \lt 1`$; the bound crosses one where the optimized exponent reaches zero, not where $`x`$ reaches one.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

| $`T`$ | pieces | attempts | $`K`$ | $`\varsigma`$ | $`J`$ | $`\lambda`$ |
|-|-|-|-|-|-|-|
| 9 | every split | 3.48 | 7.831 | 0.7562 | 2 | 0.3725 |
| 9 | equal pieces | 3.50 | 7.833 | 0.7572 | 2 | 1.00 |
| 17 | every split | 10.5 | 7.895 | 0.7740 | 2 | 0.3770 |
| 17 | equal pieces | 10.7 | 7.899 | 0.7756 | 2 | 1.00 |
| 35 | every split | 120 | 7.959 | 0.7930 | 3 | 0.3876 |
| 35 | equal pieces | 130 | 7.967 | 0.7959 | 3 | 1.00 |
| 67 | every split | 7,590 | 8.003 | 0.8086 | 5 | 0.4072 |
| 67 | equal pieces | 10,300 | 8.019 | 0.8131 | 5 | 1.00 |
| 100 | every split | 426,000 | 8.022 | 0.8175 | 8 | 0.4281 |
| 100 | equal pieces | 825,000 | 8.044 | 0.8231 | 8 | 1.00 |
| 150 | every split | 124,000,000 | 8.030 | 0.8259 | 11 | 0.4610 |
| 150 | equal pieces | 516,000,000 | 8.061 | 0.8326 | 11 | 1.00 |
| 191 | every split | 8,980,000,000 | 8.029 | 0.8308 | 14 | 0.4889 |
| 191 | equal pieces | 82,700,000,000 | 8.066 | 0.8379 | 14 | 1.00 |
| 207 | every split | 44,000,000,000 | 8.028 | 0.8324 | 15 | 0.5001 |
| 207 | equal pieces | 571,000,000,000 | 8.067 | 0.8396 | 15 | 1.00 |
| 500 | every split | 2.27e20 | 7.975 | 0.8497 | 32 | 0.7404 |
| 500 | equal pieces | 1.01e25 | 8.031 | 0.8557 | 36 | 1.00 |
| 1000 | every split | 7.26e28 | 7.899 | 0.8646 | 53 | 1.287 |
| 1000 | equal pieces | 2.14e38 | 7.925 | 0.8649 | 70 | 1.00 |
| 1324 | every split | 3.49e31 | 7.863 | 0.8712 | 62 | 1.760 |
| 1324 | equal pieces | 5.41e40 | 7.853 | 0.8677 | 91 | 1.00 |
| 2979 | every split | 4.72e34 | 7.757 | 0.8924 | 78 | 6.249 |
| 2979 | equal pieces | 8.83e36 | 7.751 | 0.8912 | 87 | 5.290 |
| 10000 | every split | 4.30e31 | 7.612 | 0.9269 | 75 | 74.53 |
| 10000 | equal pieces | 6.25e31 | 7.612 | 0.9269 | 75 | 74.89 |
| 100000 | every split | 8.47e23 | 7.327 | 0.9906 | 57 | 11,210 |
| 100000 | equal pieces | 8.94e23 | 7.329 | 0.9908 | 57 | 11,230 |
| 1000000 | every split | 67,900,000 | 4.356 | 0.9970 | 20 | 3,251,000 |
| 1000000 | equal pieces | 81,500,000 | 4.355 | 0.9970 | 20 | 3,279,000 |
| 1500000 | every split | 1.77 | 1.257 | 0.9970 | 2 | 90,410,000 |
| 1500000 | equal pieces | 1.81 | 1.255 | 0.9970 | 2 | 91,360,000 |

**Table 3.** Attempts for one pass under checked inputs for discrete Gaussian key parts, choosing $`K`$, $`\varsigma`$, the integer $`J`$ and the floor $`\lambda`$ to maximize. The other parameters are those of the paragraph above. At equal pieces the floor is inactive where $`\lambda = 1`$ is quoted. Entries are rounded to three significant figures, and $`K`$, $`\varsigma`$ and $`\lambda`$ to four.

**Key parts drawn like ML-DSA keys.** A variant of the argument covers key parts that tilt well. Let all coefficients on polynomial $`m`$ tilt well with $`\rho_m`$ and $`\delta`$, and put $`B_m = n\tau\rho_m^2/\sigma_m^2`$. Take weights $`w_m \gt 0`$ that sum to 1, with $`2J\tau w_m \lt nT`$ for an integer $`J \ge 2`$, and ask that

```math
\prod_m \Big(\frac{B_m}{w_m}\Big)^{w_m} \ge b_0^2.
```

Assume each column of $`\mathbf C`$ has squared length at most $`\tau`$. Fix $`\lambda \gt 0`$ and ask that $`r_m = T\rho_m^2\tau^2/(2\lambda\sigma_m^2) \lt 1`$ for every $`m`$. For $`K \gt 0`$ and $`c_0 \gt 0`$, put $`w_{\max} = \max_m w_m`$ and

```math
x = \sqrt{T\varepsilon}(1 + e^{K^2/2}), \quad
\Gamma = \prod_m\Big(1 - \frac{2J\tau w_m}{nT}\Big)^{w_m}, \quad
c = M(\lambda)\prod_m\Big(1 + \frac{9T}{\sigma_m^2}\Big)^{w_m},
```

```math
D(\kappa) = \sqrt c\,\Big[\Big(1 + \frac{2\kappa\tau w_{\max}}{nT}\Big)^{\kappa/2} + c_0^{\kappa/2}\Big],
```

```math
U = e^{-\kappa} + \delta K^3 c_0^{-3/2}\frac{3.03}{n}\frac{1}{\sqrt\lambda}\sum_m w_m^{3/2}\sqrt{B_m}
+ \Big(e^{\sum_m \frac{T^2B_m}{4\lambda(1 - r_m)}} - 1\Big).
```

**Theorem 4.** If $`x \lt 1`$ and $`0 \lt \kappa \le J/2`$ with $`\kappa D(\kappa) \le K\Gamma Tb_0`$, then $`p \le e^{T\bar n/2^{112}}U/(1 - x)^2`$.

When every piece has its equal share, $`s_{jm}^2 = \sigma_m^2/T`$, put $`M_m = \max(1 + 9T/\sigma_m^2, \lambda)`$, $`c_{\mathrm{eq}} = \prod_m M_m^{w_m}`$ and $`r'_m = T\rho_m^2\tau^2/(2\sigma_m^2M_m)`$. Then the last two terms of $`U`$ improve to

```math
\delta K^3 c_0^{-3/2}\frac{3.03}{n}\sum_m w_m^{3/2}\sqrt{\frac{B_m}{M_m}}
+ \Big(e^{\sum_m \frac{T^2B_m}{4M_m(1 - r'_m)}} - 1\Big),
```

and $`c`$ in $`D`$ may be replaced by $`c_{\mathrm{eq}}`$. When $`\lambda \le 1 + 9T/\sigma_m^2`$ for every $`m`$, $`M_m = 1 + 9T/\sigma_m^2`$ and $`c_{\mathrm{eq}} = \prod_m(1 + 9T/\sigma_m^2)^{w_m}`$. At $`\lambda = 8/27`$ one has $`M(\lambda) = 1`$, and $`57T\rho_m^2\tau^2 \le \sigma_m^2`$ implies $`r_m \le 27/(16 \cdot 57) \lt 0.03`$, so $`1/(1 - r_m) \le 1.031`$; the earlier form of $`U`$ used this bound. The equal-piece formula with $`r'_m`$ is sharper than $`1.031`$.

**The lift.** Add real Gaussian noise of variance $`v_{jm} - s_{jm}^2`$ to each response coefficient, as in the free-input proof. The noisy density is at most $`e^{T\bar n/2^{112}}\phi(\mathbf z)e^{\langle\mathbf a,\mathbf u\rangle}`$, with $`\mathbf a_{jm} = \mathbf C^\top\mathbf z_{jm}/v_{jm}`$, and the error is at most $`T\varepsilon p`$. Let $`\Psi = \sqrt{\Phi_{\mathbf u}(\mathbf z)}`$, and let $`\mathcal E(\mathbf z)`$ be the Efron–Stein error of the proof of Theorem 3, so that $`\int\mathcal E(\mathbf z)\,d\mathbf z \le T\varepsilon p`$. Define the weight $`W`$ on the true key part below. Then $`\mathbb E W = 1`$ and $`\mathbb E W^2 \le e^{K^2}`$. Step 3 of the continuous proof, with the weight on the true key part, gives at each response and for every $`\eta \gt 0`$

```math
\mathbb E_{\mathbf u}\Phi_{\mathbf u}(\mathbf z)
\le (1 + \eta)\big(\mathbb E_{\mathbf u}[W\Psi]\big)^2
+ \Big(1 + \frac{1}{\eta}\Big)(1 + e^{K^2/2})^2\mathcal E(\mathbf z).
```

**The weight.** Put

```math
\psi_{jm}^2 = \frac{n\tau\rho_m^2T}{v_{jm}w_m}, \quad
\hat a_{jmi} = \frac{\rho_m a_{jmi}}{\psi_{jm}}, \quad
Q = \sum_{j,m,i}\hat a_{jmi}^2, \quad
\tilde\chi^2 = \max(Q, c_0),
```

```math
\zeta_{jmi} = \frac{K\hat a_{jmi}}{\rho_m\tilde\chi}, \qquad
W = \prod_{j,m,i}\frac{e^{-\zeta_{jmi}u_{jmi}}}{\mathcal M_m(-\zeta_{jmi})}.
```

Then $`\mathbb E W = 1`$. The first tilt inequality at $`h = \pm\zeta_{jmi}`$ gives $`\mathcal M_m(-2\zeta_{jmi}) \le \mathcal M_m(-\zeta_{jmi})^2e^{\rho_m^2\zeta_{jmi}^2}`$, so $`\mathbb E W^2 \le e^{\sum\rho_m^2\zeta_{jmi}^2} \le e^{K^2}`$, because $`\sum\rho_m^2\zeta_{jmi}^2 = K^2Q/\tilde\chi^2 \le K^2`$.

**What is kept at one response.** The first tilt inequality at $`h = a_{jmi}/2`$ gives $`(\mathbb E[W e^{\langle\mathbf a,\mathbf u\rangle/2}])^2 \le ye^{S/4}`$, with $`S = \sum\rho_m^2a_{jmi}^2`$ and $`y = \exp(\sum a_{jmi}g(-\zeta_{jmi}))`$. The second gives $`y \le 1`$ and $`y \le e^{-A+A'}`$, for

```math
A = \frac{K}{\tilde\chi}P, \quad P = \sum_{j,m,i}\psi_{jm}\hat a_{jmi}^2, \qquad
A' = \frac{\delta K^3}{\tilde\chi^3}X, \quad X = \sum_{j,m,i}\psi_{jm}\hat a_{jmi}^4.
```

Hence $`ye^{S/4} \le e^{-A} + A' + (e^{S/4} - 1)`$: if $`A' \ge A`$ the left side is at most $`e^{S/4}`$; otherwise use $`e^{-A} \le e^{-A'}`$ and $`1 - e^{-A'} \le A'`$. Since $`\sqrt{\Phi_{\mathbf u}(\mathbf z)} \le e^{T\bar n/2^{224}}\sqrt{\phi(\mathbf z)}e^{\langle\mathbf a,\mathbf u\rangle/2}`$,

```math
\big(\mathbb E_{\mathbf u}[W\Psi]\big)^2
\le e^{T\bar n/2^{112}}\phi(\mathbf z)\big(e^{-A} + A' + (e^{S/4} - 1)\big).
```

**The means.** Under $`\phi`$, $`\hat a_{jm} = \sqrt{w_m/(n\tau T)}\,\mathbf C^\top\mathbf w_{jm}`$ with $`\mathbf w_{jm}`$ standard normal. Since $`e^{-A} \le e^{-\kappa}(\kappa\tilde\chi/(KP))^\kappa`$, Cauchy–Schwarz and the bounds below give $`\int\phi e^{-A} \le e^{-\kappa}(\kappa D/(K\Gamma Tb_0))^\kappa \le e^{-\kappa}`$ under the hypothesis on $`\kappa`$.

For $`P`$, Step 4 of the continuous proof applies with $`\theta_{jm} = \psi_{jm}w_m/(n\tau T)`$ and weights $`w_m/T`$, giving $`\mathbb E[P^{-J}] \le I^J`$ with

```math
\frac{1}{I} = \Gamma\prod_{j,m}\psi_{jm}^{w_m/T}
= \Gamma\prod_m\Big(\frac{B_m}{w_m}\Big)^{w_m/2}\prod_{j,m}\Big(\frac{T\sigma_m^2}{v_{jm}}\Big)^{w_m/(2T)}
\ge \frac{\Gamma Tb_0}{\sqrt c}.
```

The last step uses the wide-key condition and the bound $`T^2/\prod_{j,m}(T\sigma_m^2/v_{jm})^{w_m/T} \le c`$ from the lemma above, with $`c`$ replaced by $`c_{\mathrm{eq}}`$ at equal pieces. Since $`2\kappa \le J`$, Jensen gives $`(\mathbb E P^{-2\kappa})^{1/2} \le (\sqrt c/(\Gamma Tb_0))^\kappa`$.

For $`Q`$, write $`Q = \sum_i\lambda_iw_i^2`$ with $`\lambda_i \in [0, w_{\max}\tau/(nT)]`$ and $`\sum_i\lambda_i = 1`$. Then $`\ln\mathbb E e^{tQ} = -\frac12\sum_i\ln(1 - 2t\lambda_i) \le t/(1 - ct)`$ with $`c = 2\tau w_{\max}/(nT)`$. For $`s \gt 0`$, $`Q^\kappa \le (\kappa/(es))^\kappa e^{sQ}`$; taking $`s = \kappa/(1 + c\kappa)`$ gives $`\mathbb E Q^\kappa \le (1 + c\kappa)^\kappa`$. Hence $`\mathbb E\tilde\chi^{2\kappa} \le \mathbb E Q^\kappa + c_0^\kappa`$ and

```math
\mathbb E[P^{-\kappa}\tilde\chi^\kappa]
\le (\mathbb E P^{-2\kappa})^{1/2}(\mathbb E\tilde\chi^{2\kappa})^{1/2}
\le \Big(\frac{D}{\Gamma Tb_0}\Big)^\kappa.
```

**The tails.** Since $`\tilde\chi^2 \ge c_0`$, $`\mathbb E A' \le \delta K^3 c_0^{-3/2}\mathbb E X`$. For each coordinate $`i`$, $`(\mathbf C^\top\mathbf w)_i`$ is Gaussian with variance the squared length of column $`i`$ of $`\mathbf C`$, at most $`\tau`$. With the fourth moment $`3.03`$ times the square of the variance,

```math
\mathbb E\sum_i\hat a_{jmi}^4 \le \frac{3.03w_m^2}{nT^2}.
```

Since $`\psi_{jm}^2 = n\tau\rho_m^2T/(v_{jm}w_m) \le T^2B_m/(\lambda w_m)`$, we have $`\psi_{jm} \le T\sqrt{B_m/(\lambda w_m)}`$ and

```math
\mathbb E X = \sum_{j,m}\psi_{jm}\mathbb E\sum_i\hat a_{jmi}^4
\le \frac{3.03}{n}\frac{1}{\sqrt\lambda}\sum_m w_m^{3/2}\sqrt{B_m}.
```

For equal pieces, $`\psi_{jm} = T\sqrt{B_m/(w_mM_m)}`$, which gives the stated sharper term.

**The square.** Under $`\phi`$, $`S/4 = \sum_{j,m}(\rho_m^2/(4v_{jm}))\lVert\mathbf C^\top\mathbf w_{jm}\rVert^2`$. The Gaussian integral gives

```math
\ln\mathbb E e^{S/4}
= -\frac12\sum_{j,m}\ln\det\Big(I - \frac{\rho_m^2}{2v_{jm}}\mathbf C\mathbf C^\top\Big)
\le \sum_{j,m}\frac{n\tau\rho_m^2}{4v_{jm}(1 - \rho_m^2\tau^2/(2v_{jm}))}.
```

The condition $`r_m \lt 1`$ and $`v_{jm} \ge \lambda\sigma_m^2/T`$ give $`\rho_m^2\tau^2/(2v_{jm}) \le r_m \lt 1`$, so the last factor is at most $`1/(1 - r_m)`$. Also $`n\tau\rho_m^2/(4v_{jm}) \le TB_m/(4\lambda)`$. Summing over $`j`$ and $`m`$ gives $`\mathbb E e^{S/4} \le e^{\sum_m T^2B_m/(4\lambda(1 - r_m))}`$. For equal pieces, $`v_{jm} = (\sigma_m^2/T)M_m`$ gives $`n\tau\rho_m^2/(4v_{jm}) = TB_m/(4M_m)`$ and $`\rho_m^2\tau^2/(2v_{jm}) = r'_m`$, which yields the stated sharper term.

**The end.** Take $`\eta = x/(1 - x)`$ in the lift. Then $`1 + \eta = 1/(1 - x)`$ and $`(1 + 1/\eta)(1 + e^{K^2/2})^2T\varepsilon = x`$. Integrating the lift and using $`\int\mathcal E(\mathbf z)\,d\mathbf z \le T\varepsilon p`$ gives $`p \le e^{T\bar n/2^{112}}U/(1 - x) + xp`$, hence $`p \le e^{T\bar n/2^{112}}U/(1 - x)^2`$. $`\square`$

For key parts uniform on $`[-4, 4]`$, the lemma gives $`\rho_m^2 = 20/3`$ and $`\delta = 0.205`$ on every polynomial. At $`\varepsilon = 2^{-64}`$, widths 124,000 and 24,500, block weights 0.005 and 0.995 split evenly over their 5 and 6 polynomials, $`K = 5.75`$ and $`c_0 = 0.2`$, the theorem gives the counts of Table 4.

| $`T`$ | $`J`$ | every split | equal pieces |
|-|-|-|-|
| 9 | 3 | 2.10 | 2.44 |
| 13 | 4 | 2.70 | 3.95 |
| 17 | 5 | 2.64 | 5.46 |
| 25 | 7 | 1.48 | 4.84 |
| 35 | 9 | 0.639 | 2.83 |
| 67 | 15 | 0.0369 | 0.568 |

**Table 4.** Attempts for one pass under checked inputs for key parts uniform on $`[-4, 4]`$, with $`\lambda = 8/27`$. The block weights are 0.005 on $`\mathbf s_1`$ and 0.995 on $`\mathbf s_2`$, split evenly over their 5 and 6 polynomials; $`b_0 = 0.02912`$. Entries below 1 give no bound.

At $`\lambda = 8/27`$ the square term grows as $`e^{0.87T^2\sum_m B_m}`$, since $`1/(1 - r_m) \le 1.031`$, and limits the theorem to moderate $`T`$. At $`T = 9`$ the pieces are $`\kappa = 1.02`$, main $`0.360`$, tails $`0.0453`$ (every split) or $`0.0247`$ (equal pieces), square $`0.0608`$ or $`0.0176`$, and $`x = 0.0106`$; at $`T = 25`$ the cap $`\kappa = J/2 = 3.5`$ binds, and the square term is $`0.577`$ or $`0.144`$. At $`T = 35`$ the square term is $`1.44`$ for every split and $`0.303`$ at equal pieces, and at $`T = 67`$ it is $`25.5`$ and $`1.64`$. Thus the tabulated counts give a nontrivial bound for every split through $`T = 25`$ and at equal pieces through $`T = 35`$, and are vacuous at $`T = 67`$. The side conditions hold: $`2J\tau w_m \lt nT`$, and $`r_m \lt 1`$ at $`\lambda = 8/27`$ up to $`T = 22,222`$ for $`\eta = 4`$ (and up to $`T = 222,222, 74,074, 37,037, 22,222`$ for $`\eta = 1, 2, 3, 4`$).<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

The lemma also covers narrower key parts: ML-DSA-44 and ML-DSA-87 have $`\eta = 2`$, and $`\eta = 1, 3`$ lie between. At the same parameters, Table 5 gives the counts. Narrower key parts have smaller $`\rho^2`$ and slightly larger $`\delta`$, so the main term is weaker at small $`T`$ but the square term shrinks faster; the theorem then stays useful to larger $`T`$.

| $`\eta`$ | $`T = 9`$ | 13 | 17 | 25 | 35 | 67 |
|-|-|-|-|-|-|-|
| 1 | 1.23 / 1.25 | 1.38 / 1.41 | 1.56 / 1.62 | 1.99 / 2.18 | 2.62 / 3.29 | 2.13 / 6.28 |
| 2 | 1.48 / 1.54 | 1.83 / 1.97 | 2.24 / 2.59 | 2.89 / 4.45 | 2.45 / 6.20 | 0.556 / 2.66 |
| 3 | 1.78 / 1.92 | 2.34 / 2.83 | 2.79 / 4.12 | 2.37 / 6.02 | 1.26 / 4.67 | 0.153 / 1.17 |
| 4 | 2.10 / 2.44 | 2.70 / 3.95 | 2.64 / 5.46 | 1.48 / 4.84 | 0.639 / 2.83 | 0.0369 / 0.568 |

**Table 5.** Attempts for one pass under checked inputs for key parts uniform on $`[-\eta, \eta]`$, with every split / equal pieces, at $`\lambda = 8/27`$. The other parameters, including $`J`$, are those of Table 4. The bending constant is $`\delta = 0.25, 13/60, 5/24, 0.205`$ for $`\eta = 1, 2, 3, 4`$.

Choosing the integer $`J`$ to maximize the bound, the theorem is nontrivial through $`T = 94, 54, 38, 29`$ for every split and through $`T = 172, 100, 71, 55`$ at equal pieces for $`\eta = 1, 2, 3, 4`$. The side condition $`r_m \lt 1`$ at $`\lambda = 8/27`$ holds up to $`T = 222,222, 74,074, 37,037, 22,222`$ for these $`\eta`$.

**Best floor.** For fixed $`T, J, \eta`$ and split, the bound is unimodal in $`\log\lambda`$, so $`\lambda`$ can be chosen numerically. At $`\eta = 4`$, choosing both $`J`$ and $`\lambda`$ to maximize gives Table 6.

| $`T`$ | every split | $`J`$ | $`\lambda`$ | equal pieces | $`J`$ | $`\lambda`$ |
|-|-|-|-|-|-|-|
| 9 | 2.24 | 2 | 0.510 | 2.44 | 3 | 1.00 |
| 13 | 3.23 | 4 | 0.586 | 3.95 | 4 | 1.00 |
| 17 | 4.15 | 4 | 0.893 | 5.46 | 5 | 1.00 |
| 25 | 5.23 | 5 | 1.69 | 6.05 | 6 | 1.65 |
| 35 | 5.83 | 6 | 3.17 | 6.28 | 6 | 3.22 |
| 67 | 6.40 | 6 | 11.6 | 6.53 | 6 | 11.7 |
| 100 | 6.52 | 6 | 25.9 | 6.58 | 6 | 26.0 |
| 200 | 6.51 | 6 | 104 | 6.52 | 6 | 104 |
| 1000 | 5.80 | 7 | 2580 | 5.81 | 7 | 2580 |
| 10000 | 3.10 | 7 | 258000 | 3.10 | 7 | 258000 |

**Table 6.** Attempts for one pass under checked inputs for key parts uniform on $`[-4, 4]`$, choosing the integer $`J`$ and the floor $`\lambda`$ to maximize. The other parameters are those of Table 4.

Choosing $`\lambda`$ of order $`\rho^2T^2`$ keeps both $`\kappa`$ and the square exponent bounded and removes the square-term ceiling; the resulting large-$`T`$ limit is independent of $`\eta`$, with the optimal $`\lambda`$ scaling as $`\rho^2`$. At $`T = 100`$ the best bound is $`6.52`$ for every split and $`6.58`$ at equal pieces ($`\kappa = 2.97`$, main $`0.051`$, tails $`0.005`$, square $`0.087`$, $`x = 0.035`$); the bound peaks near $`6.6`$ around this $`T`$. At $`T = 1000`$ it is $`5.80`$ ($`\kappa = 3.03`$, main $`0.048`$, square $`0.087`$, $`x = 0.111`$), and at $`T = 10000`$ it is $`3.10`$ ($`x = 0.352`$). With the best floor the theorem stays nontrivial through $`T = 32,236`$ for every split and $`T = 32,242`$ at equal pieces, for $`\eta = 1, 2, 3, 4`$. At $`T = 32,236`$, $`x = 0.632`$, $`2\ln(1 - x) = -2.00`$, $`\kappa = 3.03`$, main $`0.048`$, square $`0.087`$, the tails are negligible, and the optimal $`\lambda`$ is about $`2.7 \times 10^5`$ for $`\eta = 1`$ and $`2.7 \times 10^6`$ for $`\eta = 4`$, with $`r_m \approx 1.6 \times 10^{-7}`$. The remaining conditions are $`x \lt 1`$, $`2J\tau w_m \lt nT`$, $`r_m \lt 1`$ and the $`\kappa`$ equation; at large $`T`$ the binding one is $`x \lt 1`$.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

**All four parameters.** Choosing $`K`$, $`c_0`$, the integer $`J`$ and the floor $`\lambda`$ to maximize the bound gives Table 7. At $`\eta = 4`$ the best $`K`$ falls from about 5.7 at small $`T`$ to 5.44 near the peak, 4.81 at $`T = 10^6`$, 3.96 at $`T = 10^9`$ for every split (4.10 at equal pieces), and 1.26 at $`T = 10^{17}`$ for equal pieces. The best $`c_0`$ falls from about 0.19 to $`7.4 \cdot 10^{-6}`$ at $`T = 10^9`$ for every split ($`2.3 \cdot 10^{-4}`$ at equal pieces) and $`2.2 \cdot 10^{-10}`$ at $`T = 10^{17}`$ at equal pieces, while the best $`\lambda`$ grows roughly as $`T^2`$ at large $`T`$, from 0.52 at $`T = 9`$ to 2506 at $`T = 941`$ and $`1.37 \cdot 10^{31}`$ at $`T = 10^{17}`$. The best $`J`$ is 6 from $`T = 35`$ through $`T = 10^6`$, then falls to 2 for every split at $`T = 10^9`$ and to 5 at equal pieces, and to 2 by $`T = 10^{17}`$ at equal pieces. The bound peaks at $`7.113`$ attempts at $`T = 955`$ for every split, with $`K = 5.443`$, $`c_0 = 0.05923`$, $`J = 6`$ and $`\lambda = 2581`$, and at $`7.114`$ attempts at $`T = 941`$ at equal pieces, with $`K = 5.444`$, $`c_0 = 0.05956`$, $`J = 6`$ and $`\lambda = 2506`$. At equal pieces it remains above one through $`T = 10^{12}`$, $`10^{15}`$ and $`10^{17}`$, with 3.885, 2.394 and 1.076 attempts and $`J = 5, 4, 2`$, while the every-split branch is vacuous at $`T = 10^{12}`$. It stays above one through $`T \approx 7.37 \cdot 10^{10}`$ for every split and through $`T \approx 1.255 \cdot 10^{17}`$ at equal pieces for every $`\eta = 1, 2, 3, 4`$; the every-split cutoff is $`7.3694, 7.3697, 7.3698, 7.3698 \cdot 10^{10}`$ for these $`\eta`$, and the equal-piece cutoff is $`1.2549 \cdot 10^{17}`$ for all four. The cutoff is where the optimized exponent reaches zero, not where a side condition is reached: at $`T = 10^{17}`$ the equal-piece optimum has $`x = 0.24`$. Optimizing $`K`$ and $`c_0`$ raises the peak from about 6.6 to about 7.11 and pushes the cutoff from $`3.2 \cdot 10^4`$ to the values just quoted.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

| $`T`$ | pieces | attempts | $`K`$ | $`c_0`$ | $`J`$ | $`\lambda`$ |
|-|-|-|-|-|-|-|
| 9 | every split | 2.240 | 5.717 | 0.1891 | 2 | 0.5199 |
| 9 | equal pieces | 2.491 | 5.794 | 0.1348 | 3 | 1.00 |
| 17 | every split | 4.165 | 5.760 | 0.1756 | 5 | 0.8459 |
| 17 | equal pieces | 5.467 | 5.768 | 0.1944 | 5 | 1.00 |
| 35 | every split | 5.856 | 5.697 | 0.1738 | 6 | 3.255 |
| 35 | equal pieces | 6.298 | 5.688 | 0.1864 | 6 | 3.231 |
| 67 | every split | 6.525 | 5.650 | 0.1472 | 6 | 12.18 |
| 67 | equal pieces | 6.650 | 5.648 | 0.1501 | 6 | 12.18 |
| 100 | every split | 6.748 | 5.621 | 0.1299 | 6 | 27.48 |
| 100 | equal pieces | 6.805 | 5.620 | 0.1311 | 6 | 27.48 |
| 200 | every split | 6.971 | 5.569 | 0.1029 | 6 | 111.6 |
| 200 | equal pieces | 6.985 | 5.569 | 0.1032 | 6 | 111.6 |
| 500 | every split | 7.094 | 5.496 | 0.07468 | 6 | 705.5 |
| 500 | equal pieces | 7.096 | 5.496 | 0.07471 | 6 | 705.6 |
| 941 | every split | 7.113 | 5.444 | 0.05955 | 6 | 2506 |
| 941 | equal pieces | 7.114 | 5.444 | 0.05956 | 6 | 2506 |
| 955 | every split | 7.113 | 5.443 | 0.05923 | 6 | 2581 |
| 955 | equal pieces | 7.114 | 5.443 | 0.05924 | 6 | 2581 |
| 1000 | every split | 7.113 | 5.439 | 0.05826 | 6 | 2831 |
| 1000 | equal pieces | 7.114 | 5.439 | 0.05827 | 6 | 2831 |
| 2000 | every split | 7.094 | 5.381 | 0.04529 | 6 | 11,320 |
| 2000 | equal pieces | 7.094 | 5.381 | 0.04529 | 6 | 11,320 |
| 10000 | every split | 6.957 | 5.240 | 0.02497 | 6 | 280,000 |
| 10000 | equal pieces | 6.957 | 5.240 | 0.02497 | 6 | 280,000 |
| 100000 | every split | 6.651 | 5.030 | 0.01039 | 6 | 27,210,000 |
| 100000 | equal pieces | 6.657 | 5.031 | 0.01040 | 6 | 27,230,000 |
| 1000000 | every split | 6.253 | 4.812 | 0.004169 | 6 | 2,609,000,000 |
| 1000000 | equal pieces | 6.308 | 4.812 | 0.004214 | 6 | 2,626,000,000 |
| 1000000000 | every split | 1.524 | 3.956 | 7.422e-6 | 2 | 1.354e15 |
| 1000000000 | equal pieces | 5.158 | 4.099 | 0.0002255 | 5 | 2.297e15 |

**Table 7.** Attempts for one pass under checked inputs for key parts uniform on $`[-4, 4]`$, choosing $`K`$, $`c_0`$, the integer $`J`$ and the floor $`\lambda`$ to maximize. At equal pieces the floor is inactive where $`\lambda = 1`$ is quoted. Entries are rounded to four significant figures.

**The block weights.** The weights $`w_m`$ in Theorem 4 are free, and with two blocks the remaining choice is the share $`s_1`$ of the weight on $`\mathbf s_1`$, split evenly over its 5 polynomials, with $`1 - s_1`$ split evenly over the 6 polynomials of $`\mathbf s_2`$. Optimizing $`K`$, $`c_0`$, the integer $`J`$, the floor $`\lambda`$ and $`s_1`$ gives Table 8. The best $`s_1`$ is 0.045 at $`T = 9`$, falls to 0.033 near the peak and to 0.0315 at large $`T`$ at equal pieces. For every split it rises again at large $`T`$, to 0.248 at $`T = 10^9`$ and 0.43 at $`T = 10^{10}`$, because the factor $`\prod_m(1 + 9T/\sigma_m^2)^{w_m}`$ in $`c`$ is smaller on the wider block and its ratio between the blocks grows with $`T`$; at equal pieces the floor exceeds both $`1 + 9T/\sigma_m^2`$, so $`c_{\mathrm{eq}} = \lambda`$ and the weight does not enter $`c`$. The bound peaks at $`7.197`$ attempts at $`T = 913`$ for every split, with $`K = 5.447`$, $`c_0 = 0.05977`$, $`J = 6`$, $`\lambda = 2381`$ and $`s_1 = 0.03299`$, and at $`7.198`$ attempts at $`T = 899`$ at equal pieces, with $`K = 5.449`$, $`c_0 = 0.06011`$, $`J = 6`$, $`\lambda = 2309`$ and $`s_1 = 0.03300`$. At equal pieces it remains above one through $`T = 10^{12}`$, $`10^{15}`$ and $`10^{17}`$, with 3.922, 2.414 and 1.083 attempts and $`J = 5, 4, 3`$. It stays above one through $`T \approx 1.078 \cdot 10^{11}`$ for every split and through $`T \approx 1.277 \cdot 10^{17}`$ at equal pieces for every $`\eta = 1, 2, 3, 4`$; the every-split cutoff is $`1.0783, 1.0784, 1.0784, 1.0784 \cdot 10^{11}`$ for these $`\eta`$, and the equal-piece cutoff is $`1.2766 \cdot 10^{17}`$ for all four. Freeing the weight raises the peak from about 7.11 to about 7.20 and extends the cutoffs from $`7.37 \cdot 10^{10}`$ and $`1.255 \cdot 10^{17}`$ to the values just quoted.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

| $`T`$ | pieces | attempts | $`K`$ | $`c_0`$ | $`J`$ | $`\lambda`$ | $`s_1`$ |
|-|-|-|-|-|-|-|-|
| 9 | every split | 2.274 | 5.775 | 0.1581 | 3 | 0.4879 | 0.04506 |
| 9 | equal pieces | 2.539 | 5.798 | 0.1308 | 3 | 1.00 | 0.04434 |
| 17 | every split | 4.257 | 5.762 | 0.1730 | 5 | 0.8518 | 0.04480 |
| 17 | equal pieces | 5.594 | 5.769 | 0.1926 | 5 | 1.00 | 0.04497 |
| 35 | every split | 5.958 | 5.699 | 0.1716 | 6 | 3.292 | 0.04099 |
| 35 | equal pieces | 6.403 | 5.690 | 0.1840 | 6 | 3.270 | 0.04118 |
| 67 | every split | 6.623 | 5.651 | 0.1456 | 6 | 12.32 | 0.03794 |
| 67 | equal pieces | 6.749 | 5.649 | 0.1485 | 6 | 12.32 | 0.03796 |
| 100 | every split | 6.844 | 5.622 | 0.1286 | 6 | 27.78 | 0.03658 |
| 100 | equal pieces | 6.901 | 5.621 | 0.1297 | 6 | 27.78 | 0.03658 |
| 200 | every split | 7.062 | 5.570 | 0.1020 | 6 | 112.8 | 0.03491 |
| 200 | equal pieces | 7.076 | 5.569 | 0.1023 | 6 | 112.8 | 0.03491 |
| 500 | every split | 7.180 | 5.497 | 0.07410 | 6 | 712.5 | 0.03356 |
| 500 | equal pieces | 7.182 | 5.497 | 0.07413 | 6 | 712.5 | 0.03356 |
| 941 | every split | 7.197 | 5.445 | 0.05913 | 6 | 2530 | 0.03297 |
| 941 | equal pieces | 7.198 | 5.445 | 0.05913 | 6 | 2530 | 0.03297 |
| 955 | every split | 7.197 | 5.444 | 0.05881 | 6 | 2606 | 0.03295 |
| 955 | equal pieces | 7.198 | 5.444 | 0.05882 | 6 | 2606 | 0.03295 |
| 1000 | every split | 7.197 | 5.440 | 0.05785 | 6 | 2857 | 0.03292 |
| 1000 | equal pieces | 7.198 | 5.440 | 0.05785 | 6 | 2857 | 0.03292 |
| 2000 | every split | 7.175 | 5.381 | 0.04500 | 6 | 11,420 | 0.03249 |
| 2000 | equal pieces | 7.175 | 5.381 | 0.04500 | 6 | 11,420 | 0.03249 |
| 10000 | every split | 7.034 | 5.240 | 0.02484 | 6 | 282,500 | 0.03194 |
| 10000 | equal pieces | 7.034 | 5.240 | 0.02485 | 6 | 282,500 | 0.03194 |
| 100000 | every split | 6.722 | 5.031 | 0.01036 | 6 | 27,440,000 | 0.03169 |
| 100000 | equal pieces | 6.728 | 5.031 | 0.01037 | 6 | 27,460,000 | 0.03164 |
| 1000000 | every split | 6.320 | 4.812 | 0.004165 | 6 | 2,630,000,000 | 0.03199 |
| 1000000 | equal pieces | 6.374 | 4.813 | 0.004210 | 6 | 2,648,000,000 | 0.03155 |
| 1000000000 | every split | 1.651 | 3.976 | 8.156e-6 | 2 | 1.349e15 | 0.2481 |
| 1000000000 | equal pieces | 5.210 | 4.099 | 0.0002268 | 6 | 2.313e15 | 0.03151 |

**Table 8.** Attempts for one pass under checked inputs for key parts uniform on $`[-4, 4]`$, choosing $`K`$, $`c_0`$, the integer $`J`$, the floor $`\lambda`$ and the block weight $`s_1`$ on $`\mathbf s_1`$ to maximize. The weight is split evenly over the 5 polynomials of $`\mathbf s_1`$, with $`1 - s_1`$ split evenly over the 6 polynomials of $`\mathbf s_2`$. At equal pieces the floor is inactive where $`\lambda = 1`$ is quoted. Entries are rounded to four significant figures.

## Hidden commitment

When the commitment is hidden, a pass reveals the response on the five polynomials of $`\mathbf{s}_1`$ only. The response and key part on $`\mathbf{s}_2`$ never enter: at each fixed revealed response the hidden coordinates average out against their distribution, so the proofs run with $`m`$ over the five polynomials of $`\mathbf{s}_1`$, with $`\bar{n} = 5 \cdot 256 = 1,280`$ coefficients and width 124,000. All four theorems hold with their premises read on the shown block. The hard key parts of Theorems 1 and 3 keep the premise of the second row of Table 1: both blocks have width at least 1.41 and form a hard pair. Only the width $`\rho_1 \ge 1.41`$ on the shown block enters, so the worst case is $`\rho_1 = 1.41`$. For the tilt-well key parts of Theorems 2 and 4 with $`\eta = 4`$, the shown block has $`\rho_1^2 = 20/3`$ and $`\delta = 0.205`$. The constants $`b_0`$ are then 0.002848 for hard real Gaussian key parts, 0.002472 for hard discrete Gaussian key parts, 0.005215 for key parts uniform on $`[-4, 4]`$, and 0.005019 for discrete Gaussian key parts of width 2.58.

**Free inputs.** With a hidden commitment, Theorems 1 and 2 give Table 9. At $`T = 9`$ every row is under 2.4 attempts, and at $`T = 17`$ every row is at most 11, against 12,000 to 3,890,000 in Table 1. The local-test bounds are also small: at the parameters of Table 9 they give at least 1.47, 2.03 and 2.98 attempts for the hard discrete Gaussian row, 1.83, 2.93 and 5.11 for the uniform row, and 2.38, 4.75 and 10.7 for the width 2.58 row, at $`T = 9, 13, 17`$. Thus the hidden commitment removes essentially all free-input counts; the checked-input counts below remain meaningful because they use the standard's tests.

| Attempts at least | $`T = 9`$ | $`T = 13`$ | $`T = 17`$ | $`T = 25`$ |
|-|-|-|-|-|
| hard key parts, real Gaussian | 1.54 | 2.22 | 3.45 | 10.1 |
| hard key parts, discrete Gaussian | 1.48 | 2.04 | 3.01 | 7.66 |
| key parts uniform on $`[-4, 4]`$ | 1.84 | 2.94 | 5.13 | 19.3 |
| discrete Gaussian of same deviation, 2.58 | 2.39 | 4.79 | 11.0 | 79.6 |

**Table 9.** Error $`2^{-64}`$, hidden commitment, width 124,000 on the five $`\mathbf{s}_1`$ polynomials and $`\bar{n} = 1,280`$, any distribution of challenges. The rows and parameters are those of Table 1, with weight 1 on the shown block. The first two rows judge the hardness of key parts by the estimate of [the continuous file](reject-gauss.md#from-hard-key-parts-to-b_0). Entries are rounded to three significant figures. All rows are also [computed](../../code/calc/bounds/reject-discrete.py).

**Checked inputs.** With a hidden commitment, Theorem 3 gives Table 10. The bound peaks at $`8.10 \cdot 10^{15}`$ attempts at $`T = 10,458`$ for every split and at $`9.44 \cdot 10^{18}`$ at $`T = 5,009`$ at equal pieces. It stays above one through $`T \approx 3.15 \cdot 10^6`$ for both splits; at $`T = 3,100,000`$ the optimized exponent is 0.404 and at $`T = 3,200,000`$ it is -0.514. The opened peaks are $`4.72 \cdot 10^{34}`$ at $`T = 2,979`$ and $`5.41 \cdot 10^{40}`$ at $`T = 1,324`$, so hiding $`\mathbf{s}_2`$ lowers the peak by about 19 and 22 orders of magnitude. The cutoff is about twice as far because $`\bar{n}`$ is smaller and $`\beta = e^{2.1T\bar{n}r}`$ is much smaller, so $`x`$ stays below one longer.

| $`T`$ | pieces | attempts | $`K`$ | $`\varsigma`$ | $`J`$ | $`\lambda`$ |
|-|-|-|-|-|-|-|
| 9 | every split | 1.17 | 7.308 | 0.7215 | 2 | 0.3689 |
| 9 | equal pieces | 1.17 | 7.308 | 0.7216 | 2 | 1.00 |
| 17 | every split | 1.34 | 7.379 | 0.7408 | 2 | 0.3700 |
| 17 | equal pieces | 1.34 | 7.380 | 0.7411 | 2 | 1.00 |
| 35 | every split | 1.84 | 7.458 | 0.7622 | 2 | 0.3725 |
| 35 | equal pieces | 1.84 | 7.460 | 0.7628 | 2 | 1.00 |
| 67 | every split | 3.18 | 7.525 | 0.7808 | 2 | 0.3771 |
| 67 | equal pieces | 3.21 | 7.529 | 0.7819 | 2 | 1.00 |
| 100 | every split | 5.55 | 7.563 | 0.7919 | 2 | 0.3820 |
| 100 | equal pieces | 5.67 | 7.569 | 0.7933 | 2 | 1.00 |
| 150 | every split | 12.7 | 7.600 | 0.8027 | 2 | 0.3897 |
| 150 | equal pieces | 13.3 | 7.609 | 0.8047 | 2 | 1.00 |
| 191 | every split | 24.7 | 7.619 | 0.8090 | 2 | 0.3962 |
| 191 | equal pieces | 26.7 | 7.631 | 0.8113 | 2 | 1.00 |
| 207 | every split | 31.9 | 7.626 | 0.8110 | 2 | 0.3987 |
| 207 | equal pieces | 35.0 | 7.638 | 0.8135 | 2 | 1.00 |
| 500 | every split | 2,460 | 7.678 | 0.8323 | 5 | 0.4475 |
| 500 | equal pieces | 4,130 | 7.705 | 0.8365 | 5 | 1.00 |
| 1000 | every split | 1.14e6 | 7.690 | 0.8476 | 9 | 0.5386 |
| 1000 | equal pieces | 7.08e6 | 7.733 | 0.8528 | 9 | 1.00 |
| 1324 | every split | 3.00e7 | 7.671 | 0.8535 | 11 | 0.6199 |
| 1324 | equal pieces | 5.51e8 | 7.734 | 0.8588 | 12 | 1.00 |
| 2979 | every split | 1.42e12 | 7.636 | 0.8714 | 22 | 1.013 |
| 2979 | equal pieces | 7.95e15 | 7.685 | 0.8736 | 26 | 1.00 |
| 5000 | every split | 4.19e14 | 7.583 | 0.8837 | 29 | 1.744 |
| 5000 | equal pieces | 9.44e18 | 7.594 | 0.8809 | 43 | 1.00 |
| 10000 | every split | 8.02e15 | 7.500 | 0.9016 | 36 | 5.023 |
| 10000 | equal pieces | 1.76e17 | 7.497 | 0.9003 | 41 | 4.079 |
| 100000 | every split | 2.25e12 | 7.202 | 0.9657 | 30 | 635.9 |
| 100000 | equal pieces | 2.29e12 | 7.202 | 0.9657 | 30 | 634.7 |
| 1000000 | every split | 3.96e7 | 6.052 | 0.9970 | 19 | 1.075e5 |
| 1000000 | equal pieces | 4.01e7 | 6.052 | 0.9970 | 19 | 1.074e5 |
| 3000000 | every split | 3.18 | 1.836 | 0.9970 | 2 | 1.050e7 |
| 3000000 | equal pieces | 3.19 | 1.836 | 0.9970 | 2 | 1.053e7 |

**Table 10.** Attempts for one pass under checked inputs for discrete Gaussian key parts with a hidden commitment, choosing $`K`$, $`\varsigma`$, the integer $`J`$ and the floor $`\lambda`$ to maximize. Only the five $`\mathbf{s}_1`$ polynomials are shown; $`\bar{n} = 1,280`$ and width 124,000. The key part has width at least 1.41 on the shown block. At equal pieces the floor is inactive where $`\lambda = 1`$ is quoted. Entries are rounded to three significant figures, except $`K`$, $`\varsigma`$ and $`\lambda`$, which are rounded to four.

**Key parts drawn like ML-DSA keys.** With a hidden commitment, Theorem 4 gives Table 11. The bound peaks at 7.152 attempts at $`T = 1422`$ for every split and at 7.163 at $`T = 1127`$ at equal pieces. It stays above one through $`T \approx 6.47 \cdot 10^{11}`$ for every split and through $`T \approx 1.277 \cdot 10^{17}`$ at equal pieces for every $`\eta = 1, 2, 3, 4`$. At equal pieces the rows $`T = 10^{12}`$, $`10^{15}`$ and $`10^{17}`$ give 3.922, 2.414 and 1.083 attempts with $`J = 5, 4, 3`$, the same as the opened bound with free block weights (Table 8). At large $`T`$ the opened optimum has weights proportional to $`p_mB_m`$ and its $`\lambda`$ is 31.7 times the hidden $`\lambda`$, while its $`b_0`$ is larger by the square root of that factor, leaving the dominant terms invariant. The hidden every-split cutoff $`6.47 \cdot 10^{11}`$ exceeds the opened all-weights cutoff $`1.078 \cdot 10^{11}`$ because the opened $`c`$ carries the factor $`(1 + 9T/\sigma_2^2)^{w_2}`$ from the narrow $`\mathbf{s}_2`$ block, which grows with $`T`$; the hidden block is the wider $`\mathbf{s}_1`$ block. The peak lies above Table 7's 7.113 and 7.114 but below Table 8's 7.197 and 7.198 because the narrow $`\mathbf{s}_2`$ block, whose $`B_m`$ is much larger and drives the square and tail terms, is gone, while no weight is left to optimize.

| $`T`$ | pieces | attempts | $`K`$ | $`c_0`$ | $`J`$ | $`\lambda`$ |
|-|-|-|-|-|-|-|
| 9 | every split | 1.128 | 5.460 | 0.4185 | 2 | 0.3854 |
| 9 | equal pieces | 1.131 | 5.464 | 0.3006 | 2 | 1.00 |
| 17 | every split | 1.277 | 5.532 | 0.1756 | 2 | 0.4010 |
| 17 | equal pieces | 1.289 | 5.541 | 0.1268 | 2 | 1.00 |
| 35 | every split | 1.835 | 5.639 | 0.07632 | 2 | 0.4330 |
| 35 | equal pieces | 1.936 | 5.655 | 0.05933 | 2 | 1.00 |
| 67 | every split | 3.615 | 5.675 | 0.08445 | 4 | 0.5622 |
| 67 | equal pieces | 4.387 | 5.700 | 0.07929 | 4 | 1.00 |
| 100 | every split | 5.118 | 5.643 | 0.1025 | 5 | 0.9446 |
| 100 | equal pieces | 6.699 | 5.639 | 0.1258 | 6 | 1.00 |
| 200 | every split | 6.542 | 5.574 | 0.1026 | 6 | 3.540 |
| 200 | equal pieces | 6.994 | 5.567 | 0.1109 | 6 | 3.526 |
| 500 | every split | 7.058 | 5.497 | 0.07939 | 6 | 22.32 |
| 500 | equal pieces | 7.132 | 5.496 | 0.08043 | 6 | 22.32 |
| 941 | every split | 7.141 | 5.444 | 0.06394 | 6 | 79.37 |
| 941 | equal pieces | 7.162 | 5.444 | 0.06419 | 6 | 79.37 |
| 955 | every split | 7.142 | 5.443 | 0.06361 | 6 | 81.75 |
| 955 | equal pieces | 7.162 | 5.443 | 0.06385 | 6 | 81.75 |
| 1000 | every split | 7.144 | 5.439 | 0.06259 | 6 | 89.65 |
| 1000 | equal pieces | 7.162 | 5.439 | 0.06281 | 6 | 89.65 |
| 2000 | every split | 7.146 | 5.381 | 0.04883 | 6 | 358.7 |
| 2000 | equal pieces | 7.151 | 5.380 | 0.04888 | 6 | 358.7 |
| 10000 | every split | 7.023 | 5.240 | 0.02701 | 6 | 8885 |
| 10000 | equal pieces | 7.024 | 5.240 | 0.02701 | 6 | 8885 |
| 100000 | every split | 6.725 | 5.031 | 0.01129 | 6 | 8.645e5 |
| 100000 | equal pieces | 6.725 | 5.031 | 0.01129 | 6 | 8.646e5 |
| 1000000 | every split | 6.371 | 4.813 | 0.004584 | 6 | 8.337e7 |
| 1000000 | equal pieces | 6.373 | 4.813 | 0.004585 | 6 | 8.340e7 |
| 1000000000 | every split | 4.038 | 4.086 | 0.0001453 | 5 | 6.111e13 |
| 1000000000 | equal pieces | 5.210 | 4.099 | 0.0002479 | 6 | 7.289e13 |
| 100000000000 | every split | 1.077 | 3.215 | 1.205e-7 | 2 | 6.085e17 |
| 100000000000 | equal pieces | 4.368 | 3.560 | 2.705e-5 | 5 | 6.531e17 |
| 1000000000000 | every split | 0.9992 | 1.111 | 2.986e-7 | 2 | 1.275e22 |
| 1000000000000 | equal pieces | 3.922 | 3.264 | 7.848e-6 | 5 | 6.138e19 |
| 1000000000000000 | every split | 0.9708 | 0.01000 | 1.242e-6 | 2 | 9.999e34 |
| 1000000000000000 | equal pieces | 2.414 | 2.217 | 6.864e-8 | 4 | 4.922e25 |
| 100000000000000000 | every split | 0.7272 | 0.01000 | 5.844e-7 | 2 | 1.000e39 |
| 100000000000000000 | equal pieces | 1.083 | 1.263 | 2.540e-10 | 3 | 4.325e29 |

**Table 11.** Attempts for one pass under checked inputs for key parts uniform on $`[-4, 4]`$ with a hidden commitment, choosing $`K`$, $`c_0`$, the integer $`J`$ and the floor $`\lambda`$ to maximize. Only the five $`\mathbf{s}_1`$ polynomials are shown; $`\bar{n} = 1,280`$ and width 124,000. At equal pieces the floor is inactive where $`\lambda = 1`$ is quoted. Entries are rounded to four significant figures.

## Local tests

Theorems 1 and 2 also hold without free inputs for local tests under honest play, in the sense of [the continuous file](reject-gauss.md#local-tests-need-no-free-inputs): each party keeps or drops its state alone, by independent coins and with no shared dealt secret, and the attempt passes when all keep theirs, with no further check on the sum. Let $`U_j`$ be the per-party factor whose product the proof bounds: $`e^{\xi-\kappa}`$ in Theorem 1 and $`Ue^{\bar n/2^{112}}`$ in Theorem 2. If $`Tx \lt 1`$, the same hypotheses give

```math
p \le \frac{(e^{\xi-\kappa}/(1-x))^T}{1-Tx}
\quad\text{and}\quad
p \le \frac{(Ue^{\bar n/2^{112}}/(1-x))^T}{1-Tx}.
```

**Proof.** At fixed data let $`m_j`$ be the chance that party $`j`$ keeps. The chance of a pass is $`\prod_j m_j`$. For party $`j`$, the others' chance of a pass is $`M = \prod_{i\ne j}m_i`$, and $`p' = m_jM`$. When $`M \gt 0`$, the intermediate inequality of step 5, before its last division by $`1-x`$, is $`p' \le U_jM/(1-x) + xp'`$; it gives $`m_j \le U_j/(1-x) + xm_j`$. Put $`a_j = U_j/(1-x)`$. Then $`(m_j - a_j)_+ \le xm_j`$; when $`M = 0`$ the same term vanishes. A product exceeds another by at most what each factor adds, so

```math
\prod_jm_j \le \prod_ja_j + \sum_j(m_j - a_j)_+\prod_{i\ne j}m_i
\le \prod_ja_j + xT\prod_jm_j.
```

Hence $`\prod_jm_j \le \prod_ja_j/(1-Tx)`$. Averaging over the data and using $`\prod_jU_j \le e^{T(\xi-\kappa)}`$ in Theorem 1 or $`\prod_jU_j \le (Ue^{\bar n/2^{112}})^T`$ in Theorem 2 gives the bounds. $`\square`$

At the parameters of Table 1, the local-test bounds give at least 44, 740 and 20,000 attempts for the second row, 41, 590 and 12,000 for the third, and 326, 24,000 and 3,800,000 for the fourth, at $`T = 9, 13, 17`$.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup> The first row is the continuous bound and keeps its counts.

## How tight, and what is left out

The cut test of the continuous file works on the integers. Its moments are at most the continuous ones whenever $`\mathcal{M}(\zeta) \le e^{\rho^2\zeta^2/2}`$, since the exponential of a square is a Gaussian mean of exponentials of linear forms. With equal pieces and discrete Gaussian key parts at the hard pair $`(1.41, 6.3)`$ it passes at least once in 250, 15,200 and 1,950,000 attempts at $`T = 9`$, 13 and 17, and for stock key parts, at the widest budget of $`2^{19}`$ on $`\mathbf{s}_1`$, once in 7,400 at $`T = 9`$, for every challenge. With checked inputs, at the same hard pair, a joint test passes at least once in 5, 11 and 22 attempts, and with key parts equal to 0 every attempt may pass. For stock key parts the joint test passes at least once in 11, 31 and 90 attempts, so the third row needs free inputs too.<sup>[Lean](../../lean/LowerBounds/Reject/Discrete/Witness/Mldsa.lean)</sup> Under half of the gap between 40 and 7,400, in the exponent, is the worst challenge: on 100 random ones the cut passes once in 760 attempts or fewer.<sup>[computed](../../code/calc/bounds/reject-discrete.py)</sup>

The following cases are not covered.

- Nonces on balls or boxes, and pieces narrower than 3, make up a separate class. Boxes are treated in [the case of no error](reject.md), and real pieces of any distribution in [a further file](any-law.md).
- With a hidden commitment, only the five $`\mathbf{s}_1`$ polynomials are revealed, and the counts there are much smaller; [the hidden-commitment section](#hidden-commitment) records them.
- The second row does not cover hard pairs with a width below 1.41, or with several widths on one block.
- Key parts uniform on $`[-\eta, \eta]`$ are covered for every integer $`\eta \ge 1`$ by the lemma, and sums of independent tilt-well values by the sum lemma. Lean proves only the case $`\eta = 4`$ of the lemma.
- Checked inputs on the integers are covered by Theorem 3 for discrete Gaussian key parts and by Theorem 4 for key parts drawn like ML-DSA keys. At $`\lambda = 8/27`$ the latter is limited by its square term to moderate $`T`$: for the parameters of Table 4 ($`\eta = 4`$) and the best integer $`J`$, through $`T = 29`$ for every split and $`T = 55`$ at equal pieces, and vacuous at $`T = 67`$; narrower key parts extend this, as Table 5 records. Choosing the floor $`\lambda`$ removes this ceiling: with the best $`J`$ and $`\lambda`$ the theorem is nontrivial through $`T = 32,236`$ for every split and $`T = 32,242`$ at equal pieces for every $`\eta = 1, 2, 3, 4`$, and at large $`T`$ the binding condition is $`x \lt 1`$. Choosing $`K`$ and $`c_0`$ as well raises the peak to about 7.11 attempts near $`T = 950`$ and extends the range to $`T \approx 7.37 \cdot 10^{10}`$ for every split and $`T \approx 1.255 \cdot 10^{17}`$ at equal pieces (Table 7); choosing the block weight as well raises the peak to about 7.20 attempts near $`T = 900`$ and extends the range to $`T \approx 1.08 \cdot 10^{11}`$ for every split and $`T \approx 1.28 \cdot 10^{17}`$ at equal pieces (Table 8). With a hidden commitment the Theorem 3 peak falls to $`8.10 \cdot 10^{15}`$ or $`9.44 \cdot 10^{18}`$ attempts with cutoff $`T \approx 3.15 \cdot 10^6`$, and the Theorem 4 peak is about 7.16 attempts with cutoffs $`6.47 \cdot 10^{11}`$ for every split and $`1.277 \cdot 10^{17}`$ at equal pieces; [the hidden-commitment section](#hidden-commitment) gives the tables. [Theorem 2 on any distribution](any-law.md#2-the-envelope-with-an-error) also holds on the integers, but gives no count.
- As in the continuous case, the model does not cover steered challenges or keys screened at generation.

## What Lean covers

[The statement](../../lean/LowerBounds/Reject/Discrete/Statement.lean) formalises the model as written. Both theorems, the lemma for $`\eta = 4`$, the six counts and [five examples](../../lean/LowerBounds/Reject/Discrete/Witness/Mldsa.lean) from the section above are proved: the local cut and the joint test, each on both kinds of key part, and key parts equal to 0. The theorems are proved for all splits of the variance among parties and polynomials, and the examples at equal pieces. The widths are hypotheses, as is the line of hard pairs for the second row. The general interval lemma, its sum, the local-test corollary and Theorems 3 and 4 are not formalized in Lean; the lift lemmas of Theorem 3 are.
