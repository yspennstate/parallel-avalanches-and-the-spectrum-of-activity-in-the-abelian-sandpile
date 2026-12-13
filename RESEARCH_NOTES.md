# What remains to be proved on the parallel clock

These notes record the main steps, limits and remaining analytical targets of the paper. They concern the Abelian sandpile question arising in the parallel avalanche discussion of the author's manuscript on activated random walk, with the driven equilibrium convention of the paper. No claim here settles the general problem of self-organized criticality or all possible meanings of a noise spectrum.

## A sufficient next estimate

Let $m$ be the mean number of physical ticks per addition, including the drive tick. Let $\kappa$ be $5/4,\beta,2$ in dimensions two, three and four. A comparison on every intermediate frequency sequence would imply $m A_L\ge L^{p_d-o(1)}$, where one can take

$$
 p_2=61/48,\qquad p_3=3-\beta+\min\{1,(2\beta-1)(3-\beta)/(2\beta)\}\ge34/15,\qquad p_4=4.
$$

A bound $m\int_I f_Y\le L^{p_d-\chi}$ with any fixed $\chi>0$ on even one intermediate octave $I=[a,2a]$ contradicts that comparison. This is a sufficient goal. A different way to separate two portions of the spectrum could also work.

In dimension four write $a=L^{-\delta}$. Pick $0<\epsilon<\delta$ with $\epsilon+7\delta<2$. Label the successive firings at each vertex by the successive waves containing it. Use (29.3) to count the sites of each wave that fail the isolated burning update at their assigned physical times. Separate the firings assigned to waves with more than $L^\epsilon$ failures. Call this record $Y'$ and its work per drive $W_{\rm bad}$. Keep the original ticks, inserting zeros for removed counts.

The complementary record satisfies the desired saving. A full comparison would force

$$
m\int_I f_{Y'}\ge L^{4-o(1)},\qquad
\mathbb E W_{\rm bad}^2\ge L^{4+\delta-o(1)} .
$$

The second condition follows by splitting short and long drives for a filter supported near $I$. An upper bound on this second moment with a fixed power saving would suffice. It may be considerably easier to save power directly on the filtered counts by retaining their phases. An estimate of the second moment of total work alone has exponent six and is inadequate. The quantity $W_{\rm bad}$ includes every firing in a selected wave, even at a vertex where the update was correct.

In dimension three the corresponding sufficient target can be restricted to drives with more than $L^\epsilon$ distinct sites firing repeatedly if $\epsilon+5\delta<p_3-2$. The proof of the finer four-dimensional restriction costs a factor $K$ when summing marked pulses. The current bound on this factor is too expensive in dimension three. In the plane the new upper estimate starts with a factor $L^2$, already larger than the available lower exponent. This obstacle remains even before accounting for the number of waves.

## Why the new steps work

1. **Single waves.** A square switch on a marked tree changes a depth difference by two. It preserves the vertex partition when used as an involution. A separate bounded-multiplicity construction forces the switch into a block visited several times. That construction is allowed to change the vertex partition. It is used only for counting under a positive tilted measure. The path outside the modified block shortens by discarding excursions. The sink component is never attached to the active tree.

2. **Stationary serial counts.** A finite difference with even lag samples a bounded number of input ticks. Each tick is in at most one serial wave. This handles dependence between successive waves and drives in the high-frequency bound. The lower bound tests the small initial layers of large waves against their whole-wave average. The support of the small averaging kernel is strictly inside the chosen wave. The larger kernel may overlap other waves since their counts are nonnegative. These statements together rule out a single inverse-frequency amplitude.

3. **Delayed signals.** After specifying a small set of exceptional roots and their times, burn all other sites by their ordinary threshold. Even for a choice made after observing the drive, one can use the uniform forest law separately for each prescription and take a union bound. In a high moment the negative marks far from every positive mark and every root must each send a unit along a long tree path. The sum of squared charges across toggles pays for all these units. The estimate on the number of detours applies to a tree at a designated finite root. A path in the physical sink tree can join distant boundary sites in two edges and is excluded from this step.

4. **Concentration.** In four dimensions local exposure of tree paths gives a bound on the centered pile height summed with arbitrary bounded weights on a cube. Applying it to dyadic shells of the Green kernel and truncating at the avalanche radius produces a wave-count estimate uniform in the outer box. In three dimensions an ancestor formula separates adjacent parent events from unicycle contributions. The determinant change, control of the cycle attachment measure and a local Wilson exploration all matter. The local potential with the Green kernel killed on a smaller box controls all the waves contained there, even if the full avalanche exits. The complete arguments are in Sections 26–28. The exponents of logarithms and of the stretched exponential are upper estimates with slack.

5. **What the examples test.** Order-independence fixes the final odometer. Actual arrival times need not follow even two coincident isolated clocks. Proposition 86 produces a shift proportional to side length on a positive fraction of sites. Proposition 87 leaves a positive density of local failures in both waves with just two waves in total. These are deterministic constructions. Their frequency under the recurrent law is not estimated. In particular they do not disprove a probabilistic estimate on the exceptional record.

## Other tests and limits

- The four-dimensional estimate for the beginning of an avalanche extends to windows decaying faster than $t^{-3/2}$ and equal to a nonzero value at zero by continuity. The constant window of the complete pulse is outside this argument. Time reversal is not justified. For instance, drive a corner of a four-dimensional box with heights seven on $z_1+z_2+z_3\le L-1$ and four elsewhere, in coordinates starting at zero. The pile passes the burning test by minimizing coordinate sum. A single wave fills precisely the indicated region by Manhattan layers. Sites outside have at most three incident inputs. Its first layer has size one and its final layer has $\binom{L+1}{2}$ sites.
- A formal check on possible Fourier estimates comes from reducing heights modulo $2d$. Write $R_t$ for the sum of reduced heights just before tick $t$, $I_t$ for the addition indicator, and $B_t$ for the number of grains lost to the sink. Since no height reaches $4d$, conservation gives $2d(Y_{t+1}-Y_t)=I_t-B_t-(R_{t+1}-R_t)$. This identity is exact. Controlling the off-diagonal correlations of the residue changes remains a separate problem. An upper bound on the total variation obtained by summing absolute changes discards cancellation.
- Concentration of the number of waves and estimates for the full area, duration and work do not by themselves impose a regular time profile. To see the issue abstractly, take a random integer radius with $\Pr(R\ge r)=r^{-2}$ up to $L$, duration $D=R^2$, and positive pulse counts $\lfloor D(2+\cos(\Omega t+\Phi))\rfloor$ with uniform phase and an independent log-uniform frequency on $[L^{-2},1]$. The total work has order $R^4$. The event $R=L$ already puts expected pulse power of order at least $L^4/(\omega\log L)$ on fixed polynomial interior bands by averaging the central lobe of the shifted Fourier sum over $\Omega$. Indeed a window of width $c/L^2$ about $\omega$ gives coherent amplitude of order $L^4$ in one phase component. Phase averaging removes cross terms, and rounding changes the amplitude by at most $L^2$. This example tests the use of moment bounds alone. It is not a model of legitimate sandpile firing.
- A joint stationary coupling of the two clocks is different from aligning the records by common drive boundaries. The final estimates of Section 29 distinguish a stationary coupling estimate from a separate time-displacement statement for one drive. The latter assumes a comparison for its pulse power and does not follow merely from a stationary comparison.

## Review status

The arguments and examples were checked in many separate passes by AI agents working in batches. The checks included local counting, the conditioning in the burning bijection, cycle variation, sign conventions, parameter ranges, filter support, exceptional probabilities and finite simulations. These checks share a research context and do not constitute outside peer review. In particular, independent readers should examine the three-dimensional attachment estimate, the uniformity of the local Wilson exploration, the simultaneous-mark injections and the high-moment argument for adaptive choices of roots. Exact equation labels in the source are eq:3mu, eq:threelocalincrement, eq:jointmarks and eq:sparserepeatmoment.

The paper addresses an upper-tail aspect of the question about the number of firings at the origin raised by Hutchcroft and Sousi after Corollary 1.9 of [their paper](https://arxiv.org/abs/2010.15830). It gives no matching lower tail for the number of waves. For the separate probability that a distant site fires in infinite volume, [Bhupatiraju, Hanson and Járai](https://arxiv.org/abs/1602.06475) already give a stronger logarithmic lower bound in dimension four than the elementary corollary of the new tail bound. No novelty claim for that site estimate is intended.
