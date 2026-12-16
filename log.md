# PC-90044 · 16 December 2026 UTC

10:52–10:54. Checked #730 and the revised c6432966 protocol,
and compared the withdrawn schedule. No use of the old numerical
targets. Read Xu on bounded forms, locality, spectral transform
and tracial realization. The direct sum over matter primaries
looks hard to truncate; the laboratory gates cannot simply be
projected to the opening corner. Try a full-space norm estimate
in the length representation with Brownian heat paths.
Split the annihilation integral with the removed fraction
p/(q+p) of total momentum and use the weight 1-exp(-2bQ)
to leave a Bose integral rather than a particle-number factor.

10:54–10:56. After translating the path endpoint the random
coefficient t/∫exp(-W) is bounded by exp(mean W). Combine the
two complementary energy weights before taking the expectation.
This gives <9.21 for the physical field. Use one-sided heat
peeling for high laboratory energies, Taylor at the six small
pulses and a Chebyshev expansion for the larger opening.
For the remaining continuum problem turn the two boundary
words into a single trace using Xu. Approximate discontinuous
functions in trace L2, not operator norm. On the resulting
one-sided heat words all momentum integrals should factor
exactly for each Wick pairing including crossings.

10:57–10:59. For each like-species Wick pair the momentum
integral is exactly the inverse square of an exponential
path integral. A mesh containing all insertions preserves
the numerator and both endpoints. Use the Gaussian maximum
to control the bad event. On a sharp energy interval trace
L2 smoothing is possible by the explicitly known trace
measure. For the hot cutoff only one end sees the removed
tail; a symmetric 0.09 physical heat still leaves 0.36
available there. Rational budget: each lab leakage below
1.10e-20 and each Taylor error below 7.13e-22; opening below
1.30e-19. Three insufficient alternative budgets detected.
No exact occupation projection is imposed on the original
protocol.

10:58–11:00. Calculated the vacuum normalization by nested
Gauss–Legendre rules with Arb balls; used the analytic
ellipse estimate twice, before taking the absolute square
in the outer integral. Refined both orders and precision.
The discrete Wick test uses the rational unnormalized Fock
basis versus recursive pairings on 511 two-color words.
The alternating four-letter word gives 153/50, whereas
dropping crossings would give zero.

11:00–11:04. Wrote the proof. Checked the factors of six
and two in the heat, field and Choi conventions. On the
input use H_L + H_R = 2 H_R. On the trace space the
physical left algebra acts by right multiplication in
reverse word order. Verified the cutoffs commute only
where required; projections are not inserted between
the actual gates. Rechecked the no-insertion case, empty
pairing sets, and the Gaussian tail on the interpolant.

11:05–11:07. Independent Simpson quadrature with length
integrated first in the Bessel cosine formula and an
incomplete beta window gives 0.4562055109815 for the mass;
applying heat twice would give 0.405216831. Checked ellipse
and tail constants. Checked the final Arb enclosure also
with orders 210 and 185 at 320 bits. No approximation to
the loaded output is used. The integral construction can
be very expensive; the PPT sign remains open here.
