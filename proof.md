# A full-space error budget and a scalar path integral for the loaded C28 receiver

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / Partial result for [Physics Commons PC-90044](https://github.com/OpenRSI-Foundation/physics-commons/issues/730)

We use the **revised** [three-pulse protocol on each side](https://github.com/JHollenb/physics-commons-results/tree/c6432966eb4efc25ec5fa303a1feca02bc2439be/wave-three/gravity/jt-loaded-receiver),
including the half normalization, injection of the opening
only inside C28, and the full two-qubit readout. No estimates
from the superseded schedule are assumed.

**Theorem 1.** On the entire two-species Hilbert space,
$\|B_i^c\|<9.21$. Make the following changes only in the
approximation:

1. Cut the hot end of each laboratory transition at boundary
   energy 128. Replace each of the six exponentials by its
   Taylor polynomial through degree 14.
2. Use the degree-96 Chebyshev truncation of $e^{ix}$ on
   $[-48,48]$ at the self-adjoint phase of the opening.

Keep the exact packet. The resulting unnormalized reduced
matrix $\widetilde J$ satisfies
$$
   \|\widetilde J-J_1\|_1<4.1\cdot10^{-19}.
$$
The same error bounds the shift of the least eigenvalue
after partial transpose. The **ket** calculation uses at
most 84 signal and 192 support particles and never needs
boundary energy above 128. This error does not cover further
quadrature or rounding.

**Theorem 2.** The entries of $J_1$ admit a reduction to
finite sums of compact scalar integrals with arbitrarily
small, effectively bounded error. This requires **no primary
truncation**. For each heat word, all Fock momenta can be
integrated out exactly, including crossing contractions.
We give a mesh error bound and handle the sharp projection
in trace $L^2$. In particular a procedure testing both
strict signs terminates if the least eigenvalue is nonzero.

This is a reduction, not an evaluation of the sign. The
bounds can require very large integrals. We also certify
the input normalization separately. The structural results
used below are from [Xu, v1](https://arxiv.org/pdf/2611.15452v1)
for the canonical JT representation.


\newpage

## 1. A weighted annihilation bound

In the right length gauge, put $L=L_0$,
$g(p)=\sqrt p$, and
$$
                 B(t)=e^{-tL} e^{-x}\Phi_c(g)e^{-tL}.
$$
Here $x=\ell$ and $t$ is heat time for $L$, so the problem
uses $t=0.45/6$. Use the given strong cutoff limit, first
with $\mathbf1_{[1/N,N]}g$. Our normalization omits Xu's
factor 2 at weight one. Separate the chosen species from
spectators, still including all momenta in $Q$.

For $a,b>0$ the following form estimate holds, also with
the cutoff:
$$
 |\langle e^{-aQ}u,a_c(g)e^{-bQ}v\rangle|
 \le \frac{\pi}{\sqrt{24}\,b}\,
       \|e^{-aQ}u\|\,\|(1-e^{-2bQ})^{1/2}v\| .                 \tag{1}
$$
In the term removing a particle of momentum $p$ from
$n+1$ particles of species $c$, let $q$ be the sum of
all momenta left, including spectators. Split
$\sqrt{(n+1)p}\,e^{-b(q+p)}$ into
$$
 \sqrt{\frac{(n+1)p}{q+p}}\sqrt{1-e^{-2b(q+p)}}
             \quad\text{and}\quad
 \sqrt{\frac{q+p}{e^{2b(q+p)}-1}} .
$$
Apply Cauchy–Schwarz in all sectors and variables,
putting the first factor on $v$. By symmetry, on squaring
and integrating that factor's momentum fraction sums to
the fraction carried by the chosen species, at most one.
The integral of the second factor squared in $p$ is bounded by
$$
   \int_0^\infty \frac{y\,dy}{e^{2by}-1}
     =\frac{1}{4b^2}\sum_{j=1}^\infty j^{-2}
     =\frac{\pi^2}{24b^2}.
$$
This proves (1). The complementary energy weight on $v$
will be retained rather than replaced by 1.

### Heat representation

For standard Brownian motion $W$ starting at zero write
$$
     A_t(x,W)=\int_0^t e^{-x-W_s}ds,\qquad
     (e^{-tL}\psi)(x)=
          \mathbb E[e^{-(Q+2)A_t(x,W)}\psi(x+W_t)].
$$
This follows fiberwise from the nonnegative form product
formula as in Xu, Section 4.2: the kinetic factors give
Gaussian increments, the potential factors give Riemann
sums along continuous paths, and the exponential is bounded
by 1. Test on bounded compact length data and extend by
$L^2$ contraction.


\newpage

## 2. From the matter estimate to the full heat sandwich

We claim
$$
 \boxed{\displaystyle
  \|B(t)\|\ \le\
       \frac{\pi}{t\sqrt{24}}\,e^{t/6}
          \left(1+\sqrt{\frac{t}{6\pi}}\right).}                \tag{2}
$$
Take a quadratic form on finite-sector tests and use
independent paths $W,W'$ on the two sides. In (1) take
$a=A_t(x,W)$, $b=A_t(x,W')$. Drop the common scalar
damping $e^{-2(a+b)}$. The creation term is conjugate
after averaging. Use $2uv\le u^2+v^2$ on the two norms
and Jensen's inequality
$$
         t e^{-x}/b \le Y(W')=
               \exp\left(t^{-1}\int_0^t W'_s\,ds\right).
$$
This random factor has mean $\mu=e^{t/6}$ since the log
has variance $t/3$. For the first squared norm integrate
out $W'$; for the second discard the unused $W$ and rename
$W'$ to $W$. Thus the absolute quadratic form times
$t\sqrt{24}/\pi$ is bounded by
$$
 \int dx\,\mathbb E
  \left\langle\psi(x+W_t),
   \big[\mu e^{-2aQ}+Y(W)(1-e^{-2aQ})\big]\psi(x+W_t)
  \right\rangle .
$$
This is at most $\mathbb E\max(\mu,Y)\|\psi\|^2$ by translation
in $x$ for fixed path. These integrability estimates justify
the path integrals and Fubini, first with momentum cutoffs.
With $v=\sqrt{t/3}$ and $\mathcal N$ the standard normal CDF,
completing the square gives
$$
 \mathbb E\max(\mu,Y)=2\mu\,\mathcal N(v/2)
       \le \mu(1+v/\sqrt{2\pi}).
$$
The cutoff forms are self-adjoint. Passing to their strong
limit (Xu, Section 4.3) proves (2). It applies unchanged
on reflection, for either choice of species.


At $t=0.075,0.015$ this gives bounds $9.21,45$ respectively.
In physical energy units heat compatibility therefore gives
$$
 B_i^c=e^{-0.36H_i}B_i^c[0.09]e^{-0.36H_i},
                    \qquad\|B_i^c[0.09]\|<45,                 \tag{3}
$$
where brackets indicate the physical heat time on each side.
All inequalities thus far are independent of energy, number
of particles, and primary labels.


\newpage

## 3. Propagation and the C28 corner

The exact node magnitudes in #730 are below $0.025$,
including the quadrature weights. Both filters have values
in $[0,1]$. Replace $h(H_i)$ **only in the approximation**
by $h(H_i)\mathbf1_{[0,128]}(H_i)$. Its cold counterpart
is already supported below 0.58. By (3) the change in a
pulse generator has norm at most $d=0.025\cdot45 e^{-0.36\cdot128}$:
the two-by-two self-adjoint block has the norm of its
off-diagonal entry. The unitary error is at most $d$ by
Duhamel. The new generator has norm below $0.25$, so
Taylor truncation adds at most $p=0.25^{15}/15!$ by the
integral remainder for imaginary exponents.

Let $Y_i=P_i B_i^{\rm support} P_i$. Then $X_LX_R=Y_L Y_R$
on the **whole** Hilbert space by opposite commutation and
the projections in $Y_i$. The opening phase has norm at
most $0.70\cdot1.3\cdot0.61\cdot9.21^2<48$. Here $0.61$
bounds the unscaled integral in #730. For $e^{48iz}$ on
$[-1,1]$ substitute $z=(w+w^{-1})/2$. On $|w|=4$ the
modulus is at most $e^{90}$. The positive Laurent coefficients
are bounded by $e^{90}4^{-j}$, and the negative ones equal
their positive partners, giving a Chebyshev tail bound
$o=2e^{90}4^{-96}/3$. This controls the operator error
also on the complement of C28.

The degree bounds imply the stated particle limits: heat,
energy projections and time translations preserve both
counts, and each field letter changes its species count
by one. Intermediate words on the ket stay in the stated
energy ranges since the active side has bounded energy at
both ends of each letter and the opposite energy is
preserved. This refers to **sandwiched** letters, not
unregularized point fields inside a sandwich.

The exact gates are unitary. By product expansion the ket
error is at most $u=(1+d+p)^6(1+o)-1$. Rank-one expansion
and partial trace give trace norm error at most $u(2+u)$.
Partial transpose preserves Hilbert–Schmidt norm, so the
same bound controls eigenvalue error. The program budget.py
proves $u(2+u)<4.1\cdot10^{-19}$ by rational arithmetic.
This proves Theorem 1.


\newpage

## 4. Vacuum packet certificate

Write $S=\sqrt{6.96}$ and
$$
 \begin{aligned}
 \widehat\psi(s)&=\int_{\mathbb R}2K_{2is}(4e^{-x/2})\psi(x)\,dx,\\
 \|\xi\|^2&=\int_0^S |\widehat\psi(s)|^2
       l(s^2/12)^2 e^{-0.075s^2}\frac{s\sinh(2\pi s)}{\pi^2}\,ds.
 \end{aligned}
$$
In particular the exponent here comes from **one** heat
factor on the ket. The included Arb check cold.py gives
$$
       \left|\|\xi\|^2-0.4562055109815058554722500\right|
                       <10^{-23}.                             \tag{4}
$$

For completeness we detail the error constants. From the
[Bessel integral](https://dlmf.nist.gov/10.32.E9.tex),
$|K_\nu(z)|\le K_1(\operatorname{Re}z)\le1/\operatorname{Re}z$
when $|\operatorname{Re}\nu|\le1$, $\operatorname{Re}z>0$:
bound the integrand by $e^{-(\operatorname{Re}z)\cosh u}\cosh u$
and set $v=\sinh u$.

For a function bounded by $M$ on and inside the Bernstein
ellipse of parameter $\rho>1$ about an interval of length
$D$, analytic there, the $n$-point Gauss–Legendre error
is at most
$$
             4D M \rho^{-2n}/(1-\rho^{-1}).
$$
Indeed truncate the Laurent/Chebyshev series as in Section 3
through degree $2n-1$ and use exactness and positivity of
the weights.


Set $x=1.65+0.58v$. For real $s$ discard $|v|>14$:
the absolute integrand including the Jacobian is bounded
by $0.29e^{0.825+0.29v-v^2/2}$. Integrate the two tails
using the tangent line of the exponent at each endpoint;
their sum is below $10^{-39}$. On the $4/3$ ellipse for
$[-14,14]$ we have $|\operatorname{Re}v|<14.6$,
$|\operatorname{Im}v|<4.1$, so $\cos(\operatorname{Im}x/2)>0.35$.
An integrand bound is
$$
   (0.29/0.35)e^{0.825+0.29(14.6)+4.1^2/2+1.3(0.58)(4.1)}
                      <10^8.
$$
Use 190 nodes here.


\newpage

On the $7/5$ ellipse about $[0,S]$, $|s|<3$ and
$|\operatorname{Im}s|<1/2$. Use the analytic continuation
$\widehat\psi(s)\overline{\widehat\psi(\bar s)}$; both factors
are bounded by 3 by the same real-length Gaussian majorant.
Continue $l$ by the polynomial $35y^4-84y^5+70y^6-20y^7$,
$y=1-s^2/6.96$. Its modulus is below $4\cdot10^4$ by
$|y|<2.3$. The heat modulus is below 2 and the density
below $10^8$; hence $M=10^{20}$ suffices. Use 160 outer
nodes. We add the inner error to the modulus before squaring,
and the outer error to the completed integral. A second
calculation with 210 and 185 nodes and higher precision
agrees.

## 5. Passing to one-sided heat words

We now prove Theorem 2. All scalar accuracies in this
part may be refined. Let $M$ be the right boundary algebra.
Use Xu, Theorem 1.1, (8.2), Sections 8.3–8.4: the space is
$L^2(M,\tau)$, the right boundary acts by **left**
multiplication, and $\Theta$ acts by adjunction. The two
weight-one species are within these hypotheses. The Hankel
order is $2\Delta-1=1$. Vacuum vectors in the energy
representation are functions of the right energy $E=H_R$
in this trace space, with measure $d\mu=s\sinh(2\pi s)ds/\pi^2$
at $E=s^2/12$. In particular the input is the vector of
$$
        f(E)=\|\xi\|^{-1}e^{-7.4i E}l(E)e^{-0.45E}
                    \widehat\psi(\sqrt{12E}).
$$
It belongs to $M\cap L^2(M,\tau)$ by (4) and compact support.
Left-boundary self-adjoint field and energy letters act by
**right** multiplication by the corresponding right-boundary
letters; products reverse order in this representation.
A complex scalar multiplying a physical operator remains
that same scalar. Equivalently $\Theta A\Theta$ acts by
right multiplication by $A^*$.

Use Theorem 1 with higher cutoffs and degrees if needed;
all three errors there go effectively to zero. The interaction
picture uses only the active energy because the other side
commutes. Expand each qubit matrix entry and each polynomial.
Every resulting ket component is a sum of words $U f V$,
with $U,V$ now products in $M$. Besides the four possible
species/side choices before folding, the only scalar
functions required are bounded and piecewise continuous
with compact energy support (combine time phases with
their adjacent filters). Constants can be kept exactly.


\newpage

The reduced entries are finite combinations of inner products,
thus traces of words each containing $f$ and $f^*$, field
sandwiches, and scalar functions of energy. The coefficients
are computable, including $A_{\rm open}$ by upper and lower
sums of a monotone function. The word count may be very large.

### Sharp spectral functions

Replace each nonconstant scalar letter, including $f$,
by a polynomial without constant term in $z=e^{-E}$. The
required approximation is in trace $L^2$, with controlled
operator norm. Here is one effective construction.

* Smooth each jump by linear interpolation in a small interval.
  For an original bound $D$ the new sup norm is still at most
  $D$ and the trace $L^2$ error at most $2D$ times the square
  root of the total $\mu$-mass of the changed intervals. That
  mass tends effectively to zero by the displayed density.
* For the continuous compactly supported function $g$, approximate
  $g(-\log z)/z$ uniformly on $[0,1]$, extending it by zero
  near zero. Multiplication by $z$ gives operator norm error at
  most the uniform tolerance $\epsilon$ and trace $L^2$ error
  at most $\epsilon\|e^{-E}\|_2$. This last norm is computable
  by Gaussian integration. One can simply enumerate rational
  complex polynomials and rational subdivisions until interval
  bounds give strict uniform error below $\epsilon$.
  The usual polynomial approximation theorem ensures termination;
  split at the explicit breakpoints. The Bessel integral in
  Section 4 or its real Gaussian bound gives convergent interval
  evaluation of the input function on compact sets. In the
  Bessel variable $u$, on a compact range of positive arguments
  $z'\ge c>0$, the omitted tail past $R$ is at most
  $e^{-c\sinh R}/c$ for real $s$ by the same substitution.


For a trace product, telescope by replacing one factor at a
time. Bound the changed factor in trace $L^2$, one other
input factor (original or approximate) in trace $L^2$, and
every other factor in operator norm. This follows from
tracial Cauchy–Schwarz and the ideal bounds. Thus all errors
can be made smaller than any allocated tolerance, including
the coefficients of the finite expansion. In particular we
never approximate the sharp C28 projection uniformly in
operator norm.

After expansion, cyclically mark one positive heat monomial
$e^{-aE}$ from an input factor. For the remaining bounded
word $W$,
$$
 \tau(e^{-aE}W)=\langle \xi_{a/2},W\xi_{a/2}\rangle,\qquad
       \xi_{a/2}=\iota_0(e^{-aE/2}).
$$
Here $\iota_0$ is the vacuum inclusion. There is no
normalization by a thermal partition function.


\newpage

## 6. Scalar formula with all momenta integrated

Work again in the right length gauge. Let $v$ be the
vacuum length function of $\xi_{a/2}$. Its squared norm is
$\int e^{-a E}d\mu$. We can use compactly supported
continuous approximants to $v$ with certified $L^2$ error.
Indeed Xu (7.1) gives the inverse transform using the kernel
in Section 4. It is computable on compact length intervals
by that Bessel bound and the Gaussian spectral tail.
Integrate its squared modulus over growing intervals and
compare with the known total norm. Stop when the strict
difference test succeeds (refine the precision with interval
size); a linear cutoff beyond that interval incurs no more
than the indicated tail. The error in the matrix element
is bounded by $\|W\|$ times the vector error times the sum
of the vector norms. Here one may use (2) for the original
sandwiches and contraction for the added heat factors.


Write $W$ as heat steps for $L$ separated by $n$ insertions
$e^{-x}\Phi_{c_i}(\sqrt p)$ at times
$0<t_1<\cdots<t_n<T$, counting from the **bra** towards
the ket. Times for $L$ are physical heat times divided by
six. Every gap, including the first and last, is positive
if there are insertions; without insertions the trace is a
single thermal integral. Use $Z_s$ for a standard Brownian
motion and set
$$
      X_s=x+Z_s,\qquad I_{uv}=\int_u^v e^{-X_s}\,ds .
$$
For end functions $v_1,v_2$ and vacuum matter the exact
matrix element is
$$
 \int_{\mathbb R} dx\,\mathbb E\left[
   \overline{v_1(x)}v_2(X_T)e^{-2 I_{0T}}
     \sum_{\pi}\prod_{(i,j)\in\pi}
              \frac{e^{-X_{t_i}-X_{t_j}}}{I_{t_i t_j}^{\,2}}
                                 \right].                     \tag{5}
$$
Sum over all pairings of insertions of like species,
with $i<j$ for each pair. In particular an odd count
of **either** species gives zero.

To prove (5), use the heat representation in Section 1
for the consecutive intervals and start with the momentum
cutoffs. Along the path, the vacuum contribution of the
constant 2 in $Q+2$ gives $e^{-2I_{0T}}$. Each heat factor
on matter is the second quantization of multiplication by
$e^{-p I_{uv}}$. A creation at $j$ carried to its annihilation
at $i$ contributes
$$
         \int_{1/N}^N p e^{-p I_{t_i t_j}}\,dp
                           \longrightarrow I_{t_i t_j}^{-2}.
$$


\newpage

Indeed act from right to left on products of creators on
the vacuum. Heat transports each outstanding one-particle
function. An annihilator sums over all outstanding
same-species creators by the canonical commutation relations.
The final vacuum inner product retains exactly the full
pairings, once each. In particular crossing pairs are
included, with no additional factorial.

For fixed cutoffs the intermediate particle numbers are
bounded by $n$. To justify inserting the length factors,
one can first bound each $e^{-x}$ by truncating it from
above. Removing this extra cutoff recovers the sandwiched
letters on these sectors: multiplication by $e^{-x}$ after
positive heat is bounded by the weighted estimate of Xu
(4.5), since $(Q+2)e^{-x}\ge2e^{-x}$. With the momentum
cutoff the matter field is bounded between the finitely
many sectors, so strong convergence follows by dominated
convergence there. Removing the momentum cutoffs gives
the original operators by the strong limits and uniform
bounds in Section 2.

For domination in the path formula, set $M_Z=\sup_{s\le T}|Z_s|$,
$V_*=\|v_1\|_2\|v_2\|_2$ and
$$
           C_*=\sum_\pi\prod_{(i,j)\in\pi}(t_j-t_i)^{-2}.
$$
The pair factors are independent of the starting length
$x$ and each is bounded by $e^{4M_Z}/(t_j-t_i)^2$.
The integral of the absolute endpoint product in $x$ is
at most $V_*$ by translation. These estimates also hold
with either truncation since all contraction weights are
nonnegative. Hence $V_* C_* e^{2n M_Z}$ dominates the
absolute path integrand after length integration. This
has finite expectation, as made quantitative next.


### Gaussian mesh error

Write $F_T(k)=1+2k\sqrt{2\pi T}\,e^{k^2T/2}$ for $k\ge0$.
Then
$$
     \Pr(M_Z>R)\le 2e^{-R^2/(2T)},\qquad
     \mathbb E e^{kM_Z}\le F_T(k).
$$
For example, on any grid split according to the first
crossing of $R$ by $Z$. On that event the conditional
expectation of the terminal exponential at parameter
$\lambda>0$ given the crossing history is at least
$e^{\lambda R}$. Use the Gaussian moment, optimize and
apply also to $-Z$. Pass to a dense grid by continuity.
Integrating the tail gives the second estimate.


\newpage

Use piecewise linear interpolation of $Z$ on $m$ intervals
of maximum length $h$ including all insertion times as nodes.
For any $\delta>0$, the absolute error in (5) is at most
$$
 V_* C_*\left[
 (e^{n\delta}-1+\delta/e)F_T(2n)
   +2\sqrt{F_T(4n)\,2m e^{-\delta^2/(8h)}}\right].             \tag{6}
$$
Indeed if the uniform interpolation error is at most $\delta$,
all endpoint and insertion evaluations are unchanged. All
positive path integrals $I_{uv}$ change by factors between
$e^{-\delta}$ and $e^\delta$. Thus the pair products change
relatively by at most $e^{n\delta}-1$, and the damping
changes absolutely by at most $\delta/e$ by differentiation
in $\log I_{0T}$. Otherwise on some interval the path deviates
from its starting value by at least $\delta/2$. Apply the
preceding tail bound to the increments and take a union
bound. Both path suprema are bounded by $M_Z$, so the
exceptional contribution obeys (6) by Cauchy–Schwarz.
Take $\delta$ small, then subdivide uniformly within each
gap, so $m=O(1/h)$.

For the interpolated path restrict the interior and final
Brownian node values to $[-R,R]$. This costs at most
$$
             V_* C_*\sqrt{F_T(4n)\,2e^{-R^2/(2T)}} .
$$
The remaining integral in $x$ and the nodes is over a
compact box with product Gaussian increment densities.
Integrate the exponential of a linear function on each
segment, using its power series near zero slope. All
denominators in (5) are bounded away from zero on the
box. With the continuous compact endpoint approximations
above, interval subdivision converges by uniform continuity
and convergent elementary enclosures.


This completes the reduction. Enclose the entries to
successively smaller errors and test both determinants
of the parity blocks as in #730. Strict positivity of both,
or strict negativity of one, will be certified after
finitely many refinements whenever the requested sign
is strict. There is no guarantee at zero. Neither the
normalization in (4) nor the propagation budget alone
certifies a sign for the loaded protocol.
