# Entropy minimizers for bosonic attenuation

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90194 / 18 December 2026

## 1. Answer, attribution and refinement

**The answer is yes by an earlier result.** For an identical thermal
attenuator on each of $n$ modes let $P$ denote the joint channel,
$0<\eta<1$ its power transmissivity, $z\ge0$ the environment mean
per mode, and $\omega_r$ the product of $n$ thermal states of mean
$r$ each. The environment $\omega_z$ is independent of the signal.
Use nats throughout,
$$
 g(r)=(1+r)\log(1+r)-r\log r,\qquad h_r=g'(r)=\log(1+1/r)\quad(r>0).
$$
OpenAI [1, Corollary 1.2, (1.3)–(1.4)] gives, for finite total mean energy,
$$
 S(P\rho)\ \ge\ n g\big(\eta g^{-1}(S(\rho)/n)+(1-\eta)z\big).
                                                               \tag{1}
$$
No product assumption on $\rho$ is required. Thermal inputs attain
this since $P\omega_r=\omega_{\eta r+(1-\eta)z}$. Take $z=0$,
$\eta=\tau$ and $S(\rho)=ng(K)$ for the exact question [2,3].
In [3, Appendix A] the signal coefficient is written $\sqrt{1-\eta_{\rm GSE}}$,
so $\tau=1-\eta_{\rm GSE}$. Dividing the entropy and $g$ by $\log 2$
gives the same claim in bits.

The manuscript [1] predates [2]. Shunia [4, Corollary 4.1] removes
the energy condition for finite entropy, building on [1]. Li
[5, Corollary 1] also gives the inequality via sharp Young bounds;
set the second port to vacuum for [2]. These are preprint results.
We use [1] as a mathematical input, not a claim to have independently
verified its entire proof.

**Additional theorem (equality).** For $x>0$, among all finite-energy
states with $S(\rho)=ng(x)$, equality in (1) holds precisely at
$$
                 \rho=D(\alpha)\omega_x D(\alpha)^\dagger ,
                      \quad \alpha\in\mathbb C^n .            \tag{2}
$$
Here $D$ denotes Weyl displacement. This refinement is the contribution
of this note. It includes the vacuum environment. The easy direction
uses displacement covariance, with output displacement
$\sqrt\eta\,\alpha$. The statement of [1] explicitly gives attainment
without uniqueness. We use its four-weight interpolation and
regularization method. We retain a strict term on one side of the
spectrum, and use a relative-entropy penalty with a variable reference
to reach **every** optimizer, without assuming it faithful or regular.

\newpage

## 2. Preserving a strict term in four-weight interpolation

At a faithful state with eigenvalues $p_i$ and a reference mean $r>0$,
use the following weights on observable matrix entries $(i,j)$. Write
$\ell(a,b)=(a-b)/(\log a-\log b)$ with the continuous diagonal value.
Put $p=p_i,q=p_j$ and
$$
 \begin{split}
 m&=\ell(p,q),\quad H=h_r m,\qquad v=\log(p/q)/h_r,\\
 F&=h_r\ell(rp,(r+1)q),\qquad F^+=F\,1_{\{v\le1\}}.
 \end{split}                                                 \tag{3}
$$
A weight $W$ gives the squared seminorm $\|Z\|_W^2=\sum W_{ij}|Z_{ij}|^2$.
In particular $rH\le F\le(r+1)H$ by monotonicity of the logarithmic
mean. Diagonal entries have $F=p_i$, so centering means subtracting
the state expectation. The factor $h_r$ in $F$ is essential.

Consider an output state with reference $y=\eta x+(1-\eta)z$ and
an input state with reference $x$. The subscripts $o,i$ on norms
indicate output and input, respectively. Suppose a linear map $U$
from centered output tests to centered input matrices satisfies
$$
 \|UZ\|_{p,i}^2\le\|Z\|_{p,o}^2,\quad
 \|UZ\|_{q,i}^2\le\|Z\|_{q,o}^2,\quad
 \|UZ\|_{H,i}^2\le\eta\|Z\|_{H,o}^2.                         \tag{4}
$$
Use finite eigenblock tests minus their scalar means; the identity
tail has a single frequency. Then for some $\delta>0$ depending
only on $x,z,\eta$,
$$
          \|UZ\|_{F,i}^2+\delta\|UZ\|_{F^+,i}^2
                              \le\|Z\|_{F,o}^2 .              \tag{5}
$$

Here are details of the strict version. The four elementary
weights are $p,q,rH,(r+1)H$. All have input norm bounded by
output norm under $U$. For the last one the difference of the
squared norms is at least
$$
          d\|UZ\|_{H,i}^2,\qquad
 d=(y+1)/\eta-(x+1)=(1-\eta)(z+1)/\eta>0.                    \tag{6}
$$
This is the slack available even at $z=0$.

Use [1, Section 3, in particular Lemma 3.2 and (3.17)–(3.20)].
We absorb $m$ of (3) into the coordinate measure, setting the
multiplier called $m$ in [1] to one. Take
$X=\frac12\log(p/q)$ and $Y=-h_r/2$. With $b(u)=u\coth u$,
$f(u)=u/\sinh u$ (both one at zero), the first pair of weights
is $mf(X)e^{\pm X}$, the second $mf(Y)e^{\pm Y}$ in the order
just stated. We need the actual quadratic minimization behind the
interpolation, not only its non-strict conclusion.

\newpage

For each entry consider the quadratic
$$
 Q(u,w)=\tfrac14\{[p+(r+1)H]|u-w|^2+[q+rH]|u+w|^2\}
                                      +me|w|^2.
$$
With $s=f(X)^2,t=f(Y)^2$ the additional scalar is
$e=(t-s)/(2(b(X)-b(Y)))$, by continuity when $s=t$.
It is positive. The input-output comparison for the weight $me$
under $U$ follows from the four elementary comparisons exactly as
in [1, Sections 3.1–3.3]: the logarithmic mean and its dual yield
$m,ms,mt$; the Stieltjes representation for the reciprocal
of $e$ gives $me$ by positive combinations, parallel sums and
limits. The finite-parameter test-space hypothesis holds: on the
scalar tail $X=0$ and $Y$ is constant. Multipliers of $X,Y$ preserve
the centered test space since they act uniformly on the diagonal.

Completing the square as in [1] gives
$$
 Q(u,w)=F|u|^2+mL|w-\chi u|^2,\qquad
 L=\tfrac12(b(X)+b(Y))+e\ge1,\qquad \chi=(X-Y)/(2L).
$$
Indeed the minimum weight $mf(X)f(Y)/f(X+Y)$ is exactly (3).
Take the output minimizing vector $\Phi=\chi Z$ entrywise.
Using all five comparisons, retaining (6) on $Z-\Phi$, gives
$$
 \|Z\|_{F,o}^2-\|UZ\|_{F,i}^2
 \ \ge\sum_{\rm input} m\left[
       |w-\chi u|^2+\tfrac14 d h_x |u-w|^2\right],\qquad
       u=(UZ)_{ij},\quad w=(U\Phi)_{ij}.
$$

On the input side $v\le1$ means $X\le h_x/2=:a$. For $X<-a$
we have $\chi<0$. On $[-a,a]$ we have
$\chi\le(X+a)/(b(X)+b(a))\le a/b(a)=\tanh a$:
the middle ratio is increasing since $|b'|\le1$ and $b(u)>|u|$.
Thus on this set
$|w-\chi u|^2+|u-w|^2\ge(1-\tanh a)^2|u|^2/2$.
This proves (5), for example with
$$
            \delta=\frac{\min(1,dh_x/4)(1-\tanh a)^2}
                                {2(x+1)h_x}>0 .
$$
No positive uniform gain for $v\to+\infty$ is needed.

\newpage

## 3. Selecting an arbitrary optimizer

Write $N$ for the total number operator, $W=I+N$, and
$e(\rho)=\operatorname{Tr}\rho N$. Denote
$A_r(\rho)=(S(\rho)-ng(r))/h_r$.
The function $u\mapsto g(\eta g^{-1}(u)+(1-\eta)z)$ is strictly
convex on the positive axis. Indeed its derivative at $g(r)$ is
$\eta h_{\eta r+(1-\eta)z}/h_r$, whose logarithmic derivative in
$r$ is $1/J(r)-\eta/J(\eta r+(1-\eta)z)>0$. Here
$$
 J(r)=r(r+1)h_r=r+\tfrac12-\int_0^1\frac{t(1-t)}{r+t}\,dt
$$
is strictly concave with $J(0)=0$ by continuity. Hence (1) and
the tangent at $g(x)$ give
$$
 G(\rho)= A_y(P\rho)-\eta A_x(\rho)\ge0,                     \tag{7}
$$
with equality only at the prescribed entropy, also excluding zero
entropy by strictness. Conversely any optimizer at that entropy
has $G=0$.

Fix such an optimizer $\rho_*$ and for now a **fixed** faithful
state $\pi$ satisfying
$$
            -\log\pi=h_xN+B+cI                              \tag{8}
$$
with $B$ Hermitian and supported on a finite number cutoff. Use
$\epsilon,\zeta,\kappa>0$ small, $\kappa<1/2$, and put
$$
 \gamma=P\rho,\qquad \sigma=(1-\kappa)\gamma+\kappa\omega_y,
 \qquad w=(1-\kappa)\eta,\qquad a=1+\epsilon .
$$
Minimize on states of finite fourth moment the functional
$$
 \mathcal J=A_y(\sigma)-w A_x(\rho)
     +\frac{\epsilon w}{h_x}D(\rho\Vert\pi)
     +\zeta\operatorname{Tr}\rho W^4 .                        \tag{9}
$$
Here $D(\cdot\Vert\cdot)$ denotes quantum relative entropy. The first
two terms together are at least $(1-\kappa)G(\rho)$ by concavity.

A minimum exists. The trial $\omega_x$ gives an upper bound
$C_\pi(\epsilon+\zeta)$ independent of $\kappa$. The fourth moment
gives compactness at fixed parameters. Entropy is continuous on
bounded energy sets [1, Lemma 2.2], including for outputs by number
conservation. The other terms after expanding (8) are lower
semicontinuous. When $\zeta\le\epsilon$, the minimum has
$D(\rho\Vert\pi)\le C'_\pi$; thus energy is uniformly bounded,
since $S(\rho)\le ng(e(\rho)/n)$ grows only logarithmically.
For fixed $\epsilon,\zeta$ the fourth moment bound is uniform
in $\kappa$. All subsequent estimates concern a minimum of (9).

\newpage

## 4. Regularity and the three estimates for the pullback

Let $H_i=-\log\rho$, $H_o=-\log\sigma$, and let $T=P^*$,
the unital channel pullback. The replacement gives, in form order,
$$
       0\le H_o\le -\log(\kappa\omega_y)\le C_y(1+|\log\kappa|)W .
$$
The pullback of this positive form is defined by increasing spectral
truncations; $T N=\eta N+(1-\eta)nzI$ in expectations by passive
mixing. At the minimum replace the output entropy of a competitor by
its cross entropy against $\sigma$. This is a majorant touching
at the minimum. Its Gibbs minimizer gives the identity
$$
 \frac{aw}{h_x}H_i=
 \frac{1-\kappa}{h_y}T H_o+\epsilon w N
   +\frac{\epsilon w}{h_x}B+\zeta W^4+\text{scalar}.            \tag{10}
$$

Indeed before normalization the Hamiltonian after a scalar shift is
a positive multiple of $W^4$ plus a nonnegative form bounded by
a constant times $W$. By [1, Lemma 4.1] its Gibbs state uniquely
minimizes the majorant, is faithful and has finite seventh number
moment. Hence this is $\rho$, $H_i\le C W^4$, and the passive rotation
and thermal replacement give the seventh moment also for $\sigma$.
The constants here need not be uniform.

For an output test $Z$ centered at $\sigma$, put
$$
       T_c Z=TZ-(\operatorname{Tr}\gamma Z)I,\qquad
       U Z=\sqrt{(1-\kappa)/a}\ T_cZ.
$$
Both arithmetic comparisons in (4) follow by Schwarz for $T$ and
the variance bound for a mixture, for $Z$ and $Z^\dagger$.
For the last comparison, subtract the value of (9) at the minimum
from its value at a competitor $\rho'$ with corresponding $\sigma'$.
All linear terms cancel by (10), giving
$$
       \frac{D(\sigma'\Vert\sigma)}{h_y}
                  \le\frac{aw}{h_x}D(\rho'\Vert\rho).          \tag{11}
$$

For a traceless Hermitian input perturbation $D_0$ in a finite
eigenblock, take $\rho'=\rho+tD_0$ and a Hermitian centered output
test $Z$. The Gibbs variational lower bound with test $tZ$ on the
left of (11) and finite-block expansion on the right give
$$
 \frac{2(1-\kappa)\operatorname{Tr}D_0 TZ-\|Z\|_{m,o}^2}{h_y}
      \le\frac{aw}{h_x}\sum_{ij}\frac{|(D_0)_{ij}|^2}{\ell(p_i,p_j)} .
$$

Indeed the second derivative of $\log\operatorname{Tr} e^{\log\sigma+tZ}$
is the centered logarithmic-mean form at zero, while that of
$D(\rho+tD_0\Vert\rho)$ is the reciprocal-weight form, by matrix
differentiation as in [1, Section 4.4]. Both expansions involve only
finite blocks and a scalar tail. Optimizing in $D_0$ yields
$\|T_c Z\|_{m,i}^2\le aw h_y\|Z\|_{m,o}^2/((1-\kappa)^2 h_x)$.
Trace-zero finite blocks are dense for this dual norm by truncation
and a one-entry trace correction (trace has norm one). The scalar
removed on the observable side is its state expectation. Splitting
into Hermitian parts extends this last bound to complex tests by
symmetry of $m$. This proves (4), hence (5).

\newpage

## 5. Balance defects and stationarity

Use either state $\theta=\rho,\sigma$, with its mean parameter
$r=x,y$ respectively. Subscripts $x,y$ on defects and generators
label input and output even if the numbers happen to coincide.
Denote annihilators by $d_j$,
$\mu_j=\operatorname{Tr}\theta d_j$, $c_j=d_j-\mu_j I$,
$e'=e(\theta)-|\mu|^2$. Define the centered functionals
$$
 Q_j(Z)=(r+1)\operatorname{Tr}\theta c_j^\dagger Z
                      -r\operatorname{Tr}\theta Z c_j^\dagger .
$$
These pairings on bounded $Z$ are read by trace cyclicity with
annihilators or creators next to the state. Finite energy suffices
by Hilbert--Schmidt factorization. On entries $(l,k)$ write
$K_{lk}=(r+1)p_k-rp_l=F(1-v)$. Thus the representing vector
for $Q_j$ in the $F$ norm is $(1-v)(c_j)_{lk}$. It is centered
since $F=p_l$ on diagonal entries. Put
$$
 I_r=\sum_j\|Q_j\|_{F,*}^2
   =\sum_{j,l,k}F(1-v)^2 |(c_j)_{lk}|^2,\qquad
 I_r^+=\sum_{j,l,k:\ v\le1} F(1-v)^2 |(c_j)_{lk}|^2 .
$$

Consider the thermal relaxation expression
$$
 \Delta_r=\sum_j\left[(r+1)\mathcal D[d_j]+r\mathcal D[d_j^\dagger]\right]\theta,
 \qquad \mathcal D[A]\theta=A\theta A^\dagger-\{A^\dagger A,\theta\}/2.
$$
We record the identities used for (10); these specialize
[1, Lemmas 5.2, 6.1, 6.2] to a fixed thermal second port:
$$
 \operatorname{Tr}\Delta_r(-\log\theta)/h_r=I_r-(e'-nr),\qquad
 \Delta_y=(1-\kappa)P(\Delta_x).                             \tag{12}
$$
For the first, expansion in the eigenbasis gives
$\sum -vK_{lk}|(c_j)_{lk}|^2$ on the left. Centering changes only
diagonal entries where $v=0$. Also
$\sum K_{lk}|(c_j)_{lk}|^2=(r+1)e'-r(e'+n)=e'-nr$.
For the second, the sum of the two ports' lowering dissipators
is rotation invariant. The heat terms
$\mathcal D[d]+\mathcal D[d^\dagger]$ are symmetrized negative
double commutators, so terms with a discarded commutator vanish under
partial trace. The retained coefficient is $\eta x+(1-\eta)z=y$.
The thermal second port and the replacement are stationary at their
own parameters, including the vacuum when $z=0$.

For the domains in (12), the same weighted traces as in [1, Section 6.1]
apply. The finite seventh moments and log form bounds after (10)
control all sums in absolute value: for example
$d_j^\dagger(-\log\theta)d_j\le C W^5$ as forms, and uncrossed
products of moments of orders one and four on a unit vector are
bounded by its fifth moment. Each positive-weight eigenvector belongs
to the domain of $W^{7/2}$, so the anticommutator pairings are valid.
Moreover $W^2\Delta_r W^2$ is trace class by bounded number shifts
about $W^3\theta W^3$. Number cutoffs converge in this weighted trace
norm for the generator expressions, also on both ports with total
number, which the rotation preserves. Weighted convergence passes to
the retained mode group since $W_{\rm retained}\le W_{\rm total}$ and
they commute. This justifies the covariance calculation and pairing
with (10).

\newpage

## 6. Controlling the positive part

The means of $\gamma,\sigma$ are $\sqrt\eta\,\mu$ and
$(1-\kappa)\sqrt\eta\,\mu$, with $\mu$ now the input mean.
Using annihilation balance of the thermal environment,
the output functionals satisfy
$$
 Q_{o,j}(Z)=(1-\kappa)\sqrt\eta\, Q_{i,j}(T_c Z)
       +\kappa(1-\kappa)\sqrt\eta\,\bar\mu_j
                              \operatorname{Tr}[(\gamma-\omega_y)Z]. \tag{13}
$$
Indeed before replacement, the term of coefficient one in the
uncentered functional transforms by the beam-splitter rotation.
The terms proportional to the reference mean are commutator
expectations: the retained coefficient for each port's commutator
is the square root of that port's transmissivity, with the discarded
part commuting with the retained test. This gives the output
parameter $y$. The environment functional vanishes by the geometric
weights. Centering yields the first term before its $1-\kappa$
factor. Mixing in $\omega_y$ and centering again gives (13),
as in [1, Lemma 5.3]. The weak commutator calculation can first
use number cutoffs on discarded operators, passing to the limit
by finite energy.

The sum of squared dual norms of the **first** terms in (13) is at most
$$
              aw\big(I_x-\lambda I_x^+\big),\qquad
                         \lambda=\delta/(1+\delta)>0.         \tag{14}
$$
Indeed the first term equals $\sqrt{aw}\,Q_{i,j}(UZ)$.
Equation (5) allows the input weight $F+\delta F^+$; in the
squared dual norm this divides the part with $v\le1$ by $1+\delta$.
Centering is unchanged since the diagonal weights have all been
multiplied by the same constant. For bounded output tests $T_cZ$
is bounded and its matrix entries give the indicated pairing:
compressing in the input eigenbasis converges in the two arithmetic
norms and in the weak traces defining $Q_{i,j}$. On the output side
finite centered tests are dense in the $F$ space.

For the remainder, the squared modulus of the functional
$\sqrt{\kappa(1-\kappa)}\operatorname{Tr}[(\gamma-\omega_y)Z]$
is bounded by either arithmetic squared norm at $\sigma$ by the
variance formula for mixtures. It is therefore also bounded by the
$m$ squared norm by logarithmic-mean comparison [1, (3.6)]
(the scalar target has both weights one). Since $F\ge yh_y m$,
the remainder list has dual norm at most $C_\pi\sqrt\kappa$.
For fixed $\epsilon,\zeta$ we have $I_y=O_{\epsilon,\zeta,\pi}
(1+|\log\kappa|)$: in the expression with $K_{lk}(1-v)$ use the
linear output log bound after (9), the number shifts and the uniform
second moment from the fourth moment bound. In detail, the crossed
logarithms involve expectations of $c_j^\dagger H_o c_j$ or
$c_j H_o c_j^\dagger$, bounded as forms by
$C_\pi(1+|\log\kappa|)W^2$. The uncrossed ones use products of
two first moments of $W$, bounded by the second moment. In particular
$$
 I_y\le aw(I_x-\lambda I_x^+)+o_{\kappa\downarrow0}(1)          \tag{15}
$$
at fixed $\epsilon,\zeta$: for a remainder list $R$, use
$\|Q_o\|^2\le\|Q_o-R\|^2+2\sqrt{I_y}\|R\|$ in the dual norm.
The error is uniform over these minimizers. We
do not need a uniform bound on the input logarithm.

\newpage

Pair (10) with $\Delta_x$. This is a form identity, not
differentiation of entropy at an arbitrary finite-energy state.
The weighted trace argument for (12) permits the pairing; the
pullback identity for $H_o$ extends to $\Delta_x$ by decomposing
$W^2\Delta_x W^2$ into its positive and negative parts and conjugating
back by $W^{-2}$. Now
$$
 \begin{split}
 e'_o-ny &= w(e'_i-nx)+\kappa w|\mu|^2,\\
 \operatorname{Tr}\Delta_x N &=nx-e(\rho),\\
 \operatorname{Tr}\Delta_x W^4 &= \operatorname{Tr}\rho\,p_x(N),\\
 p_x(N)&=(x+1)N[(W-1)^4-W^4]+x(N+n)[(W+1)^4-W^4].
 \end{split}
$$
The last polynomial has leading term $-4N^4$ and is bounded above.
Also $|\operatorname{Tr}\Delta_x B|\le C_B$ by moving the shifts
onto the finite block $B$. Using (12) and $a=1+\epsilon$ gives
$$
 0=I_y-awI_x-(\kappa+\epsilon)w|\mu|^2
       +\zeta\operatorname{Tr}\rho\,p_x(N)
       +\frac{\epsilon w}{h_x}\operatorname{Tr}\Delta_x B.
$$
Thus (15) gives
$$
           aw\lambda I_x^+\le C\zeta+C_\pi\epsilon
                                  +o_{\kappa\downarrow0}(1).   \tag{16}
$$

The reason one-sided control is enough is the signed identity in
Section 5. With the same input indices as there,
$$
 \begin{split}
 e'_i-nx
 &\le\sum_{j,l,k:\ v\le1} F(1-v)|(c_j)_{lk}|^2\\
 &\le\sqrt{I_x^+}
       \left(\sum_{j,l,k}F|(c_j)_{lk}|^2\right)^{1/2}
 \le C_\pi\sqrt{I_x^+}.
 \end{split}                                                 \tag{17}
$$
Indeed $F\le h_x(x+1)(p_l+p_k)/2$, and the last sum is controlled
by the input energy and the canonical commutation relations.
No bound on the complementary part of $I_x$ is asserted as the
penalties vanish.

\newpage

## 7. Removing the penalties

Keep $\pi$ fixed and let $\epsilon\downarrow0$. For each $\epsilon$
choose a normalized number cutoff of $\rho_*$ such that its $G$
is at most $\epsilon^2$ and its relative entropy to $\pi$ is within
$\epsilon$ of $D(\rho_*\Vert\pi)$. This is possible by energy and
entropy convergence, (8), and channel continuity. Choose
$0<\zeta\le\epsilon^2$ so that the trial fourth-moment penalty is
at most $\epsilon^2$. Finally choose $0<\kappa\le\epsilon^2$ small
enough that the trial first two terms in (9) increase by at most
$\epsilon^2$ relative to $G$, and the error in (16) is at most
$\epsilon^2$. The latter estimate was uniform for fixed
$\epsilon,\zeta$. At a minimum,
$$
 G(\rho)\to0,\quad I_x^+\to0,\quad
              D(\rho\Vert\pi)\le D(\rho_*\Vert\pi)+O(\epsilon)
$$
by nonnegativity in (9), the trial comparison and (16).
Take a trace-norm convergent subsequence by the energy bound.
Its limit $\rho_\pi$ has $G=0$, hence entropy $ng(x)$ by Section 3.
The mean vector is continuous along this subsequence: for each mode
bound the omitted number-basis sum for $\operatorname{Tr}\rho d_j$
by Cauchy--Schwarz, with one factor bounded by the square root
of the energy and the other by the square root of the tail mass one
level lower. Thus centered energy is lower semicontinuous. By (17)
it is at most $nx$ at the limit. Displacing to zero mean and using
$$
 D(D(-\mu)\rho_\pi D(-\mu)^\dagger\Vert\omega_x)
                 = h_x(e'(\rho_\pi)-nx)
$$
shows that $\rho_\pi$ is a displaced $\omega_x$. Also
$D(\rho_\pi\Vert\pi)\le D(\rho_*\Vert\pi)$ by lower semicontinuity.

Finally, with $P_m$ the total number cutoff and $t_m=\operatorname{Tr}
P_m\rho_*\to1$, use
$$
 \pi_m=(1-\alpha_m) P_m\rho_*P_m/t_m+\alpha_m\omega_x,
 \qquad \alpha_m=1/(m+1)
$$
for sufficiently large $m$. This has (8), being block diagonal
and a scalar multiple of $\omega_x$ on the tail. The inside
contribution to the cross entropy against $\pi_m$ is at most
$t_m[S(P_m\rho_*P_m/t_m)-\log(1-\alpha_m)]$ by operator
monotonicity of the log (regularize at zero). The outside contribution
vanishes by the finite energy tail and
$(1-t_m)\log(m+1)\to0$. Hence $D(\rho_*\Vert\pi_m)\to0$.
By Pinsker's inequality and the bound on $D(\rho_{\pi_m}\Vert\pi_m)$
we obtain $\rho_{\pi_m}\to\rho_*$ in trace norm. The displacement
orbit is closed: the vacuum probability of a displaced $\omega_x$
is $(1+x)^{-n}e^{-|\alpha|^2/(1+x)}$, and likewise the probability
against any fixed coherent vector replaces $\alpha$ by its difference
from that vector's label. Unbounded displacements along a subsequence
would give zero expectation on a total set, impossible for a limit
state. A convergent subsequence of labels now proves (2) by strong
continuity of displacements and trace-class approximation.

\newpage

## 8. Consequences and limitations

**Stability with an energy cap.** For fixed channel parameters, $n,x$
and a finite common energy bound, a sequence of competitors with
entropy $ng(x)$ whose output entropies approach the minimum has
trace distance to the orbit (2) tending to zero. Otherwise a
subsequence bounded away from the orbit has a further convergent
subsequence by [1, Lemma 2.2]; both entropies are continuous there
and (2) contradicts that separation. This is qualitative only.

**Why only one sign in (5)?** The three abstract comparisons (4)
do not imply a uniform strict gain on the whole $F$ norm. For
$x=1,z=0,\eta=1/2$ put $c=2\log(2)/\log(3)>1$. In three dimensions
choose diagonal states with first two probabilities
$(p,pe^{-R})$ at output and $(p,pe^{-cR})$ at input, $p=1/3$.
Send only entry $(1,2)$ and its transpose to the corresponding
entries, with multiplier
$\sqrt{(1-e^{-R})/(1-e^{-cR})}$. This preserves centering, meets
both arithmetic inequalities, and saturates the $H$ bound there.
On entry $(1,2)$ the ratio of the squared $F$ norms tends to one:
the input and output weights are asymptotic to $p\log(2)/(cR)$
and $p\log(3)/(2R)$, respectively. This is a test of the comparison
step, not a physical channel counterexample.

The minimization theorem (1) is cited, not reproved here. Our equality
argument also depends on [1]'s four-weight construction, Gibbs
regularity and energy compactness. It does not require an energy bound
uniform over all competing states. We keep the finite-energy condition
on the optimizer and do not address uniqueness at infinite energy,
unequal attenuations, or equality for two freely varied ports.
For the nontrivial range $x>0$, $0<\eta<1$ the strict slack is (6).
At $\eta=1$ it disappears and uniqueness would be false.

The accompanying scalar calculations recover the minimum and slope
of the interpolation quadratic from three evaluations. The matrix
diagnostics check the signs in (12), (13), including a commutator
correction at finite cutoff, and independently check the two-mode
example described in the README. These tests are not premises of the
proof.

## References

1. OpenAI, [The entropy photon-number inequality](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf), research manuscript dated 24 September 2026, especially Corollary 1.2, Lemma 2.2, Theorem 3.1 and its proof, and Sections 4–6. [Source history](https://github.com/openai/math/commit/adc7f1241b42e322a6451854ab7e4b4c146bf78a).
2. Q. Qian, [Physics Commons PC-90194](https://github.com/OpenRSI-Foundation/physics-commons/issues/1999), 17 December 2026.
3. S. Guha, J. H. Shapiro and B. I. Erkmen, [Classical capacity of bosonic broadcast communication and a new minimum output entropy conjecture](https://arxiv.org/pdf/0706.3416v1), 2007, Appendix A.
4. J. M. Shunia, [The entropy photon-number inequality without an energy assumption](https://hexagonmath.org/2611.00882v1), Hexagon 2611.00882v1, posted 23 November 2026, Theorem 1.1 and Corollary 4.1.
5. Y. Li, [The Sharp Quantum Young Inequality for Bosonic Convolution](https://arxiv.org/pdf/2612.28990v1), 17 December 2026, Corollary 1, (1.8)–(1.9), Section 7.
