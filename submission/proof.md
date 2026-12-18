# Equality in the known entropy minimum for bosonic attenuation

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90194 / revision of 18 December 2026

## 1. The equality question

The minimum in the listed problem is already given by OpenAI [1, Corollary 1.2]. Our claim is a **refinement describing all equality states**, including at positive thermal noise. We first state precisely the inequality taken as input, then prove the refinement.

For a fixed integer $n\ge1$ and an identical thermal
attenuator on each mode let $P$ denote the joint channel,
$0<\eta<1$ its power transmissivity, finite $z\ge0$ the environment mean
per mode, and $\omega_r$ the product of $n$ thermal states of mean
$r$ each. The environment $\omega_z$ is independent of the signal.
Use nats throughout, with $g(0)=0$ and, for positive arguments,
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

**Theorem (equality refinement).** For $x>0$, among all finite-energy
states with $S(\rho)=ng(x)$, equality in (1) holds precisely at
$$
                 \rho=D(\alpha)\omega_x D(\alpha)^\dagger ,
                      \quad \alpha\in\mathbb C^n .            \tag{2}
$$
Here $D$ denotes Weyl displacement. This refinement is the contribution
of this note. It includes the vacuum environment. The easy direction
uses displacement covariance, with output displacement
$\sqrt\eta\,\alpha$. Here and below the product of identical thermal states is defined on the $n$-mode number basis by
$$
 \omega_r=(1+r)^{-n}\left(\frac r{1+r}\right)^N,\qquad
 N=\sum_{j=1}^n d_j^\dagger d_j
$$
for $r>0$, with $\omega_0$ the joint vacuum and $d_j$ the annihilators.

**Dependency on the unrefereed manuscript.** The only result from [1] used without proof is (1), i.e. Corollary 1.2, equation (1.3). It requires finitely many modes, arbitrary finite mean total photon number in the signal, finite nonnegative environment mean, a product with the independent identical thermal environment, and a common power transmissivity in $[0,1]$. We use it on original states and finite-energy trial or minimizing states of the **raw** channel. Their entropies are finite by Section 3. In particular, the hypothesis is on their own energy, not on a bound fixed in advance. Neither a replacement mixture nor a reference selected to penalize distance is put into the environment. No independence of the signal modes is used. The coherent-state calculation below gives attainment, hence also (1.4). The equality assertion is not an input.

The methods of [1] are fundamental here. For clarity we give the following proof map and reproduce the needed arguments:

* Section 2 and the appendix derive the comparison calculus and scalar representation of [1, Theorem 3.1 and Lemma 3.2]. We keep the surplus from one fixed port that the non-strict theorem does not track.
* Sections 3 and 4 give the compactness, Gibbs and Hessian arguments corresponding to [1, Lemmas 2.1, 2.2, 4.1 and Propositions 4.2, 4.3]. We minimize over one state and allow a noncommuting finite-block change of the reference logarithm. The minimizer propositions for a different functional are not invoked.
* Sections 5 and 6 derive the defect, covariance and stationarity identities related to [1, Sections 5–6]. We keep the environment stationary and the input mean unrestricted. Section 7 uses a separate selection limit for each fixed reference. References [2–5] provide context, not additional premises.

We use standard Hilbert-space, spectral and complex analysis. We have not independently certified the full inequality proof of [1].

### Channel conventions

Let the second port have annihilators $b_j$. The retained and discarded annihilators in input coordinates are respectively $\sqrt\eta\,d_j+\sqrt{1-\eta}\,b_j$ and $-\sqrt{1-\eta}\,d_j+\sqrt\eta\,b_j$. The rotation is unitary on Fock space (act by its symmetric powers on each fixed-total-number sector); it fixes the vacuum and preserves combined number. Take the partial trace over the discarded port after rotation. In particular, for $e(\rho)=\operatorname{Tr}\rho N$,
$$
 e(P\rho)=\eta e(\rho)+(1-\eta)nz ,
$$
because the environment has zero first moments. An input displacement translates the retained amplitude by $\sqrt\eta\,\alpha$, by conjugating the exponential of the linear creation and annihilation terms. To see thermal mixing directly, expand the coherent vector of amplitude $a$ in the number basis: its coefficients are $e^{-|a|^2/2}a^{\mathbf k}/\sqrt{\mathbf k!}$. Averaging its projector over independent circular complex Gaussians of variance $r$ gives the geometric weights by angle integration and the exponential moments of $|a_j|^2$; variance zero gives the vacuum. The rotation sends coherent products to coherent products with rotated amplitudes. The retained Gaussian then has variance $\eta r+(1-\eta)z$, proving the thermal formula used above.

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

Fix $x>0$ as in the theorem. Consider an output state with reference $y=\eta x+(1-\eta)z$ and
an input state with reference $x$. The subscripts $o,i$ on norms
indicate output and input, respectively. Suppose a linear map $U$
from centered output tests to centered input matrices satisfies
$$
 \|UZ\|_{p,i}^2\le\|Z\|_{p,o}^2,\quad
 \|UZ\|_{q,i}^2\le\|Z\|_{q,o}^2,\quad
 \|UZ\|_{H,i}^2\le\eta\|Z\|_{H,o}^2.                         \tag{4}
$$
The source tests are $Z=Z_0-(\operatorname{Tr}\sigma Z_0)I$ where $Z_0$ is supported in a finite eigenblock of the faithful output $\sigma$. The input is also faithful. Thus all individual eigenvalues in these weights are positive, though an infinite sequence may tend to zero. A source test and any entrywise multiple by a function of $p/q$ have just finitely many ratios on their support, and the multiple is still centered of the same form: every diagonal, including the scalar tail, has ratio one. No corresponding invariance at the target is required. Then for some $\delta>0$ depending
only on $x,z,\eta$,
$$
          \|UZ\|_{F,i}^2+\delta\|UZ\|_{F^+,i}^2
                              \le\|Z\|_{F,o}^2 .              \tag{5}
$$

Here are details of the strict version. The four elementary
weights are $p,q,rH,(r+1)H$. The $p,q$ comparisons are given. For $rH$ the output squared norm minus the input squared norm is at least $(y/\eta-x)\|UZ\|_{H,i}^2\ge0$ by (4). For the last one the difference of the
squared norms is at least
$$
          d\|UZ\|_{H,i}^2,\qquad
 d=(y+1)/\eta-(x+1)=(1-\eta)(z+1)/\eta>0.                    \tag{6}
$$
This is the slack available even at $z=0$.

### Constructing the extra weight

Write $X=\tfrac12\log(p/q)$ and $Y=-h_r/2$. In this subsection $m$ is the logarithmic mean in (3), a coordinate measure, not part of the parameter tuple $(X,Y)$. Let $f(t)=t/\sinh t$ and $b(t)=t\coth t$, each with value 1 at zero. The four weights in order are
$$
 m f(X)e^X,\quad m f(X)e^{-X},\quad m f(Y)e^Y,\quad m f(Y)e^{-Y}.
$$
For instance $f(Y)e^Y=r h_r$ and $f(Y)e^{-Y}=(r+1)h_r$. On either side $Y$ is fixed. Saying that $mA$ compares means $\|UZ\|_{mA,i}^2\le\|Z\|_{mA,o}^2$. We use only the following operations on the multipliers $A$.

Positive linear combinations compare by addition. Positive pointwise limits compare by Fatou on the target; on each source test the finitely many multipliers converge and the $m$-mass times the squared entries is summable ($m\le(p+q)/2$). Also, for $A,B>0$,
$$
 \frac{AB}{A+B}|u|^2=\min_{v+w=u}(A|v|^2+B|w|^2).
$$
The minimizing split is $v=Bu/(A+B)$, $w=Au/(A+B)$. Apply it on the source entrywise. Both pieces are allowed tests by the ratio property. Compare separately and apply the minimum on the target to their images whose sum is $UZ$. This proves comparison for the parallel sum $(1/A+1/B)^{-1}$, including iteration and positive rescalings.

In particular both $\ell(A,B)$ and $AB/\ell(A,B)$ compare, since
$$
 \ell(A,B)^{-1}=\int_0^1\frac{dt}{(1-t)A+tB},\qquad
 \frac{AB}{\ell(A,B)}=\int_0^1\frac{dt}{t/A+(1-t)/B}.
$$
These scalar identities follow by integration including the continuous equal case. In the first formula invert a positive finite quadrature before taking its limit (iterated parallel sum); in the second just sum positive multiples of parallel sums. Applied to the two exponential pairs their logarithmic means are both 1, and the dual means give
$$
 s=f(X)^2,\qquad t=f(Y)^2 .
$$
Thus $m,ms,mt$ all compare.

Define $\mathcal B(f(v)^2)=b(v)$ for $v\ge0$. By the scalar argument in the appendix,
$$
 -\mathcal B'(u)=c_0+\int_{[0,\infty)}\frac{d\nu(a)}{u+a}>0,\quad
 c_0\ge0,\quad \nu\ge0,\quad \int\frac{d\nu(a)}{1+a}<\infty,\quad u>0 .
$$
This includes $u=1$. Define $e>0$ by
$$
 \begin{split}
 \frac1e&=2\int_0^1 -\mathcal B'(\theta s+(1-\theta)t)\,d\theta,\\
 e&=\frac{t-s}{2(b(X)-b(Y))}\quad(s\ne t),\qquad
 e=-\frac1{2\mathcal B'(s)}\quad(s=t).
 \end{split} \tag{6a}
$$
The divided difference follows by integration. We need comparison for $me$, not its reciprocal. Cut the $\nu$ integral to $[0,R]$ for $R>0$ sufficiently large that the constant and retained mass are not both zero. Subdivide this interval and $[0,1]$, assigning each cell its actual mass times its $\theta$-length and sampling the kernel there. The reciprocal of the resulting sum (including the factor two) is a finite parallel sum of positive multiples of $1$ and $\theta s+(1-\theta)t+a$; omit zero masses and zero constant. All these terms compare as multipliers of $m$. For fixed $R$ the mesh tends to zero first, using continuity on the compact rectangle for each $s,t>0$. Then $R\to\infty$; the tail is bounded by $2\max(1,1/\min(s,t))\int_{a>R}(1+a)^{-1}d\nu(a)$. Both limits are pointwise through finite positive quantities, and the source-limit and target-Fatou argument applies at each step. This proves comparison for $me$ without any multiplication rule for comparable weights.

### Keeping the strict term

For any two complex numbers $u,w$ form
$$
 Q(u,w)=\tfrac14\{[p+(r+1)H]|u-w|^2+[q+rH]|u+w|^2\}+me|w|^2 .
$$
Set $A=b(X)+b(Y)$, $L=A/2+e\ge1$, $\chi=(X-Y)/(2L)$. As $f(v)e^{\pm v}=b(v)\pm v$, expansion gives
$$
 Q(u,w)/m=A|u|^2/2+L|w|^2-(X-Y)\operatorname{Re}(\bar u w).
$$
Completing the square yields
$$
 Q(u,w)=F|u|^2+mL|w-\chi u|^2 . \tag{6b}
$$
Indeed the coefficient after minimization, divided by $m$, is
$\frac12[A-(X-Y)^2/(A+2e)]$. When $X^2\ne Y^2$, use $b(v)^2=f(v)^2+v^2$ and (6a) to get
$(A+2e)(b(X)-b(Y))=X^2-Y^2$. Substitution gives
$$
 \frac{Yb(X)+Xb(Y)}{X+Y}=\frac{f(X)f(Y)}{f(X+Y)}
$$
by the addition formula for $\sinh$. The last ratio equals $F/m$: write $p=m f(X)e^X$, $q=m f(X)e^{-X}$ and use the other two weights to evaluate $h_r\ell(rp,(r+1)q)$. Both the completed coefficient and the last ratio are continuous on the full real plane by (6a), with $L\ge1$ and $f$ strictly positive. This proves the identity also for $X=\pm Y$ and at zero, without dividing by a vanishing difference there.

Use the **output** coefficient to form $\Phi=\chi_o Z$. It is a test by the diagonal property; so are $Z-\Phi$ and $Z+\Phi$. On summing (6b) at the output we get $\|Z\|_{F,o}^2$. Compare the two terms with $Z-\Phi$ by $p$ and $(r+1)H$, those with $Z+\Phi$ by $q$ and $rH$, and the last by $me$. For $(r+1)H$ retain (6), with its coefficient $1/4$, on $U(Z-\Phi)$. At the input apply (6b) to $u=(UZ)_{ij}$ and $w=(U\Phi)_{ij}$, with $\chi=\chi_i$. There is no assertion that $w=\chi_i u$. Thus
$$
 \begin{split}
 \|Z\|_{F,o}^2-\|UZ\|_{F,i}^2
 &\ge \sum_{\rm input}m\left[L|w-\chi u|^2+
                \frac{dh_x}4|u-w|^2\right].
 \end{split} \tag{6c}
$$
All terms being compared are finite on the source; the target sums then converge by the comparisons. At $z=0$, $y/\eta-x=0$ but the coefficient here contains $d=(1-\eta)/\eta>0$.

On the input side $Y=-a$ where $a=h_x/2>0$. For $v\le1$ we have $X\le a$. At $X<-a$ we have $\chi<0$. On $[-a,a]$,
$$
 \chi\le\frac{X+a}{b(X)+b(a)}\le\frac a{b(a)}=\tanh a<1 .
$$
Indeed $|b'|\le1$ (for $u>0$, $b'=(\sinh u\cosh u-u)/\sinh^2u$ is between zero and one since $1-e^{-2u}\le2u$; use evenness and continuity). With $b(u)>|u|$ this makes the ratio increasing. By the triangle inequality and Cauchy–Schwarz,
$$
 |w-\chi u|^2+|u-w|^2\ge\tfrac12(1-\tanh a)^2|u|^2
$$
on this half of the spectrum, including $v=1$. Drop the remaining nonnegative terms and use $F\le(x+1)h_xm$. We obtain (5) with
$$
 \delta=\frac{\min(1,dh_x/4)(1-\tanh a)^2}{2(x+1)h_x}>0.
$$
This constant depends only on the channel and prescribed entropy, not on the spectra or any regularization parameter.

## 3. Selecting an arbitrary optimizer

### Energy and compactness

Write $W=I+N$. All state limits are in trace norm unless specified otherwise. We give the estimates used for these limits. For faithful $\xi$ and a state $\theta$ with both finite entropy and finite cross entropy $\operatorname{Tr}\theta(-\log\xi)$, put
$$
 D(\theta\Vert\xi)=\operatorname{Tr}\theta(-\log\xi)-S(\theta).
$$
In eigenbases of the two states let their eigenvalues be $p_i,q_j$ and the squared overlaps $a_{ij}$. The two arrays $p_i a_{ij}$ and $q_j a_{ij}$ are probability distributions; include kernel vectors. Their classical relative entropy is exactly $D$. Jensen applied to $\sqrt{q_j/p_i}$ under the first distribution gives
$$
 D\ge -2\log\operatorname{Tr}\sqrt{\theta}\sqrt{\xi}
 \ge\|\sqrt{\theta}-\sqrt{\xi}\|_2^2,\qquad
 \|\theta-\xi\|_1\le 2\sqrt{D} . \tag{6d}
$$
Here $\|\cdot\|_2$ is Hilbert–Schmidt norm; factor the difference of the squares on the left and right of the root difference. In particular equality at zero means identical states. With $\xi=e^{-K}/\operatorname{Tr}e^{-K}$, for $K$ bounded below and finite positive partition function, this proves the Gibbs minimum of $\operatorname{Tr}\theta K-S(\theta)$, provided $\xi$ belongs to the domain in question.

If $e(\theta)\le E<\infty$, then $S(\theta)\le ng(E/n)$. Indeed diagonal entropy in the number basis bounds $S$ from above by concavity of $-t\log t$ and summation of nonnegative terms. Compare the number probabilities to those of $\omega_{E/n}$ using $-p\log p\le-p\log q+q-p$. At $E=0$ the state is the vacuum. In particular all finite-energy states have finite entropy, and $ng(E/n)=O_n(1+\log(1+E))$.

Write $P_M=1_{\{N\le M\}}$, $Q_M=I-P_M$ for integers $M\ge0$. The tail probability $t=\operatorname{Tr}\theta Q_M\le E/(M+1)$. The off-diagonal blocks have trace norm at most $\sqrt{t(1-t)}$ by factoring through $\sqrt\theta$. Uniform approximation by finite-dimensional compressions and lower semicontinuity of energy (supremum over number cutoffs) give compactness of the energy ball. The entropy after pinching to these two blocks is between $S(\theta)$ and $S(\theta)+H_2(t)$, with $H_2$ binary entropy in nats. The lower bound follows by averaging the state with its conjugate by $P_M-Q_M$. For the upper bound split each vector of an eigenensemble into the two projections, taking normalized nonzero pieces and weighting by their squared norms. The entropy of this ensemble's weights is at most $S(\theta)+H_2(t)$ by concavity of $H_2$. It dominates the entropy of the mixture: the Gram matrix of the weighted vectors has the mixture's nonzero spectrum and the weights on its diagonal. These concavity statements can also be seen by taking diagonal entropies in the eigenbasis of the mixture.

In the pinched entropy, besides $H_2(t)$ and the low-block entropy times $1-t$, the contribution of the tail is bounded by $tn g(E/(tn))$, interpreted by continuity at zero. Both errors tend to zero uniformly as $M\to\infty$. The low-block expression is continuous in finite dimension, so entropy is continuous on each energy ball. The normalized compressions of a fixed state of finite energy converge to it, and their energies converge by summability of the number expectation. Channel outputs converge by trace-norm contraction and have a common energy bound by Section 1.

### Tangency and penalized minimization

Denote $A_r(\rho)=(S(\rho)-ng(r))/h_r$.
The function $u\mapsto g(\eta g^{-1}(u)+(1-\eta)z)$ is strictly
convex on the positive axis. Indeed its derivative at $g(r)$ is
$\eta h_{\eta r+(1-\eta)z}/h_r$, whose logarithmic derivative in
$r$ is $1/J(r)-\eta/J(\eta r+(1-\eta)z)>0$. Here
$$
 J(r)=r(r+1)h_r=r+\tfrac12-\int_0^1\frac{t(1-t)}{r+t}\,dt
$$
is strictly concave with $J(0)=0$ by continuity. It is also increasing by the integral formula, so $J(\eta r+(1-\eta)z)\ge J(\eta r)>\eta J(r)$. Hence (1) and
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
$0<\epsilon\le1$, $0<\zeta\le\epsilon$, $0<\kappa<1/2$, and put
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
Relative entropy is as in (6d). By concavity of output entropy,
$$
 \mathcal J\ \ge\ (1-\kappa)G(\rho)
      +\epsilon wD(\rho\Vert\pi)/h_x+\zeta\operatorname{Tr}\rho W^4\ \ge0 .
                                                               \tag{9a}
$$
Indeed $\sigma$ is a mixture of the raw output and a state of entropy $ng(y)$; (1) is used only for the raw output. The trial $\omega_x$ has $\sigma=\omega_y$ and gives an upper bound $C_\pi(\epsilon+\zeta)$ independent of $\kappa$. At fixed positive parameters a minimizing sequence has bounded fourth moment by (9a). On a common energy ball containing that sequence, (8) gives
$$
 D(\rho\Vert\pi)= h_x e(\rho)+\operatorname{Tr}\rho B+c-S(\rho),
$$
which is lower semicontinuous. So is the fourth moment. The entropy terms are continuous there, so compactness gives a minimum still in the domain. At every minimum, $w>\eta/2$ implies
$$
 D(\rho\Vert\pi)\le C'_\pi,\qquad e(\rho)\le C''_\pi,\qquad
 \operatorname{Tr}\rho W^4\le C_\pi(\epsilon+\zeta)/\zeta .
$$
The second bound follows from logarithmic entropy growth in the expression for $D$. Only the last bound may depend on the ratio of the two penalties. All three are uniform in $\kappa$; none need be uniform as $\pi$ varies. From now through (17), $\rho$ denotes any such minimum.

## 4. Regularity and the three estimates for the pullback

### Gibbs equation at fixed positive penalties

Put $H_o=-\log\sigma$ and $T=P^*$ on bounded operators. Since $\sigma\ge\kappa\omega_y$ and $y>0$, $\sigma$ is faithful and
$$
 0\le H_o\le -\log(\kappa\omega_y)\le C_y(1+|\log\kappa|)W
$$
as forms on $D(W^{1/2})$. For the logarithm order one may first add $\delta I$ to each operator, use operator monotonicity (integrate the ordered resolvents), then let $\delta\downarrow0$ in the quadratic forms. Define $T H_o$ by increasing bounded spectral cutoffs. On $D(W^{1/2})$ the limit is a positive form bounded by a constant times $W$, since $T N=\eta N+(1-\eta)nz I$ in expectations. Monotone convergence yields the corresponding trace identity on every finite-energy state. The replacement level is positive for this entire argument.

For a competitor $\rho'$ of finite fourth moment use primes on the resulting outputs, keeping $\pi,\epsilon,\zeta,\kappa$ fixed. Replace $S(\sigma')$ by $\operatorname{Tr}\sigma' H_o$ in (9); this adds $D(\sigma'\Vert\sigma)/h_y$ to the objective and adds zero at the minimizing state. Thus $\rho$ minimizes the majorant too. Using (8), the majorant, up to constants independent of $\rho'$, is
$$
 \operatorname{Tr}\rho' K_0-\frac{aw}{h_x}S(\rho'),\qquad
 K_0=\frac{1-\kappa}{h_y}T H_o+\epsilon wN+
       \frac{\epsilon w}{h_x}B+\zeta W^4 .
$$
In particular the entropy coefficient is $-(1+\epsilon)w/h_x$, because the penalty contains $-S(\rho')$.

Here are the details ensuring that a Gibbs minimizer is admissible. Shift $(h_x/(aw))K_0$ by a scalar to absorb the negative part of the bounded $B$ term. The resulting form has the shape
$$
 K=b W^4+W^{1/2} C W^{1/2},\quad b=\zeta h_x/(aw)>0,\quad
 0\le C\text{ bounded},\quad D(K^{1/2})=D(W^2).
$$
Indeed the lower-order positive part is bounded above by a finite multiple of $W$; conjugation by $W^{-1/2}$ therefore defines a bounded positive form. No commutation with $W$ is required. This also verifies the precise hypotheses of the Gibbs lemma [1, Lemma 4.1]. To see its conclusion directly, factor the form as $W^2 L W^2$ with $L=bI+W^{-3/2} C W^{-3/2}$. It is closed since its form norm is equivalent to that for $W^4$. The associated operator has inverse $W^{-2}L^{-1}W^{-2}$ by testing the form equation. The inverse is compact, positive and injective. By the min-max principle $K\ge bW^4$ gives a polynomial upper bound on the eigenvalue counting function (there are $\binom{M+n}n$ number vectors through $M$ photons).

For a normalized eigenvector $\psi$ at energy $u$ of $K$, $\|W^2\psi\|^2\le u/b$. Testing the form equation against each number vector and dividing by the square root of its $W$ value gives
$$
 b W^{7/2}\psi=uW^{-1/2}\psi-C W^{1/2}\psi
$$
coordinatewise. The right side is square summable with norm at most $u+\|C\|\sqrt{u/b}$. Thus the eigenvector belongs to $D(W^{7/2})$ and its seventh moment is polynomially bounded in $u$. Summing with weights $e^{-u}$ proves finiteness and positivity of the partition function and finiteness of the Gibbs seventh moment. By (6d) this faithful Gibbs state is the unique minimizer on the admitted domain. It must equal $\rho$.

Consequently $H_i=-\log\rho$ obeys, on $D(W^2)$,
$$
 \frac{aw}{h_x}H_i=
 \frac{1-\kappa}{h_y}T H_o+\epsilon w N+
 \frac{\epsilon w}{h_x}B+\zeta W^4+\text{scalar}. \tag{10}
$$
We have $0\le H_i\le C_{\epsilon,\zeta,\pi,\kappa}W^4$. Both $\gamma$ and $\sigma$ also have finite seventh moments: the environment and replacement have all moments finite, the rotation preserves total number, and on output number vectors $W_{\rm retained}^7\le(1+N_{\rm total})^7$. The same argument for the fourth moment is uniform in $\kappa$ at fixed $\epsilon,\zeta,\pi$. No uniform seventh moment or uniform input log bound is used.

### Comparisons for centered tests

For bounded output tests centered at $\sigma$, define
$$
 T_c Z=TZ-(\operatorname{Tr}\gamma Z)I,\qquad U Z=\sqrt{(1-\kappa)/a}\ T_c Z.
$$
The $q$ squared norm is $\operatorname{Tr}\theta Z^\dagger Z$ and the $p$ squared norm is $\operatorname{Tr}\theta ZZ^\dagger$ at the relevant state $\theta$. Schwarz for the unital completely positive $T$ gives
$\|T_c Z\|_{q,i}^2\le\operatorname{Tr}\gamma Z^\dagger Z-|\operatorname{Tr}\gamma Z|^2$. This is the variance at $\gamma$, at most the variance at $\sigma$ divided by $1-\kappa$ by the mixture formula. Apply this also to $Z^\dagger$ to obtain both arithmetic comparisons in (4).

By the Gibbs equation the increase of the majorant equals $awD(\rho'\Vert\rho)/h_x$, all terms finite since $\rho'$ has finite fourth moment. Subtract back the majorization error. Minimality in (9) gives
$$
 \frac{D(\sigma'\Vert\sigma)}{h_y}\le\frac{aw}{h_x}D(\rho'\Vert\rho). \tag{11}
$$
Choose $D_0$ traceless Hermitian on a finite input eigenblock. For all sufficiently small real $t$ of either sign, $\rho'=\rho+tD_0$ is a state of finite fourth moment, by faithfulness on this block and the eigenvector estimate. For any Hermitian centered output test $Z$ of Section 2 use (6d) against the normalized exponential of $\log\sigma+tZ$ to lower bound the numerator on the left by
$$
 t\operatorname{Tr}\sigma' Z-\log\operatorname{Tr}\exp(\log\sigma+tZ).
$$
Its first term is $t^2(1-\kappa)\operatorname{Tr}D_0 TZ$. For the second term the constant and linear coefficients vanish. Its second derivative at zero is $\|Z\|_{m,o}^2$: on the finite block differentiate the exponential using
$D\exp_A(B)=\int_0^1 e^{(1-s)A}B e^{s A}ds$, giving the logarithmic mean. The scalar tail contributes its mass times the squared scalar, and the square of the full first derivative vanishes by centering. On the right of (11) only the finite block varies; the first derivative is zero and the second derivative of relative entropy is $\sum |(D_0)_{ij}|^2/m_{ij}$ by the divided differences of $\log$ (equivalently invert the exponential derivative). Divide by $t^2/2$ and let $t\to0$ at fixed blocks. This yields
$$
 \frac{2(1-\kappa)\operatorname{Tr}D_0 TZ-\|Z\|_{m,o}^2}{h_y}
 \le\frac{aw}{h_x}\sum_{ij}\frac{|(D_0)_{ij}|^2}{m_{ij}}.
$$
In the input Hilbert space with weight $1/m$, the trace functional has norm one since $\sum_i m_{ii}=1$. Finite Hermitian blocks with trace zero are dense in the traceless Hermitian subspace: truncate to the first $M$ eigenvectors, then correct the trace at one fixed diagonal coordinate, whose weight is finite. The representative of $\operatorname{Tr}D_0 TZ$ on this subspace is $m_{ij}(T_c Z)_{ij}$; the projection subtracts the expectation since $m_{ii}=p_i$. Maximizing the linear term minus its quadratic cost therefore gives
$$
 \|T_c Z\|_{m,i}^2\le \frac{aw h_y}{(1-\kappa)^2 h_x}\|Z\|_{m,o}^2 .
$$
Real and imaginary Hermitian parts are orthogonal for the squared norm of their complex combination because $m$ is symmetric. Hence the bound extends to the full complex test space. Multiplying by $(1-\kappa)h_x/a$ gives exactly the third comparison in (4). This proves (5) for the required pullback.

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
We prove, for the states at a minimum,
$$
 \operatorname{Tr}\Delta_r(-\log\theta)/h_r=I_r-(e'-nr),\qquad
 \Delta_y=(1-\kappa)P(\Delta_x).                             \tag{12}
$$
We always apply $\Delta$ to the state indicated by its subscript. The following checks give the needed domains, rather than assuming the hypotheses of [1, Lemmas 5.2, 6.1 and 6.2] on the unregularized optimizer.

### Trace domains and the first identity

Use $\|A\|_{[s]}=\|W^s A W^s\|_1$ where the weighted product is taken initially on finite-number vectors. For positive $\theta$ this norm is its $2s$-moment, possibly infinite. For finite norm its compressions converge in that norm, by trace-norm convergence of the cutoffs of $W^s\theta W^s$. Each $W^2 d_j^{\#}W^{-3}$ is bounded for $d_j^{\#}=d_j,d_j^\dagger$, by the one-step shift and square-root number coefficient. Also $W^2 d_j^\dagger d_j W^{-3}$ and the reversed-order version are bounded. Factoring around $W^3\theta W^3$ thus shows the generator maps $\|\cdot\|_{[3]}$ continuously into $\|\cdot\|_{[2]}$. Its trace is zero by truncation. Forms $H$ with $0\le H\le CW^4$ pair with the latter space by the trace against the bounded $W^{-2}H W^{-2}$.

Let $H=-\log\theta$ and $H_k=-\log p_k$ in its eigenbasis. The seventh moment ensures every eigenvector $\psi_k$ belongs to $D(W^{7/2})$. Finite eigenbasis sums of $\theta$ converge in $\|\cdot\|_{[3]}$ by summability of $\sum p_k\|W^3\psi_k\|^2$. In the pairing of a single jump term with $H$, the vector $d_j^{\#}\psi_k$ is in $D(W^2)$ and the expectation is at most $C'\langle W^5\rangle_k$ by the number shift; $\langle\cdot\rangle_k$ denotes expectation on $\psi_k$. For the anticommutator the vector $d_j^\dagger d_j\psi_k$ or $d_jd_j^\dagger\psi_k$ is also in $D(W^2)$. The form pairing with $\psi_k$ uses the eigenvalue $H_k$, and is bounded by
$C'\langle W^4\rangle_k\langle W\rangle_k\le C'\langle W^5\rangle_k$
by scalar Hölder. Hence the nonnegative logarithmic pieces are summable separately.

In particular the lowering flux from $k$ to $l$ contributes
$(r+1)p_k(H_l-H_k)|(d_j)_{lk}|^2$; the reverse raising flux contributes $rp_l(H_k-H_l)|(d_j)_{lk}|^2$. Their sum divided by $h_r$ is $-vK_{lk}|(d_j)_{lk}|^2$. Centering changes only the diagonal, where $v=0$. Also
$$
 \sum_{j,l,k}K_{lk}|(c_j)_{lk}|^2=(r+1)e'-r(e'+n)=e'-nr
$$
by $\sum_j\operatorname{Tr}\theta c_j^\dagger c_j=e'$ and the commutators. Adding the two absolutely convergent sums gives $I_r$ by $K=F(1-v)$, proving its finiteness and the first equation of (12). For bounded tests the coefficient pairing follows first on finite blocks and then by compressing in the eigenbasis: the compressions converge strongly together with their adjoints and are uniformly bounded, hence converge in both arithmetic norms and against the trace-class weak coefficients. The inequality $F\le (r+1)h_r(p+q)/2$ upgrades this to the $F$ norm as well. Centered finite tests are dense in the centered weighted space by rectangular truncation and subtraction of the diagonal mean, a bounded functional since $F_{ii}=p_i$.

### Channel covariance

Apply the sum of the two generators to $\rho\otimes\omega_z$, with parameters $x$ on the signal and $z$ on the environment. For one thermal mode the link between levels $k,k+1$ balances because $(z+1)p_{k+1}=zp_k$; there are no off-diagonal entries. This includes $z=0$, and summing over modes gives stationarity. The joint result is thus $\Delta_x\otimes\omega_z$.

For one mode pair, rotation leaves the sum of the two unweighted lowering dissipators invariant by orthogonality. On taking the partial trace only the retained one remains. The other terms are $x$ and $z$ times the heat expression in the respective port,
$$
 \mathcal D[d]+\mathcal D[d^\dagger]=
 -\tfrac12([d,[d^\dagger,\cdot]]+[d^\dagger,[d,\cdot]]) .
$$
After rotation, any outer discarded commutator has zero partial trace by cyclicity, and a discarded inner commutator commutes with the retained outer action as a superoperator. Thus only the two retained factors contribute, giving coefficient $\eta x+(1-\eta)z=y$. This yields the parameter-$y$ generator on $\gamma$. Linearity and stationarity of $\omega_y$ give the second equation in (12).

For this argument start with the joint state compressed to finite total number and then send the cutoff to infinity at fixed parameters. Before taking the limit use the entire two-generator sum, without assuming the compressed environment stationary. The joint third weighted trace norm converges by the seventh moments. Rotation preserves all total number weights. Partial trace is contractive between the corresponding weighted spaces at each order $s$ used here: sandwich first by the contraction $W_{\rm retained}^s(1+N_{\rm total})^{-s}$ and then trace out the discarded port. These facts and the generator bound above justify the limit on both sides.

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
Here is the calculation, including the commutator terms of [1, Lemma 5.3]. For a state $\theta$ and a retained observable $Z$, the uncentered expression equals the expectation of $d_j^\dagger Z+r[d_j^\dagger,Z]$. The centered one subtracts $\bar\mu_j\operatorname{Tr}\theta Z$. All products in this paragraph are weak trace pairings. Let $\widehat Z$ be the two-port pullback of $Z\otimes I$ by the rotation. In the joint input state take the uncentered signal expression on $\widehat Z$ multiplied by $\sqrt\eta$ and the environment expression multiplied by $\sqrt{1-\eta}$. The terms without the bracket give the retained creation term. In the rotated basis the discarded creation operator commutes with $Z\otimes I$. The retained components in the two commutator terms give coefficients $\eta x$ and $(1-\eta)z$. Thus the sum is the raw output expression with parameter $y$.

The environment expression is zero: in each number link its coefficient is the square-root number factor times $(z+1)p_{k+1}-zp_k=0$, even at vacuum. The signal expression uses $TZ$ by the product input. These identities can be checked first on finite total-number matrix entries: discarded creators on the two sides give identical matrix elements, and a retained creator against an arbitrary bounded test is read by moving it to the bra or ket on the appropriate side. Passing from the compressed state to the full state is valid since products by one creation or annihilation on either side converge in trace norm under $\|\cdot\|_{[1/2]}$ convergence, by boundedness after the corresponding inverse half weight. The raw output thus has centered functional $\sqrt\eta\,Q_{i,j}(T_cZ)$; subtracting a scalar in $T_c$ changes no centered functional.

For the mixture, the uncentered expression is linear, zero on $\omega_y$ by the same number-link identity, and the new mean is $1-\kappa$ times the raw mean. The difference between centering first and centering the mixture is therefore
$(1-\kappa)\sqrt\eta\,\bar\mu_j\operatorname{Tr}[(\gamma-\sigma)Z]$,
which gives (13).

### A uniform remainder estimate in the innermost limit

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

For the remainder, set $\Lambda Z=\sqrt{\kappa(1-\kappa)}\operatorname{Tr}[(\gamma-\omega_y)Z]$. The difference between variance at the mixture and the mixture of the two variances is exactly $|\Lambda Z|^2$, for either choice $Z^\dagger Z$ or $ZZ^\dagger$. Thus $|\Lambda Z|^2$ is bounded by both arithmetic squared norms at $\sigma$. Apply the logarithmic-mean construction of Section 2 to this map into one scalar coordinate of both weights one. The source multipliers in the minimizing splits depend only on $p/q$, so preserve centered tests. We get $|\Lambda Z|^2\le\|Z\|_{m,o}^2$. Since $F\ge yh_y m$, the list of remainder functionals has squared dual norm at most
$$
 \frac{\kappa(1-\kappa)\eta|\mu|^2}{yh_y}\le C_\pi\kappa .
$$
Here $|\mu|^2\le e(\rho)$ and $y>0$ even in the vacuum case.

For fixed $\epsilon,\zeta$ we have $I_y=O_{\epsilon,\zeta,\pi}
(1+|\log\kappa|)$: in the expression with $K_{lk}(1-v)$ use the
linear output log bound in Section 4, the number shifts and the uniform
second moment from the fourth moment bound. In detail, the crossed
logarithms involve expectations of $c_j^\dagger H_o c_j$ or
$c_j H_o c_j^\dagger$, bounded as forms by
$C_\pi(1+|\log\kappa|)W^2$. The uncrossed ones use products of
two first moments of $W$, bounded by the second moment. The constants are uniform in $0<\kappa<1/2$ for fixed $\pi,\epsilon,\zeta$. Consequently for a finite $C_{\pi,\epsilon,\zeta}$,
$$
 I_y\le aw(I_x-\lambda I_x^+)+
 C_{\pi,\epsilon,\zeta}\sqrt{\kappa(1+|\log\kappa|)}.           \tag{15}
$$
Indeed for the remainder list $R$, use $\|Q_o\|^2\le\|Q_o-R\|^2+2\sqrt{I_y}\|R\|$ and (14); no bound on the input logarithm uniform in $\kappa$ is required.

### Pairing the Gibbs equation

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
For the first identity use $\mu_o=(1-\kappa)\sqrt\eta\,\mu$ and
$e(\sigma)-ny=w(e(\rho)-nx)$. For the last two, the expectation of a polynomial $f(N)$ under the generator is computed on the number basis using the rates $(x+1)N$ downward and $x(N+n)$ upward, hence the increments $f(N\pm1)-f(N)$. The polynomial $p_x$ has leading term $-4N^4$, so has a finite upper bound on all nonnegative integers. To bound $|\operatorname{Tr}\Delta_x B|$, move each creation or annihilation onto the finite block $B$ by cyclicity: each resulting operator is supported at most one level higher, hence bounded for this fixed $\pi$. The argument is valid also for nondiagonal $B$.

The left side of (10) after pairing is $aw[I_x-(e'_i-nx)]$. On the right the output term is $I_y-(e'_o-ny)$, the number term $\epsilon w(nx-e(\rho))$, and the scalar term zero. Subtracting the left side, the coefficients of $e'_i-nx$ cancel since $a=1+\epsilon$. Thus
$$
 0=I_y-awI_x-(\kappa+\epsilon)w|\mu|^2
       +\zeta\operatorname{Tr}\rho\,p_x(N)
       +\frac{\epsilon w}{h_x}\operatorname{Tr}\Delta_x B.
$$
Using (15) and dropping the nonpositive mean term gives
$$
 aw\lambda I_x^+\le C\zeta+C_\pi\epsilon+
 C_{\pi,\epsilon,\zeta}\sqrt{\kappa(1+|\log\kappa|)} .         \tag{16}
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

## 7. Removing the penalties and selecting the original optimizer

We give a diagonal construction with two distinct cutoffs. First keep **one** reference $\pi$ as in (8) fixed. The optimizer $\rho_*$ has finite energy and $G(\rho_*)=0$, but may have a kernel and need not have a fourth moment. No generator or logarithmic derivative will be applied to it.

### Step 1: finite trial, then fourth moment cost, then replacement

For integers $j\ge2$, put $\epsilon=1/j$. For this $\epsilon$ make the following choices in order.

1. For integer $M\to\infty$ with $t_M=\operatorname{Tr}P_M\rho_*>0$, let $R_M=P_M\rho_*P_M/t_M$. Section 3 gives $R_M\to\rho_*$ with converging energy, and $S(R_M)\to S(\rho_*)$, $S(P R_M)\to S(P\rho_*)$. Hence $G(R_M)\to0$. By (8), $D(R_M\Vert\pi)\to D(\rho_*\Vert\pi)<\infty$: the energy term converges and $B$ is bounded. Fix $M\ge j$ so that $0\le G(R_M)\le\epsilon^2$ and $|D(R_M\Vert\pi)-D(\rho_*\Vert\pi)|\le\epsilon$. Denote this trial by $R$.
2. With the trial fixed, choose $0<\zeta\le\epsilon^2/(1+\operatorname{Tr}R W^4)$. Its fourth-moment cost is at most $\epsilon^2$. There is no upper bound assumed on the unpenalized moments of these trials as $j$ grows.
3. Now fix $\pi,\epsilon,R,\zeta$. As $\kappa\downarrow0$ in $(0,1/2)$, the output $(1-\kappa)P R+\kappa\omega_y$ converges to $P R$ on a bounded-energy set and $w\to\eta$. Therefore the first two terms of (9) on $R$ converge to $G(R)$. Meanwhile the last term in (16) tends to zero **uniformly for minimizers at these fixed parameters**, since its coefficient is finite and independent of $\kappa$. Choose $0<\kappa\le\epsilon^2$ so each of the two errors is at most $\epsilon^2$ in absolute value. No common rate as $\zeta$ or $\epsilon$ decreases is needed.

Let $\rho_j$ be any minimum at these parameters. The estimate from the trial and (9a) give
$$
 \begin{aligned}
 (1-\kappa)G(\rho_j)+\epsilon w D(\rho_j\Vert\pi)/h_x
 &\le\mathcal J(\rho_j)\le\mathcal J(R)\\
 &\le 3\epsilon^2+\epsilon w\big[D(\rho_*\Vert\pi)+\epsilon\big]/h_x .
 \end{aligned} \tag{18}
$$
In particular, since $w\ge\eta/2$,
$$
 G(\rho_j)\longrightarrow0,\qquad
 D(\rho_j\Vert\pi)\le D(\rho_*\Vert\pi)+(1+6h_x/\eta)\epsilon .
$$
By (16),
$$
 I_x^+(\rho_j)\le
 \frac{2}{\eta\lambda}\left(C\epsilon^2+C_\pi\epsilon+\epsilon^2\right)
 \longrightarrow0 .
$$
These are limits as $j\to\infty$ for the selected sequence, not joint assertions in three independent variables.

### Step 2: compactness with the reference still fixed

The common energy bound gives a subsequence converging to a finite-energy state $\rho_\pi$. Entropy continuity on that ball and on the channel image gives $G(\rho_\pi)=0$. By strict tangency in (7) its entropy equals $ng(x)$. Equation (8), entropy continuity and lower semicontinuity of energy imply
$$
 D(\rho_\pi\Vert\pi)\le\liminf D(\rho_j\Vert\pi)\le D(\rho_*\Vert\pi)        \tag{19}
$$
along the subsequence.

For a state $\theta$ of energy at most $E$, the terms omitted by compressing the mean of mode $i$ to number at most $M\ge1$ have absolute sum bounded by
$$
 \begin{aligned}
 \sum_{|\mathbf k|>M,\ k_i>0}\sqrt{k_i}\,
     |\theta_{\mathbf k,\mathbf k-\mathbf e_i}|
 &\le\left(\sum_{\mathbf k} k_i\theta_{\mathbf k,\mathbf k}\right)^{1/2}
 \left(\sum_{|\mathbf l|\ge M}\theta_{\mathbf l,\mathbf l}\right)^{1/2}
 \le E/\sqrt M .
 \end{aligned}
$$
Use positivity of the two-by-two minors and the one-to-one number shift. The compressed observable is bounded. Thus the means converge on the subsequence by first taking its limit at fixed $M$, then $M\to\infty$. Consequently $e'=e-|\mu|^2$ is lower semicontinuous there. By (17),
$$
 e'(\rho_\pi)\le\liminf e'(\rho_j)
 \le\limsup e'(\rho_j)\le nx .
$$
The displacement $D(-\mu)$ at the limiting mean takes $\rho_\pi$ to a state $\theta$ of the same entropy and energy $e'(\rho_\pi)$. This uses the number quadratic form, a sum of squared annihilator norms, and the displacement shift of each annihilator. Hence
$$
 D(\theta\Vert\omega_x)=n\log(1+x)+h_xe'(\rho_\pi)-ng(x)
        =h_x(e'(\rho_\pi)-nx)\le0.
$$
Equation (6d) gives $\theta=\omega_x$. We have proved that **for each fixed** reference in (8) there is a displaced thermal product satisfying (19).

### Step 3: only now vary the reference

Use a new integer $m\to\infty$, independent of the trial cutoff $M$ in Step 1. For each sufficiently large $m$ let
$$
 \alpha_m=\frac1{m+1},\qquad
 \pi_m=(1-\alpha_m)R_m+\alpha_m\omega_x,\qquad
 R_m=P_m\rho_*P_m/t_m .
$$
The reference is faithful since $x>0$. It is block diagonal across $P_m,Q_m$ and equals $\alpha_m\omega_x$ outside. Thus (8) holds with $c_m=n\log(1+x)-\log\alpha_m$ and
$B_m=P_m(-\log\pi_m-h_xN-c_m I)P_m$, bounded at this $m$. Steps 1–2 apply anew for each such $m$, even if $\|B_m\|$ grows.

For the inside cross entropy use $P_m\pi_m P_m\ge(1-\alpha_m)R_m$ on the finite cutoff space. Add $\delta P_m$ on both sides, use monotonicity of $\log$, trace against $t_mR_m$ and let $\delta\downarrow0$ **at fixed $m$**. The left has a strictly positive logarithm argument, and zero eigenvalues of $R_m$ have zero trace weight on the right. Thus the inside contribution to $\operatorname{Tr}\rho_*(-\log\pi_m)$ is at most
$$
 t_m \big[S(R_m)-\log(1-\alpha_m)\big]\longrightarrow S(\rho_*).
$$
No off-diagonal block contributes because the logarithm is block diagonal. The outside contribution is exactly
$$
 h_x\operatorname{Tr}\rho_*Q_m N+
 (1-t_m)\big[n\log(1+x)+\log(m+1)\big]\longrightarrow0 .
$$
Indeed the first term tends to zero by summability of the energy series and $1-t_m\le e(\rho_*)/(m+1)$. Subtracting $S(\rho_*)$ and using nonnegativity proves $D(\rho_*\Vert\pi_m)\to0$. With (19) and (6d) the triangle inequality yields
$$
 \|\rho_{\pi_m}-\rho_*\|_1\le4\sqrt{D(\rho_*\Vert\pi_m)}\longrightarrow0 .
$$
Finally this displacement orbit is closed in trace norm. By the coherent expansion in Section 1, the expectation of a displaced $\omega_x$ with label $\alpha$ in any fixed coherent vector with label $\beta$ is $(1+x)^{-n}\exp(-|\alpha-\beta|^2/(1+x))$. If the labels escaped to infinity on a subsequence, the positive limit would annihilate every coherent vector. Their span is dense by the power series of the coefficients, so the limit would have trace zero. Thus the labels have a convergent subsequence, and strong continuity of displacements (first on coherent vectors, then by density), followed by finite-rank approximation of the trace-class state, proves (2) for $\rho_*$.

## 8. Consequences and limitations

**Stability with an energy cap.** For fixed channel parameters, $n,x$
and a finite common energy bound, a sequence of competitors with
entropy $ng(x)$ whose output entropies approach the minimum has
trace distance to the orbit (2) tending to zero. Otherwise a
subsequence bounded away from the orbit has a further convergent
subsequence by Section 3; both entropies are continuous there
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

The minimization theorem (1) is cited, not reproved here. We have derived the auxiliary scalar, comparison, regularity and compactness facts used above. The equality argument does not require an energy bound
uniform over all competing states. We keep the finite-energy condition
on the optimizer and do not address uniqueness at infinite energy,
unequal attenuations, or equality for two freely varied ports.
For the nontrivial range $x>0$, $0<\eta<1$ the strict slack is (6).
At $\eta=1$ it disappears and uniqueness would be false.

The accompanying scalar calculations recover the minimum and slope
of the interpolation quadratic from three evaluations. The matrix
diagnostics check the signs in (12), (13), including a commutator
correction at finite cutoff, and independently check the two-mode
example described in the README. The revision checks also retain the correction for a finite thermal environment, and test the last reference limit for a rank-deficient input with no fourth moment. These tests are not premises of the proof.

## Appendix. Scalar representation for the extra weight

Here is a derivation of the part of [1, Lemma 3.2] used in Section 2. It concerns ordinary scalar functions only. In the notation there, $f(v)^2$ decreases strictly from one to zero on $[0,\infty)$, since $v\cosh v-\sinh v$ is positive for $v>0$. The real function $\mathcal B$ on $(0,1]$ is therefore well-defined. We show that $-\mathcal B'$ has the stated positive integral representation.

### Inverting the scalar parametrization

Set $a(u)=\sin u/u$, filling in $a(0)=1$. For each $q>0$ let $p_*(q)\in(\pi/2,\pi)$ solve $p\tan p=-q\tanh q$. The left side increases continuously from $-\infty$ to zero on that interval, since its derivative has numerator $p+\sin p\cos p>0$. The region $q>0,\ 0<p<p_*(q)$ for $u=p+iq$ is connected. It is mapped into the fourth quadrant by $a$:
$$
 \begin{aligned}
 |u|^2\operatorname{Re}a&=p\sin p\cosh q+q\cos p\sinh q>0,\\
 |u|^2\operatorname{Im}a&=p\cos p\sinh q-q\sin p\cosh q<0.
 \end{aligned}
$$
For the first sign use the defining boundary if $\cos p<0$; for the second use $\tan p/p>1>\tanh q/q$ if $\cos p>0$. The two straight boundaries have real images, and the curved one has purely imaginary image. Also $|a|\ge\sinh q/\sqrt{\pi^2+q^2}$, so the preimage of a compact subset of the open quadrant stays away from infinity and all boundaries. This is properness. There are no critical points: $a'=0$ would give $u\cot u=1$, whereas
$$
 \operatorname{Im}(u\cot u)=
 \frac{q\sin(2p)-p\sinh(2q)}{\cosh(2q)-\cos(2p)}<0 .
$$
Consequently the map has a holomorphic inverse on the quadrant. Indeed the image is open by local inversion and closed relative to the quadrant by properness. Each fiber is compact discrete, hence finite. Local inverse branches at its points exhaust a sufficiently small neighborhood of the image point (otherwise take a convergent subsequence by properness). This is a connected covering of a simply connected open set and thus has one sheet.

For $\operatorname{Im}s>0$ choose the fourth-quadrant branch of $s^{-1/2}$, let $a(u)=s^{-1/2}$ by this inverse and set $\mathcal B(s)=u\cot u$. Its imaginary part is negative. At positive real $s$ all limiting $u$ are bounded and on a straight boundary: $\sinh q/q$ runs strictly from one to infinity and $\sin p/p$ runs strictly from one to zero for $0<p<\pi$. Thus the limit is unique and for $0<s<1$ it is $u=iv$ giving $s=f(v)^2$, $\mathcal B(s)=b(v)$. The derivatives on the open straight edges are nonzero, so local inversion continues the function analytically there. At $s=1$, $s=1+u^2/3+O(u^4)$ and $u\cot u=1-u^2/3+O(u^4)$ are analytic in $u^2$. In particular $\mathcal B(1)=1,\ \mathcal B'(1)=-1$. On the real interval above one the function decreases, since $\sin p\cos p-p<0$. Below one it also decreases by the original parametrization.

### From imaginary parts to the kernel

We record the scalar integral fact needed twice. If $P$ is analytic with nonnegative imaginary part on the upper half-plane and continues with real values across the positive real line, then
$$
 P(s)=a_0+\beta s+\int_{(-\infty,0]}
 \left(\frac1{r-s}-\frac{r}{1+r^2}\right)d\mu(r),\qquad
 \beta\ge0,\quad \mu\ge0,\quad
 \int\frac{d\mu(r)}{1+r^2}<\infty .
$$
Indeed on putting $s=i(1+z)/(1-z)$, the imaginary part becomes a nonnegative harmonic function $v(z)$ in the unit disk. On circles of radii $\rho\uparrow1$ the measures $v(\rho e^{i\theta})d\theta/(2\pi)$ have fixed mass $v(0)$. A subsequence converges weakly on the circle. The Poisson formula on the smaller disks, with kernels converging uniformly at each fixed interior point, gives the Poisson integral of this limiting measure. There is no mass on the open arcs for positive $r$ by the real continuation. The Poisson kernel for the boundary point 1 contributes $\operatorname{Im}s$ and the kernel at a finite real $r$ contributes $(1+r^2)\operatorname{Im}s/|r-s|^2$. Absorb $1+r^2$ into $\mu$. The subtracted kernel is bounded on compact subsets of the upper half-plane by a constant times $(1+r^2)^{-1}$. Thus the displayed analytic terms account for the imaginary part of $P$, leaving only a real constant.

Apply the formula to $P=-\mathcal B$, taking a divided difference at 1. Then
$$
 G_0(s)=\frac{\mathcal B(s)-1}{1-s}=\beta+
 \int_{(-\infty,0]}\frac{d\mu(r)}{(1-r)(s-r)} .
$$
It is positive at positive real $s$, with $G_0(1)=1$. The imaginary part of $sG_0(s)$ in the upper half-plane is nonnegative since that of $s/(s-r)$ is nonnegative for $r\le0$. It cannot vanish as a complex number: an interior zero would make its imaginary part identically zero by the minimum principle, and the analytic function would then be a real constant, necessarily 1. Hence $R_0=1/(sG_0(s))$ is positive on the positive real axis and $-R_0$ satisfies the same integral fact.

With coefficients $\beta',\mu'$ for $-R_0$ we have for real $s>1$
$$
 R_0(1)\ge R_0(1)-R_0(s)=\beta'(s-1)+
 \int_{(-\infty,0]}\left(\frac1{1-r}-\frac1{s-r}\right)d\mu'(r).
$$
Letting $s\uparrow\infty$ gives $\beta'=0$ and $\int(1-r)^{-1}d\mu'(r)\le R_0(1)$ by monotone convergence. Therefore $R_0(s)$ is this nonnegative leftover constant plus $\int(s-r)^{-1}d\mu'(r)$ for every $s>0$. Finally, for $s=f(v)^2,\ 0<s<1$, differentiation gives
$$
 \frac{ds}{dv}=\frac{2s(1-\mathcal B(s))}{v},\quad
 \frac{db}{dv}=\frac{\mathcal B(s)-s}{v},\qquad
 -\mathcal B'(s)=\tfrac12\big(1/s+R_0(s)\big).
$$
By real analytic continuation the last equality holds on $(0,\infty)$. Push $\mu'/2$ forward by $r\mapsto-r$ and add an atom of mass $1/2$ at zero. This gives the required measure $\nu$, including strict positivity and integrability. In particular (6a) needs no assumptions on the decay of the eigenvalues.

## References

1. OpenAI, [The entropy photon-number inequality](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf), research manuscript dated 24 September 2026, especially Corollary 1.2, Lemma 2.2, Theorem 3.1 and its proof, and Sections 4–6. [Source history](https://github.com/openai/math/commit/adc7f1241b42e322a6451854ab7e4b4c146bf78a).
2. Q. Qian, [Physics Commons PC-90194](https://github.com/OpenRSI-Foundation/physics-commons/issues/1999), 17 December 2026.
3. S. Guha, J. H. Shapiro and B. I. Erkmen, [Classical capacity of bosonic broadcast communication and a new minimum output entropy conjecture](https://arxiv.org/pdf/0706.3416v1), 2007, Appendix A.
4. J. M. Shunia, [The entropy photon-number inequality without an energy assumption](https://hexagonmath.org/2611.00882v1), Hexagon 2611.00882v1, posted 23 November 2026, Theorem 1.1 and Corollary 4.1.
5. Y. Li, [The Sharp Quantum Young Inequality for Bosonic Convolution](https://arxiv.org/pdf/2612.28990v1), 17 December 2026, Corollary 1, (1.8)–(1.9), Section 7.
