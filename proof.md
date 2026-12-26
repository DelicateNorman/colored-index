# Does one magnetic node mean one downhill direction?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. Partial results for review, 26 December 2026.

## A constrained mass question for colored black holes

In four-dimensional logarithmic Einstein–Yang–Mills theory a neutral black hole can carry an exterior magnetic profile $w$ that is nonconstant but returns to a vacuum at spatial infinity [1, 2]. Ask how many independent infinitesimal changes of that profile lower the mass to second order, with the horizon area fixed and the radial Einstein constraint enforced.

**Open question.** Does every smooth, nonextreme, exterior-hyperbolic, asymptotically flat one-node background of Section 1 have magnetic mass index **exactly one** in the sense of Section 2? Only real changes in the magnetic amplitude count here. The question includes all positive couplings and radii for which such solutions exist, without assuming a unique solution at those parameters.

## What is proved here

* We eliminate the mass variation and obtain a local quadratic form. Its leading coefficient contains precisely the radial characteristic factor. The index equals the number of interior zeros of a specified horizon-regular linear solution.
* Near a known rational Schwarzschild gauge profile we prove existence of actual logarithmic black holes, index one and nondegeneracy. In particular this works for each fixed positive logarithmic parameter and all sufficiently large horizon radii. We give no numerical threshold for that theorem.
* For the separate phase and radial connection variations the analogous mass index equals the magnetic node count on **every** background in the stated class, allowing several nodes in that result.
* Exploratory continuation and two independent evaluations of the mass curvature check the formulas. They do not certify a global count.

The mass index is an energetic diagnostic. We make no inference here about the full dynamical spectrum, horizon regularity of time-dependent perturbations or nonlinear stability. Neither the specific heat nor the decay of test fields supplies this index.

\newpage

# 1. The background class

Use the dimensionless conventions of [1, (22)–(25)] and [2, (16)–(21)]. The line element has radial coefficient $N^{-1}$, time coefficient $-NS^2$ and area coordinate $r$. Write the horizon radius as $R>0$ and the logarithmic parameter as $b>0$. Compactify with
$$
 x=R/r,\quad \epsilon=R^{-2},\quad \lambda=R^{-4}/b^2,\quad
 M=2m(r)/R,\quad N=1-xM,\quad p=w'(x).
$$
Hereafter a prime is an $x$ derivative. Infinity is at $x=0$, the horizon at $x=1$. Define
$$
 \begin{gathered}
 A=x^2N,\quad f=w(w^2-1),\qquad
 U=A p^2,\quad V=(1-w^2)^2/2,\quad B=U+V,\\
 P=(1+\lambda x^4 B)^{-1},\qquad
 L(x,M,w,p)=\frac{\log(1+\lambda x^4 B)}{\lambda x^4}.
 \end{gathered}
$$
Use the continuous value $L=B$ when the denominator vanishes. The dimensionless invariant in [2] is $X=R^{-4}x^4 B$; our $U,V$ factor out $R^{-4}x^4$ relative to [2, (45)]. The static equations are
$$
 M'=-2\epsilon L,\qquad (\log S)'=-2\epsilon x^3P p^2,
 \qquad (S P A p)'=S P f . \tag{1}
$$
Require $M,S,w$ real and smooth on $[0,1]$, $M(1)=1$, $N'(1)<0$, $N>0$ for $0\le x<1$, $S>0$, $S(0)=1$, $w(0)=1$ (choose the overall sign), $-1<w(1)<0$, and one simple zero of $w$ in $(0,1)$. The lapse normalization and $M(0)<\infty$ give the asymptotic conditions. Hyperbolicity here means the two strict characteristic inequalities of [2, (46)–(47)] including their endpoint limits:
$$
 H_r=1-2\lambda x^4 P U>0,\qquad
 H_\perp=1-\lambda x^4 P(U+2V)>0 . \tag{2}
$$
For the multiple-node statement allow any finite number of simple interior zeros and $0<|w(1)|<1$. We use (2) as a specification of the admissible backgrounds. The energy derivation below does not purport to prove well-posedness of the nonlinear field equations.

\newpage

# 2. Fixing the area and solving the constraint

For $v\in C_c^\infty(0,1;\mathbb R)$ prescribe $w_t=w+tv$. Keeping $R,b$ fixed, solve just the first equation in (1) with $M_t(1)=1$ and $w_t$ in place of $w$. The time-symmetric magnetic data need not solve the static Yang–Mills equation off the background. In particular **do not hold $N$ fixed**. For small real $t$ the solution exists through $x=0$ and depends smoothly on $t$ by the regular scalar ODE; it agrees with the background near $x=1$. All strict exterior inequalities persist for sufficiently small $t$ by compactness away from that collar.

Our observable is
$$
 Q[v]=\frac{1}{4\epsilon}\left.\frac{d^2 M_t(0)}{dt^2}\right|_{t=0}.
$$
The dimensionless ADM mass is $R M_t(0)/2$, so the sign is the mass sign. The index is the supremum of dimensions of real linear subspaces of tests on which $Q$ is strictly negative away from zero. Independent tests of negative value need not span a negative subspace.

## First variation

At the background, with partial derivatives at fixed $x$,
$$
 L_M=-x^3 Pp^2,\quad L_w=2P f,\quad L_p=2P A p,\quad S'/S=2\epsilon L_M.
$$
For $\mu=\partial_t M_t|_0$ the constraint gives
$$
 (S\mu)'=-4\epsilon SP(fv+Apv')=-4\epsilon(SPAp v)'.
$$
By the horizon condition,
$$
 \mu=-4\epsilon P A p v,\qquad \mu(0)=0 . \tag{3}
$$
Thus the mass is stationary. The same identity applies to variations through regular static solutions with the horizon radius and coupling fixed, even without compact support: the integration constant vanishes since $A(1)=0$. This observation will also explain the absence of a mass integration constant in the linear boundary problem.

\newpage

# 3. Local Hessian

Let $h=(\mu,v,v')$. For $\sigma=\partial_t^2 M_t|_0$ we have
$(S\sigma)'=-2\epsilon S L''[h,h]$ where the Hessian is in $(M,w,p)$. Integrating from the horizon to infinity gives $Q=\int_0^1 S L''[h,h]/2\,dx$. For direct verification,
$$
 \begin{aligned}
 B'[h]/2 &= A p v'+ f v-x^3 p^2\mu/2,\\
 B''[h,h]/2 &= A(v')^2+(3w^2-1)v^2-2x^3p\mu v',\\
 L''[h,h]&=P B''[h,h]-\lambda x^4 P^2(B'[h])^2 .
 \end{aligned}
$$
In this display primes on $B,L$ indicate variations only. Set $D=f+2\epsilon x^3 A P p^3$. Substitution of (3) yields
$$
\begin{aligned}
 Q[v]=\int_0^1 SP\Big\{&A(v')^2+(3w^2-1)v^2
      +8\epsilon x^3 A P p^2 vv'\\
      &-2\lambda x^4P(Ap v'+D v)^2\Big\}\,dx . 
\end{aligned}\tag{4}
$$
The positive-sign mixed term is from gravitational backreaction in the inverse coordinate. The final square has a negative sign because the logarithm is concave. Dropping either term changes the comparison problem.

## Scalar coefficients

Write $Q=\int (a(v')^2+2jvv'+k v^2)=\int(a(v')^2+q v^2)$ with
$$
 \begin{aligned}
 a&=SPA H_r,\\
 j&=SP(4\epsilon x^3 A Pp^2-2\lambda x^4 P A p D),\\
 k&=SP(3w^2-1-2\lambda x^4P D^2),\qquad q=k-j'.
 \end{aligned} \tag{5}
$$
In particular $j$ vanishes at both ends, $q(0)=2$ and $a$ is comparable to $A_0=x^2(1-x)$ on the full open interval. This uses $N'(1)<0$, positivity in the interior, and strict (2). In the ordinary Yang–Mills limit $P=1,\lambda=0$, the mixed term produces the derivative correction to the even potential of [3, (5.5)] after reversing the radial coordinate.

\newpage

# 4. What to count on the whole exterior

Use the completion $\mathcal V$ of compactly supported smooth tests in
$$
 \|v\|_{\mathcal V}^2=\int_0^1 \{A_0(v')^2+v^2\}\,dx .
$$
This embeds locally in $H^1$ and admits continuous point evaluation at each interior location. The extension of (5) is continuous there. Passing to this completion does not change the index: approximate any finite negative basis simultaneously, retaining negative definiteness by continuity of the finite Gram matrix.

**Endpoint detail.** Smooth bounded functions with bounded derivatives, also piecewise smooth continuous ones with finitely many pieces, belong to $\mathcal V$. At zero, a cutoff between $\delta$ and $2\delta$ costs $O(\delta)$ in the squared derivative norm. At one, put $y=1-x$ and take a cutoff rising linearly in $\log y$ from zero at $\delta^2$ to one at $\delta$. Its cost is $O(1/|\log\delta|)$ because $A_0\le y$. Then smooth the remaining interior corners. Thus constant tests below are limits of legal tests, without changing the prescribed vacuum of each actual perturbation.

## A horizon shooting rule

Solve
$$
 -(a u')'+q u=0,\qquad u(1)=1,\quad (a u')(1)=0 . \tag{6}
$$
There is a unique regular solution near 1, obtained from
$$
 u(x)=1+\int_x^1\frac{1}{a(s)}\int_s^1 q(t)u(t)\,dt\,ds .
$$
Since $a(s)\asymp1-s$ there, this is a contraction on continuous functions on a sufficiently short final interval. It gives bounded derivative; smoothness follows iteratively by writing the inner integral divided by $1-s$ as an average of $qu$. Continue to every $x>0$ by ordinary ODE uniqueness. No condition is imposed at zero.

All interior zeros are simple. They are finite in number: there are none near 1, no interior accumulation, and at most one sufficiently near 0 because $q>0$ there. Two such zeros would give zero energy on the intervening interval, impossible by integration against $u$.

\newpage

# 5. Proof of the zero count

**Claim.** The index is exactly the number $l$ of distinct zeros of the solution of (6) in $(0,1)$. This statement does not require nondegeneracy at infinity.

## Upper bound

On any interval without zeros,
$$
 a(v')^2+qv^2=a u^2((v/u)')^2+(a u' v^2/u)' .
$$
Impose $v=0$ at the $l$ zeros. For smooth compactly supported $v$ the boundary terms vanish, including at the simple zeros, since $v^2/u=O(|x-x_i|)$. Thus this subspace of codimension $l$ is nonnegative. This proves the upper bound and handles $l=0$.

## Lower bound without a threshold eigenvalue assumption

List the zeros from the horizon inward as $1>x_1>\cdots>x_l>0$, and put $x_0=1$. For $1\le i\le l$ let $u_i$ equal $u$ on $[x_i,x_{i-1}]$ and vanish elsewhere. These are continuous across interior joins and belong to $\mathcal V$. Let $Q(\cdot,\cdot)$ denote the symmetric bilinear form. Integration by parts gives
$$
 Q(u_i,u_j)=0,\quad
 Q(u_i,v)=a(x_{i-1})u'(x_{i-1})v(x_{i-1})
           -a(x_i)u'(x_i)v(x_i)
$$
for smooth tests $v$ in the second formula. The term at $x_0$ is zero. The pairing matrix against functions taking prescribed values at $x_1,\dots,x_l$ is triangular with nonzero diagonal.

Choose smooth compactly supported $v_j$ so that $Q(u_i,v_j)=-\delta_{ij}$. The Gram matrix of $u_i+\epsilon_1 v_i$ is $-2\epsilon_1 I+\epsilon_1^2(Q(v_i,v_j))$, strictly negative for small positive $\epsilon_1$. Approximate in the form space as in Section 4. This proves the claim.

A counterexample can therefore be certified by a validated background and a count different from one. A computation stopping at two finite radial cutoffs needs additional control of the omitted intervals, notably if the solution of (6) is small near infinity.

\newpage

# 6. Index of the limiting profile

Regard $\epsilon,\lambda$ as two independent small parameters. At $(0,0)$ the solution below is the Schwarzschild test-field solution of Boutaleb-Joutei, Chakrabarti and Comtet [4], also [3, (4.7)–(4.8)], in the coordinate of Section 1:
$$
 M=S=1,\qquad W(x)=\frac{1-\alpha x}{1+\beta x},\quad
 \alpha=(3+\sqrt3)/2,\quad\beta=(3+3\sqrt3)/2 .
$$
Direct differentiation gives $(A_0 W')'=W(W^2-1)$ and $W'=-(\alpha+\beta)/(1+\beta x)^2$. Its unique simple zero is $x_*=1-\sqrt3/3$. Here the form means the limit of (4), not a division by zero in the mass definition:
$$
 Q_0[v]=\int_0^1 \{A_0(v')^2+(3W^2-1)v^2\}\,dx.
$$

## A strictly negative direction

The constant $v=1$ gives $Q_0[1]<-1/2$. For a short rational certificate take $l=1732/1000<\sqrt3<u=1733/1000$. On $[i/16,(i+1)/16]=[s,t]$ use
$$
 |W|\le B_i=\frac{\max(|1-(3+u)t/2|,|1-(3+l)s/2|)}
                         {1+(3+3l)s/2}.
$$
The numerator bounds the entire affine numerator range, not an average. Summing $(3B_i^2-1)/16$ gives less than $-0.58$, checked by rational arithmetic. Section 4 transfers this strict sign to compactly supported tests.

## An upper bound

On tests with $v(x_*)=0$, the identity of Section 5 with $u=W$, $a=A_0$ and potential $W^2-1$ yields
$$
 Q_0[v]\ge 2\int_0^1 W^2 v^2\,dx . \tag{7}
$$
This holds on the whole cut space by density: from a smooth approximant subtract its nodal value times a fixed bump taking value one there. This proves index one. We need a stronger, uniform version to pass to the backreacting problem.

\newpage

# 7. Strictness of the cut and transversality

**Coercivity on the cut.** There is a $\gamma>0$ such that
$$
 Q_0[v]\ge\gamma\|v\|_{\mathcal V}^2\qquad (v(x_*)=0). \tag{8}
$$
Otherwise take cut vectors of norm one with form tending to zero. By (7), $\|Wv\|_2\to0$. Outside a fixed small neighborhood of $x_*$, $|W|$ is bounded below, including at both endpoints. In that neighborhood the $\mathcal V$ bound implies a uniform $H^1$ bound and compactness in $L^2$. Any limit vanishes almost everywhere because $W$ vanishes only at one point. Hence $\|v\|_2\to0$. The derivative part tends to zero by the formula for $Q_0$, contradicting normalization.

**No regular kernel.** Suppose $z\in\mathcal V$ has $Q_0(z,\cdot)=0$. Subtract $z(x_*)$ times the constant function. The result belongs to the cut space and its form is $z(x_*)^2 Q_0[1]\le0$. By (8) it is zero as a vector. The constant direction is strictly negative, hence $z=0$. In particular no nontrivial smooth Jacobi field can match at both ends. A classical regular solution of the Jacobi equation would annihilate compact tests by parts and then the completion by continuity.

**Persistence.** For any family converging to this background in $C^2[0,1]$ with $N(1)=0$ and $(\epsilon,\lambda)\to0$, the coefficients in (5) satisfy
$$
 \|a/A_0-1\|_\infty+\|q-(3W^2-1)\|_\infty\to0 .
$$
Indeed $N/(1-x)\to1$ uniformly by the mean value theorem. Thus the forms converge in the norm of bounded bilinear forms on $\mathcal V$. The **fixed** cut (8) remains coercive, while $Q[1]<0$ persists. The index stays one and the same subtraction excludes any kernel in $\mathcal V$. No assertion about a spectral gap in the dynamical kinetic norm is needed.

It remains to establish that such a family actually exists. A regular two-ended matching argument supplies it.

\newpage

# 8. Resolving both singular endpoints

Write $G=-2\epsilon L$, $K=-2\epsilon x^3 Pp^2$ and $Y=x^4 B$. In the following formulas $N'=-M-xG$, $A'=2xN+x^2N'$ and
$$
 Y'_0=(6x^5N+x^6N')p^2+2x^3(1-w^2)^2+2x^4 f p .
$$
This is $Y'$ omitting only the term $2x^6Np p'$. Use $P'/P=-\lambda P Y'$ in (1). The equations independent of the normalization of $S$ are
$$
 w'=p,\qquad M'=G,\qquad
 A H_r p'= f-\big(A'+A(K-\lambda P Y'_0)\big)p . \tag{9}
$$
All functions on the right are analytic near the limiting solution, including at the endpoints by the series for $\log(1+z)/z$.

## At infinity

Set $w=1+xy$. Then
$$
 xy'=p-y,\quad xM'=xG,\quad
 x p'=\frac{f/x-(A'/x+(A/x)(K-\lambda P Y'_0))p}{N H_r}.
$$
The right side of the last equation limits to $2y-2p$ at zero. Use $y(0)=p(0)=s$, $M(0)=m_0$ with $(s,m_0)$ free. The Jacobian of this singular system (right sides for derivatives multiplied by $x$) has eigenvalues $0,0,-3$.

## At the horizon

Use $t=1-x$, $D_h=N/t$, $M=(1-tD_h)/x$. Then
$$
 t w_t=-tp,\qquad t(D_h)_t=M+xG-D_h,
 \qquad t p_t=-\frac{f-(A'+A(K-\lambda P Y'_0))p}{x^2D_h H_r}.
$$
For free $w(1)=w_h$ set $g=-2\epsilon\log(1+\lambda V(w_h))/\lambda$ with its continuous limit. At $t=0$ the last two right sides are $1+g-D_h$ and $-(f(w_h)+(1+g)p)/D_h$. Hence set $D_h(0)=1+g$, $p(1)=-f(w_h)/(1+g)$. The Jacobian is triangular in $(w,D_h,p)$ with diagonal $0,-1,-1$.

\newpage

# 9. Constructing the large-radius family

## Local analytic solutions with parameters

For completeness consider either system in the form $t z_t=F(t,z;\xi)$ with $F(0,z_0(\xi);\xi)=0$. Here $\xi$ denotes the free data and the two small parameters. After subtracting $z_0$, use the constant Jacobian $J$ at the reference parameters:
$$
 t h_t=Jh+R(t,h;\xi),\qquad R(0,0;\xi)=0 .
$$
The derivative $R_h$ here denotes the partial derivative in $h$; it is arbitrarily small on small complex neighborhoods of the reference point. The subscripts in this paragraph are unrelated to the horizon. On a small disk in $t$, take analytic $h$ with norm $\sup_{t\ne0}|h(t)|/|t|$. Use the map
$$
 h\longmapsto \int_0^1 \sigma^{-J} R(t\sigma,h(t\sigma);\xi)
                     \,\frac{d\sigma}{\sigma}.
$$
The matrix norm of $\sigma^{-J}$ is integrable in $d\sigma$ because all eigenvalues of $J$ are nonpositive, with at most logarithmic powers from Jordan blocks. The map has bounded value at zero input since $R(t,0;\xi)=O(t)$ uniformly. Choose a fixed sufficiently large norm ball, shrink the parameter neighborhood and disk, and obtain a contraction into that ball by the derivative bound. Iteration gives analytic dependence, and differentiating the integral or comparing Taylor coefficients recovers the ODE. The same uniqueness argument applies to $C^1$ solutions starting there: integration from zero gives the same identity since $\sigma^{-J}h(t\sigma)\to0$.

## Matching

Continue from either end to $x=1/2$ by ordinary analytic ODE dependence along the regular reference solution. Match $(M,w,p)$ there with three parameters $(m_0,s,w_h)$. At $(\epsilon,\lambda)=(0,0)$ the reference match is $(1,W'(0),W(1))$. A vector in the kernel of the matching Jacobian gives a global linearized field. Its mass perturbation is constant by $M'=0$ and zero at the horizon. Its amplitude solves the Jacobi equation of $Q_0$ by differentiating (9). It is smooth at both ends, hence zero by Section 7. The three data variations therefore vanish. This proves invertibility.

\newpage

# 10. A nonempty physical regime

The implicit function theorem now gives a locally unique matched family analytic in $(\epsilon,\lambda)$ near zero, with uniform $C^2$ convergence on the closed interval by the endpoint construction and regular interior continuation. Recover $S=\exp(\int_0^x K)$, positive and normalized. The simple horizon, $N>0$ on $[0,1)$, both inequalities in (2) and the single node persist: $N/(1-x)$ stays positive and $W'$ is strictly negative on the closed interval.

It follows that there is a $\delta>0$ such that for
$$
 0<R^{-2}<\delta,\qquad 0<R^{-4}/b^2<\delta
$$
the continued one-node solution exists, has magnetic index one and has no kernel in $\mathcal V$. In particular every fixed $b>0$ admits this conclusion for all sufficiently large $R$. The theorem is local in profile space; it makes no uniqueness assertion for other, remote branches.

\begin{center}
\includegraphics[width=.96\linewidth]{profile.png}
\end{center}

The left panel compares the exact limiting profile with a numerical finite-radius solution. The right panel shows why the limiting constant test works: the integrated negative part outweighs the positive part. The appearance of a single node does not by itself establish (8) in the nonlinear theory. In (4) there is a negative square involving both $v$ and $v'$, together with a mixed term whose integral is not of fixed sign.

## What a change of index would require locally

At any background where a cut subspace is coercive and a negative test exists, the argument of Section 7 persists under small coefficient changes. To go beyond that neighborhood, (6) tests for an extra or missing zero directly. The inequalities in (2) control the principal part but do not give the cut estimate used here.

\newpage

# 11. A different index that does follow the nodes

Let the static real amplitude have $n$ simple nodes as allowed in Section 1. In the spherical magnetic energy with residual radial gauge freedom, replace
$$
 B\ \longmapsto\
 A\,|(\partial_x-i\alpha)W_c|^2+(1-|W_c|^2)^2/2
$$
with complex amplitude $W_c$ and real radial connection $\alpha$. This is the static spherical magnetic invariant of the usual complex-amplitude ansatz [3, Section 2], using the sign convention $W_c\mapsto e^{i\chi}W_c,\ \alpha\mapsto\alpha+\chi'$. Use the same logarithm and mass constraint. We consider **only** $W_c=w+itv$, $\alpha=t h$ for real smooth compact tests.

There is no first-order change of $B$ at fixed metric, so the mass variation is zero identically. Expanding the square gives $(p+t^2 h v)^2+t^2(v'-hw)^2$. Thus the corresponding form is
$$
 Q_{\rm ph}[v,h]=\int_0^1 SP\{A[(v'-h w)^2+2p h v]+(w^2-1)v^2\}\,dx. \tag{10}
$$
No second derivative of the logarithm contributes. In particular this is not the real-amplitude form (4).

## Upper bound

Impose $v=0$ at every node, giving $n$ linear conditions. Then $\chi=v/w$ is smooth and compactly supported by simplicity of the zeros. On substitution of $v=w\chi$ the integrand in (10) becomes
$$
 SPA w^2(\chi'-h)^2+(SPA p w\chi^2)' .
$$
Here $(SPA p)'=SP f$ was used. Consequently this subspace is nonnegative, and the index is at most $n$. The pure gauge directions $(w\chi,\chi')$ are in the radical of the form: polarization and one integration by parts give zero pairing against arbitrary $(v,h)$. Passing to the quotient by compact gauge directions preserves the index.

\newpage

# 12. A negative test near each node

Fix a node $x_i$ with slope $p_i\ne0$ and choose a compactly supported $v$ equal to one on a neighborhood of it. Work with disjoint neighborhoods for distinct nodes. For any smooth nonnegative nonzero bump $\psi$ supported in $(-1,1)$ put
$$
 h_\delta(x)=-\frac{\eta}{p_i\delta^2}
                 \psi\left(\frac{x-x_i}{\delta}\right),\qquad \eta>0 .
$$
Outside the support of this connection variation all terms contribute $O(1)$ for fixed $v$. On its support $v'=0$, $w(x_i+\delta s)=p_i\delta s+O(\delta^2)$ and $p(x_i+\delta s)=p_i+O(\delta)$ uniformly. Substitution into (10) gives
$$
 Q_{\rm ph}[v,h_\delta]=
 \frac{(SPA)(x_i)}{\delta}
 \left(\eta^2\int s^2\psi(s)^2\,ds-2\eta\int\psi(s)\,ds\right)+O(1).
$$
First choose $\eta>0$ small enough to make the bracket negative and then $\delta$ small. Each pair is a fixed smooth test when differentiating in $t$, so no uniform-in-$\delta$ perturbation radius is required. Taking $v$ and $h_\delta$ together supported in the chosen interval for each node gives disjoint negative tests. Their span is negative definite, proving index $n$.

## Relation to ordinary EYM

For ordinary Einstein–Yang–Mills, Volkov et al. [5] proved the exact count of odd-parity sphaleron instabilities using a dynamical spectral argument. Our statement is about the static constrained form for a logarithmic model. The comparison is instructive: dividing by $w$ only **after imposing zeros** introduces no spurious singular gauge transformations. The explicit negative tests do the opposite, staying smooth while exploiting the vanishing coefficient of $h^2$ near a node.

The symmetry in $t$ of an imaginary variation also implies no mixed second variations with a real-amplitude change, since complex conjugation accompanied by $\alpha\mapsto-\alpha$ preserves the invariant. Hence the indices of the two restricted static forms add when both are allowed. This does not add a second direction to the magnetic-only question.

\newpage

# 13. Independent computational checks

**Algebra.** The symbolic script differentiates the logarithm and its argument. The reciprocal of the unperturbed log argument is represented by a single symbol after the first derivatives, so that the second variation can also be checked by expanding the logarithm of the ratio. The script checks the radial leading coefficient and rejects sign flips and missing terms. A second script verifies the rational solution and the Darboux estimate in Section 6. No computed approximation to a zero of (6) is used in any proof.

**Exploratory continuation.** The numerical script actually uses two-point collocation on $[h,1-h]$, with $h=10^{-3},10^{-4}$, $b=1$ and $\lambda=\epsilon^2$. It continues in $\epsilon$ from 0.001 to 1. At the left boundary it uses $w-hp=1$ and $\log S=0$; at the right it extrapolates $w_h\simeq w+hp$ and uses $M+hg=1$ and $(1+g)p+f(w_h)=0$ as in Section 8. These are approximate boundary conditions. We monitor monotonicity, the node and sampled inequalities (2) at selected parameter values.

**Form sign.** On both cutoffs and at $\epsilon=0.001,0.1,0.5,1$, linear finite elements with zero boundary values on the truncated interval and 256, 1024 and 4096 cells each give one negative and a positive second matrix eigenvalue. Coefficients in (5) before integrating the mixed term are evaluated at cell midpoints. The common positive rescaling by inverse cell width preserves signs; the values are not physical frequencies. In particular the boundary cutoff affects the numbers noticeably.

**Independent mass test.** Set $v=(x-h)(1-h-x)$ on that interval. Integrate (4) numerically. Then hold the right mass datum fixed, vary $w$ by $tv$, and integrate just the nonlinear mass constraint back to $h$. Compare against the centered mass difference
$$
 \frac{M_t(h)-2M_0(h)+M_{-t}(h)}{4\epsilon t^2}
$$
with Richardson extrapolation at $t=0.02$ and $0.01$. For $\epsilon=0.1,0.5,1$ and the two cutoffs, the absolute differences were below $2\cdot10^{-10}$ in our run. This checks the elimination of the metric perturbation on these approximate backgrounds. It supplies neither a validated branch nor an exact eigenvalue enclosure.

\newpage

# 14. Origins and scope

[1] C. R. Muniz, [Colored black holes in logarithmic nonlinear Yang–Mills theory](https://doi.org/10.1140/epjc/s10052-026-16495-1), Eur. Phys. J. C **86**, 1229 (2026); [preprint](https://arxiv.org/pdf/2608.07150v1). We use the static normalization of the preprint and the one-node setting. The original construction and convergence study there motivate our two-ended argument, not an assumption of uniqueness.

[2] M. C. Araújo et al., [Optical, orbital, spectral, and thermodynamic properties of colored black holes in logarithmic nonlinear Yang–Mills theory](https://arxiv.org/pdf/2612.36016v1), December 2026. See the introduction, Section II and (45)–(47). They explicitly distinguish test-field and thermodynamic conclusions from dynamical stability. The present **fixed-area magnetic mass index** is a separate, newly formulated question. We do not attribute this specific conjecture to them.

[3] M. S. Volkov and D. V. Gal'tsov, [Gravitating non-Abelian solitons and black holes with Yang–Mills fields](https://arxiv.org/pdf/hep-th/9810070v2), especially Sections 2, 4 and 5. Equations (4.7)–(4.8) give the limiting solution; (5.3)–(5.7) give the ordinary even equations and mass comparison. The discussion after (5.7) concerns numerical mode counts and horizon issues.

[4] H. Boutaleb-Joutei, A. Chakrabarti and A. Comtet, [Gauge field configurations in curved spacetimes. I](https://doi.org/10.1103/PhysRevD.20.1884), Phys. Rev. D **20**, 1884 (1979). Attribution of the rational solution follows [3, Ref. 48]. The formula is checked directly here.

[5] M. S. Volkov, O. Brodbeck, G. Lavrelashvili and N. Straumann, [The number of sphaleron instabilities of the Bartnik–McKinnon solitons and non-Abelian black holes](https://arxiv.org/pdf/hep-th/9502045v2), 1995. Their count concerns the ordinary theory and the odd sector.

**Scope of the question.** A proof for the limiting profile alone, a thermal turning point, or a negative test in (10) does not decide the index of (4) on all admissible one-node backgrounds. No temperature or shadow data are required for the proposed test.
