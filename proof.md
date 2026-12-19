# How small must an active gas perturbation be?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Supporting results for review, 19 December 2026 UTC.

## 1. A gas that slows down in crowds

Consider the angular-diffusion-only model in Coti Zelati, Ertzbischoff and Gérard-Varet [1, Eq. (1.1)]. Normalize all torus measures to mass one, with period $2\pi$, and use the corresponding angular number density $F$ (their density multiplied by $2\pi$). Write
$$
 e(\theta)=(\cos\theta,\sin\theta),\qquad
 P F(x)=\int_{\mathbb T} F(x,\theta)\,\frac{d\theta}{2\pi}.
$$
At the affine speed $1-PF$, on $\mathbb T^2_x\times\mathbb T_\theta$, study
$$
 \partial_t F+\nabla_x\cdot\big(e(1-PF)F\big)=\nu\partial_\theta^2 F.
 \tag{1}
$$
There is no spatial diffusion. The gas has a positive slope of density times speed at $\phi=1/3$, the uniform state used here.

Let $g=F-\phi$. Use real smooth initial data with
$$
 \int_{\mathbb T^2}g(0,x,\theta)\,\frac{dx}{(2\pi)^2}=0
                 \quad\text{for every }\theta.
$$
This removes an independently evolving angular heat mode. The constraint persists exactly by (1). Set
$$
 \delta=\|g(0)\|_{H^8(\mathbb T^2\times\mathbb T)},\qquad
 X_j(t)=\|g(t)\|_{H_x^j L_\theta^2},\qquad
 Y_j(t)=\|P g(t)\|_{H_x^j}.
$$
All integer norms can be defined by the sum of squared $L^2$ norms of derivatives up to the given order, then taking a square root. We measure spatial equilibration, not decay of a full angular Sobolev norm.

\newpage

# 2. The threshold question and results

**Open problem.** Are there positive $\nu_0,\epsilon,c,C$ such that whenever $0<\nu\le\nu_0$ and $\delta\le\epsilon$, (1) has a unique global smooth positive solution with $P F<1/2$ and
$$
                       X_6(t)\le C e^{-c\sqrt{\nu}\,t}\delta
                       \qquad (t\ge0)? \tag{2}
$$
Here smooth means smooth on every finite closed time interval, with the given data and torus periodicity. Uniformity of the size $\epsilon$ as $\nu\to0$ is essential; there is no assertion at $\nu=0$. The density cap in the question just keeps the gas on the increasing part of the flux curve. It follows from (2) and spatial embedding after reducing $\epsilon$.

**Our partial result for review.** There are constants independent of $\nu$ for which all the conclusions hold under
$$
                        \delta\le c_0\nu^{1/4}.                 \tag{3}
$$
In this range we also obtain
$$
 \sup_{t\ge0}X_8(t)+
       \left(\int_0^\infty Y_8(t)^2\,dt\right)^{1/2}\le C\delta .
$$

We first improve the linear rate to the scale suggested in [1, Remark 1.5(3)] without a frequency or diffusion loss in the prefactor. For a spatial mode $k\ne0$ it is of order $\sqrt{\nu |k|}$. An integrated density estimate uses the boundary of a half-line Fourier chain. For the nonlinear problem we pair this estimate with a positive energy for the differentiated flux. This removes the apparent loss of one spatial derivative mentioned in [1, Remark 1.5(5)].

The place where the smallness condition still depends on $\nu$ will be explicit: an $L^2$ estimate in time is used over a time scale of order $\nu^{-1/2}$. This gives a sufficient size, not evidence that (3) is necessary.

\newpage

# 3. Angular chains at one spatial frequency

Consider the linear forced equation
$$
 \partial_t g+v_0 e\cdot\nabla_x(I-\beta P)g
          =\nu g_{\theta\theta}+R,\qquad v_0>0,\quad 0<\beta<1 .\tag{4}
$$
For (1), $v_0=1-\phi=2/3$ and $\beta=\phi/v_0=1/2$. We use general fixed $\beta$ for the homogeneous linear rate. Isolate a nonzero spatial wavevector $k$ and rotate $\theta$ to make $k\cdot e=|k|\cos\theta$. Set $K=v_0|k|$, $S=(I-\beta P)^{1/2}$. The variable $h=Sg_k$ satisfies
$$
 h_t=-iK S\cos\theta\, S h+\nu h_{\theta\theta}+S R_k .
$$
The multiplier between the two copies of $S$ is multiplication by $\cos\theta$. The imaginary term is skew-adjoint, and $S$ commutes with the diffusion.

On the odd basis $\sqrt2\sin(j\theta)$, $j\ge1$, this is the Jacobi chain $J$ with off-diagonal entries $1/2$, with diffusion diagonal $-\nu j^2$. On the even basis $1,\sqrt2\cos\theta,\sqrt2\cos(2\theta),\ldots$, numbered from zero, it is $J_a$: the first link is $a=\sqrt{(1-\beta)/2}$ and all later links are $1/2$, with diffusion diagonal $-\nu n^2$, $n\ge0$. In particular at the chosen density $J_a$ is already the constant chain.

For general $\beta$, index a copy of $J$ from zero and let $U$ be the unilateral shift $Ue_n=e_{n+1}$, where $e_n$ denotes a coordinate vector. Set
$$
 V=I+(1-4a^2)(U^*)^2+(2a-1)e_0 e_0^* .
$$
Checking the columns $0,1,2$ and then the constant recurrence gives $VJ_a=JV$. This is a bounded similarity: the tail on coordinates $n\ge1$ has a geometric-series inverse since $|1-4a^2|<1$, and the first pivot is $2a>0$. The same inverse preserves each polynomially weighted space with weights $(1+n)^j$, $j\ge0$, by the backward-shift formula.

\newpage

# 4. A scalar resolvent estimate

Here is an elementary version of the scale used for the free problem in [1, Lemma 6.1]. For small $\eta>0$ on the circle, uniformly for real $b$, we have
$$
             \|-\eta u''+i(\cos\theta-b)u\|_2
                             \ge c\sqrt\eta\|u\|_2 .             \tag{5}
$$
This holds also on the odd space. Normalize $\|u\|_2=1$, write $F$ for the left side and set $d=\eta^{1/4}$. Taking the real part against $u$ gives $\eta\|u'\|_2^2\le F$.

For $|b|\le1$ mark both roots of $\cos\theta=b$, allowing coincidence. Outside their $d$ neighborhoods,
$$
                       |\cos\theta-b|\ge c d^2
$$
by the two half-angle sine factors of the cosine difference. For $|b|>1$ mark the near extremum and compare with the endpoint value instead. Choose a real Lipschitz multiplier bounded by one, equal to the sign of $\cos\theta-b$ outside the neighborhoods, of the same weak sign inside and derivative bounded by $C/d$. For instance multiply the sign by the distance to the marked set divided by $d$, clipped at one.

Taking the imaginary part against that multiplier times $u$ and integrating by parts bounds the mass outside by $C(F+\eta\|u'\|_2/d)/d^2$. Inside, the mass is at most $Cd(1+\|u'\|_2)$ by the one-dimensional Sobolev inequality. If $F\le\varepsilon d^2$, their sum is at most $C(d+\sqrt\varepsilon+\varepsilon)$, a contradiction for small $\varepsilon,d$.

For the free equation $u_t=\nu u''-iK\cos\theta\,u$ set $D=\sqrt{\nu K}$. By (5) with $\eta=\nu/K$ and temporal Plancherel, for a compact time cutoff $\chi$ vanishing at zero,
$$
                D^2\int\|\chi u\|_2^2\,dt
                           \le C\int|\chi'|^2\|u\|_2^2\,dt .
$$
Apply first to smooth data extended after cutoff by zero and then by density.

\newpage

# 5. The homogeneous linear rate

Take a cutoff on $[0,T]$ equal to one on the middle half with slopes $O(1/T)$. Contraction in the free equation and §4 give
$$
                     \|u(T)\|_2\le C(DT)^{-1}\|u(0)\|_2.
$$
In particular the odd chain with angular indices starting at one has a fixed contraction factor at $T=A/D$ for sufficiently large constant $A$.

For the even chain put $n=\operatorname{diag}(0,1,\ldots)$. The transformed vector $Vh$ has that free generator $-iKJ-\nu(n+1)^2$, after relabeling the sine indices, plus the forcing
$$
                       \nu\big((n+1)^2V-Vn^2\big)h.
$$
The operator in parentheses has norm on a vector bounded by $C_\beta(\|nh\|+\|h\|)$, by the two-step shift formula. For the unforced $h$,
$$
          \|h(t)\|^2+2\nu\int_0^t\|nh\|^2=\|h(0)\|^2 .
$$
Hence the contribution of the forcing to $Vh(T)$ is at most $C_\beta(\sqrt{\nu T}+\nu T)\|h(0)\|$. Choose $A$ first, so after applying $V^{-1}$ the free term is at most a quarter of $\|h(0)\|$. Then take $\nu/K$ small so the forcing contributes at most another quarter. Iterating slabs using contraction within each slab, and undoing $S$, proves
$$
             \|g_k(t)\|_2\le C_\beta e^{-c_\beta\sqrt{\nu K}t}
                                  \|g_k(0)\|_2 .                 \tag{6}
$$

This scale cannot be increased by an unbounded factor with bounded prefactor in this norm. Take a normalized smooth odd bump of width $d=(\nu/K)^{1/4}$ centered at zero, obtained by dilation of a fixed odd test function. The generator plus $iK$ on it has norm $O(\nu/d^2+Kd^2)=O(D)$. The odd solution thus stays within $CtD$ of the pure phase evolution by contraction and Duhamel. This concerns the full mode norm, not a lower bound for its density.

\newpage

# 6. Time-integrated density without derivative loss

From now on $\beta=1/2$. Use $R=e\cdot\nabla_x(g P g)$ in (4). Let $Q_j=\|g P g\|_{H_x^j L_\theta^2}$ and $A_j=\|g_\theta\|_{H_x^j L_\theta^2}$. We claim that for any smooth solution with the mean constraint of §1, nondecreasing $C^1$ weight $w(t)\ge1$ with $w(0)=1$, integer $j\ge0$ and finite interval $[0,T]$,
$$
 \int_0^T wY_j^2\le C\left(X_j(0)^2+w(T)X_j(T)^2+
       \int_0^T\left[w' X_j^2+w\nu A_j^2+wX_j Q_j\right]\right).
 \tag{7}
$$
On the even chain define the bounded self-adjoint operator $M=i(U-U^*)$. Since $J=(U+U^*)/2$ and $I-UU^*=e_0 e_0^*$,
$$
                        i[J,M]=-e_0e_0^* .
$$
Thus differentiating $h^*Mh$ gives the term $-K|h_0|^2$, where $h_0=(Pg)_k/\sqrt2$. The forcing term has modulus at most $C |k|\|g_k\|_2\|(g P g)_k\|_2$. The diffusion term is bounded by $C\nu(\|nh\|^2+|h_0||h_1|)$: for all links above the first use $n+1\le2n$. The exceptional term is at most $K|h_0|^2/2+C\nu^2 |h_1|^2/K$. Absorb the first part and use $\nu\le K$ for the rest.

Integrate with weight $w$, divide by $K$ and sum with the spatial Sobolev weights. Cauchy–Schwarz, $|k|\ge1$ and the absence of $k=0$ give (7). Truncate smooth vectors to justify the commutator if desired: the opposite-end term on a finite chain tends to zero.

\newpage

# 7. The differentiated flux and its energy

Write $\rho=P F$, $a=1-\rho$ (from now on $a$ denotes speed), $J_H=P(e H)$. Use spatial multi-indices $1\le|\gamma|\le8$ and define
$$
 Z=\partial_x^\gamma F,\qquad r=P Z,\qquad
 E_\gamma=\frac12\int\frac{Z^2}{F}-\frac12\int\frac{r^2}{a}.
$$
Integrals include the variables present in the integrand, with normalized measures. Assume for now $|F-\phi|\le1/12$. The energy is uniformly equivalent to $\|Z\|_2^2$: use $r^2\le\rho P(Z^2/F)$ and $\rho/a\le5/7$. Then $E=\sum_\gamma E_\gamma$ controls $X_8^2$ in both directions by the spatial mean constraint.

We have
$$
 \begin{aligned}
 Z_t+\nabla_x\cdot(e(a Z-F r))&=\nu Z_{\theta\theta}+R_\gamma,\\
 r_t+\nabla_x\cdot(a J_Z-r J_F)&=P R_\gamma,\qquad
 a_t=\nabla_x\cdot(a J_F),\\
 R_\gamma&=e\cdot\nabla_x\sum_{0<\xi<\gamma}
          \binom{\gamma}{\xi}\partial^\xi_x g\,\partial_x^{\gamma-\xi}P g .
 \end{aligned}
$$
The sum runs over proper nonempty subindices. The products involve at most eight derivatives on one factor and at most four on the other. Thus
$$
              \|R_\gamma\|_2\le C(X_8Y_6+X_6Y_8).
$$
Use two spatial derivatives for embedding on the lower factor, with values in $L_\theta^2$ on the angular side. Also
$$
              Q_j\le C(X_jY_6+X_6 Y_j)\qquad(6\le j\le8).
$$
Here the scalar density factor is independent of angle. This fact will be used throughout; no $L^\infty_\theta$ estimate on the highest spatial derivatives is implicit in these product estimates.

\newpage

# 8. Top-order cancellation

Set $W=Z/F$, $l=r/a$. Differentiating the first integral of $E_\gamma$, with the factor $1/2$, gives
$$
 -\nu\int F|\partial_\theta W|^2+
     \int J_Z\cdot\nabla_x r+\int W r e\cdot\nabla_x F
       +\int W R_\gamma .
$$
Indeed $Z$ and $F$ share the same conservative advection by $ae$, which cancels in the quotient energy. Diffusion gives the square by integration by parts. The two coupling terms come from $W e\cdot\nabla_x(F r)$.

For the subtracted density term, including its negative sign, the derivative is
$$
 -\int\nabla_x l\cdot(a J_Z-r J_F)
       +\frac12\int l^2\nabla_x\cdot(a J_F)-\int l P R_\gamma.
$$
The terms in $J_F$ cancel because $r=a l$. Since $a\nabla_x l=\nabla_x r-l\nabla_x a$, the highest derivatives of $r$ cancel too. Therefore
$$
 E_\gamma'+\nu\int F|\partial_\theta W|^2
  =\int l J_Z\cdot\nabla_x a+\int W r e\cdot\nabla_x F+
         \int(W-l)R_\gamma.                                    \tag{8}
$$
The middle term on the right is bounded by $C X_8 Y_8 X_6$: at each $x$, apply angular Cauchy–Schwarz to $W$ and $\nabla_x F$, then use the spatial supremum of the latter's angular norm. Consequently, with $B^2=\sum_\gamma\int F|\partial_\theta W|^2$,
$$
                  E'+\nu B^2\le C(X_8^2Y_6+X_8Y_8 X_6).           \tag{9}
$$
In particular the potentially large angular derivative of $F$ does not occur as a coefficient in (9). To use (7) we must still convert the dissipative term into control of the unweighted $A_8$.

\newpage

# 9. Quantities in the continuity argument

Take $0<\nu\le\nu_0\le1$ sufficiently small for §5 and set $\lambda=c\sqrt\nu$, where $c>0$ is fixed so the uniform linear decay on nonzero modes is at least $2\lambda$ in (6). On a finite interval $[0,T]$ suppose
$$
 \sup X_8,\qquad \sup e^{\lambda t}X_6,\qquad
 \|Y_8\|_{L^2_t},\qquad \|e^{\lambda t/2}Y_6\|_{L^2_t}
                     \quad\text{are each at most }R,
$$
and $|F-\phi|\le1/12$. Here $R$ now denotes a scalar bootstrap bound, not the source in (4). Write $\tau_R=R\nu^{-1/4}$. Assume $\delta\le R$, $\tau_R\le1$. Constants in the estimates are uniform in $T,\nu$.

Cauchy–Schwarz gives $\int_0^T Y_6\le C\tau_R$, and $\|X_6\|_{L^2_t}\le C\tau_R$. Interpolation yields
$$
                  X_7\le C R e^{-\lambda t/2}.
$$
By (9),
$$
        \sup X_8^2+\nu\int_0^T B^2
                     \le C(\delta^2+R^2\tau_R).                \tag{10}
$$
The pointwise assumption itself improves for small $\tau_R$: in nonconservative form
$$
 F_t+a e\cdot\nabla_x F=\nu F_{\theta\theta}+F e\cdot\nabla_x\rho .
$$
Compare with spatially and angularly constant barriers using $|\nabla_x\rho|\le C Y_6$ and $|g(0)|\le C\delta$. The maximum principle yields
$$
                      \|F-\phi\|_\infty\le C(\delta+\tau_R).
$$
The zero spatial average of $g$ for each angle is crucial in passing from the differentiated energy to $X_8$; no spatial derivative of the uniform angular mode is available.

\newpage

# 10. Recovering the unweighted angular gradient

Two low-order bounds suffice:
$$
                \nu\int_0^T A_2^2\le C R^2,\qquad
                \sup A_2\le C R/\sqrt\nu .                      \tag{11}
$$
For the integral use (4) in the $S$ energy after spatial derivatives through order two. Skew symmetry, $S$ equal to the identity on angular derivatives and the forcing estimate give a bound by
$$
 C\delta^2+C\int_0^T X_2 Q_3
     \le C\delta^2+C\int_0^T X_6^2Y_6 \le C R^2.
$$
For the supremum, write $F_t-\nu F_{\theta\theta}=-e\cdot\nabla_x(a F)$. Duhamel for the angular heat semigroup, differentiating its kernel once, gives
$$
 A_2(t)\le C\delta+C R\int_0^t
             [\nu(t-s)]^{-1/2}e^{-\lambda s}\,ds .
$$
This bound alone is too expensive. Instead differentiate (1) in angle and use $U=F_\theta$:
$$
 U_t+e\cdot\nabla_x(a U)=\nu U_{\theta\theta}
                                      -e'\cdot\nabla_x(a F).
$$
There is no angle derivative of $a$. Taking the $H_x^2L_\theta^2$ energy, the transport and its commutators cost $C Y_6 A_2^2$ since derivatives of $a$ of orders one through three are bounded by $C Y_6$. The forcing has norm at most $C X_6$. Thus $A_2'\le C Y_6 A_2+C X_6$ in the norm inequality sense. Gronwall, $\int Y_6\le C\tau_R$ and $\int X_6\le R/\lambda$ prove (11).

In particular, for $A=\sup_x\|F_\theta(x,\cdot)\|_2$ (at each time), spatial embedding gives
$$
                 \nu\int_0^T(A^2+A^4)\le C(R^2+R^4/\nu).
$$

\newpage

# 11. The top-order observation estimate

Use $Z_\theta=F W_\theta+W F_\theta$ in §8. For the second product, at each time,
$$
 \int |W F_\theta|^2
   \le A^2\int_{\mathbb T^2}\|W(x,\cdot)\|_\infty^2
   \le C A^2(X_8^2+X_8 B).
$$
This is the one-dimensional angular inequality from §4 applied at each $x$, followed by Cauchy–Schwarz in $x$. The spatial mean of $g_\theta$ vanishes. Young's inequality and (10)–(11) therefore yield
$$
 \begin{aligned}
 A_8^2 &\le C B^2+C(A^2+A^4)X_8^2,\\
 \nu\int_0^T A_8^2
   &\le C(\delta^2+R^2\tau_R)+C R^2(R^2+R^4/\nu)
     \le C(\delta^2+R^2\tau_R).
 \end{aligned}                                                   \tag{12}
$$
Here $R^4/\nu=\tau_R^4$, and $R\le\tau_R\le1$. No supremum in angle was taken for the full eighth derivative without paying for its angular derivative.

Apply (7) at order eight with $w=1$. Its endpoint terms are controlled by (10), the diffusion term by (12), and
$$
      \int_0^T X_8 Q_8
             \le C\int_0^T (X_8^2Y_6+X_8 X_6Y_8)
             \le C R^2 \tau_R .
$$
Thus
$$
                   \int_0^T Y_8^2\le C(\delta^2+R^2\tau_R).       \tag{13}
$$
The multiplier in §6 is applied to the angular average mode of each spatial frequency via the full even chain. An unweighted estimate on the forcing itself at order eight would require a ninth spatial derivative. The factor $K$ on the observed component cancels precisely the one derivative in the flux.

\newpage

# 12. Exponential decay two spatial derivatives lower

Let $W_6=\sup_{[0,T]}e^{\lambda t}X_6(t)$. Use (6), summed in the spatial Sobolev norm, with Duhamel for (4):
$$
 e^{\lambda t}X_6(t)\le C\delta+
        C\int_0^t e^{-\lambda(t-s)}e^{\lambda s} Q_7(s)\,ds .
$$
In the bootstrap range,
$$
            e^{\lambda s} Q_7(s)
                    \le C R\big(e^{\lambda s/2} Y_6(s)+Y_8(s)\big).
$$
Cauchy–Schwarz and the $L^2$ norm of the time kernel give
$$
                        W_6\le C(\delta+R\tau_R).               \tag{14}
$$

To improve the remaining weighted density estimate, first take the order-six linear $S$ energy with weight $w=e^{\lambda t}$. As in §10,
$$
 \nu\int_0^T w A_6^2
       \le C\left(\delta^2+\int_0^T w' X_6^2
                             +\int_0^T w X_6 Q_7\right).
$$
The middle integral is at most $W_6^2$; the last is at most
$$
    C R\int_0^T (X_7Y_6+X_6Y_8)\le C R^2\tau_R
$$
because $\|X_7\|_{L_t^2}+\|X_6\|_{L_t^2}\le C\tau_R$. Now use (7) with the same weight and order. Since $Q_6\le Q_7$ and $w(T)X_6(T)^2\le W_6^2$, we get
$$
                    \int_0^T e^{\lambda t}Y_6^2
                          \le C(\delta^2+R^2\tau_R).           \tag{15}
$$
This completes the estimates for exactly the four quantities assumed in §9, with constants independent of the interval length.

\newpage

# 13. Local solutions and continuation

We include details because treating the full quasilinear flux as a forcing in the top Sobolev norm would not justify continuation. First consider smooth solutions with $F$ in a closed positive interval and $\rho\le1/2-\epsilon_1$ for some $\epsilon_1>0$.

For any integer $m\ge8$, spatial derivatives of orders one to $m$ have the energy (8). In the bounds at this stage constants may depend on $m$, on the positive margins and on a bound for $\|F\|_{W^{1,\infty}_{x,\theta}}$. In particular the commutator terms are bounded in $L^2$ by $C_m\|g\|_{H^m_{x,\theta}}$. Indeed they are products of derivatives of first derivatives of $g,Pg$ with at most $m-1$ additional derivatives in total. Use the Sobolev product inequality
$$
 \|D^\alpha u\,D^\sigma v\|_2
 \le C_l(\|u\|_\infty\|v\|_{H^l}+\|v\|_\infty\|u\|_{H^l}),
 \qquad |\alpha|+|\sigma|\le l ,
$$
which follows from the integer Gagliardo–Nirenberg inequalities and Hölder. Regard $Pg$ as constant in the angular variable.

For derivatives $Z=\partial_x^\gamma\partial_\theta^j F$ with $j\ge1$ and $|\gamma|+j\le m$, use ordinary $L^2$ energies. The leading spatial transport is $a e\cdot\nabla_x Z$. Derivatives on the smooth $e$ lower the remaining order by at least one. No angular derivative falls on $\rho$. Thus even when all spatial derivatives hit $\nabla_x\rho$, at most $m$ spatial derivatives occur. More explicitly, commute the derivatives through $a e\cdot\nabla_x F$ by the same product inequality. In $F e\cdot\nabla_x\rho$, if an angular derivative hits $e$ the remaining total order including the gradient is at most $m$; otherwise at least one derivative hits $F$ and one hits $\rho$. The same bounds apply. Derivatives of $e$ multiplying only constants cause no forcing since each transport term contains a spatial derivative.

Add the spatial and mixed energies. By spatial mean zero of $g$, the result is equivalent to $\|g\|_{H^m}^2$, with derivative bounded above by a constant times itself. Angular diffusion has the favorable sign for every term.

\newpage

# 14. Removing auxiliary viscosity

For a construction, add $\kappa\Delta_x F$, $0<\kappa\le1$, to (1). For fixed positive $\kappa,\nu$, local existence and continuation at bounded $H^8$ norm follow from the heat integral equation. Indeed the quadratic flux is locally Lipschitz in $H^8$, and one spatial derivative of the heat semigroup costs $C(\kappa t)^{-1/2}$, integrable at zero. Smoothing or the same argument at higher order gives smooth solutions for smooth data. The spatial average condition persists.

In the spatial energy for each derivative, auxiliary diffusion adds
$$
             -\kappa\int F|\nabla_x(Z/F)|^2+
              \kappa\int a|\nabla_x(r/a)|^2.
$$
Expanding shows the leading quadratic form is
$$
             -\kappa\left(\int\frac{|\nabla_x Z|^2}{F}
                       -\int\frac{|\nabla_x r|^2}{a}\right),
$$
negative coercive by the same margins as for the energy. Terms with derivatives of weights are absorbed by half this coercivity plus $C\kappa\|Z\|_2^2$ when the first derivatives of $F$ are bounded. For mixed derivatives the additional term is nonpositive.

At $m=8$, embedding and the inequalities in §13 thus give a common positive lifespan with uniform $H^8$ bound for data in a sufficiently small $H^8$ ball about $\phi$: on a fixed larger small ball the margins and constants are uniform, and Gronwall prevents exit for a short time. More generally, at any smooth initial state with strict margins one first bounds $H^8$ on a short interval within relaxed margins, using Gronwall up to exit. The equation bounds $F_t$ there in $H^6$, so embedding and a short enough time preserve the relaxed margins. The time depends only on the initial $H^8$ bound, margins and an upper bound for diffusivities.

Higher energies then give bounds at every fixed order on this lifespan. The equation bounds time derivatives with a loss of at most two orders each. Compactness on the torus and diagonal extraction give a smooth limit solving (1) as $\kappa\to0$, including the initial data. In particular continuation requires only bounds on the finite-interval first derivatives and the positive margins, by §13.

\newpage

# 15. Uniqueness and closing the estimates

For two smooth solutions $F_1,F_2$ in the positive range $\rho_i<1/2$, let $F=(F_1+F_2)/2$ and $Z=F_1-F_2$. The flux difference is exactly $e(aZ-FP Z)$ at this midpoint, where $a=1-PF$. The spatial energy formula of §8 applies to the difference with $R_\gamma=0$ except that the midpoint equation contains an extra smooth source (the quadratic flux correction). In differentiating the energy this source and its angular average multiply $W^2$ and $l^2$ only. On every finite interval they cost at most a bounded multiple of the energy, as do the two remaining terms of (8). Gronwall gives uniqueness. Equivalently this argument gives local uniqueness in the positive range and applies successively by continuity.

Set $R=M\delta$ with $M$ sufficiently large, excluding the trivial zero perturbation. By (10), (13)–(15), the squares of the four quantities in §9 are at most $C(\delta^2+R^2\tau_R)$. First choose $M$ so $C/M^2$ is small, then choose $c_0$ in (3) so $\tau_R\le Mc_0$ makes each bound less than $R^2/4$. By further reducing $c_0$ the pointwise bound of §9 improves to $|F-\phi|<1/24$. All the assumed estimates are strict at zero. By continuity these improvements hold up to any finite time of smooth existence.

Finally there can be no finite end of that existence. The bounds on $X_8$ control the first two spatial derivatives of $\rho$ in supremum. Differentiate the nonconservative equation in §9 once in each spatial direction separately. Each derivative solves a scalar transport-diffusion equation with source bounded by
$$
 C\left(\|\nabla_x\rho\|_\infty\|\nabla_x F\|_\infty+
                    \|F\|_\infty\|\nabla_x^2\rho\|_\infty\right).
$$
The maximum principle gives finite bounds on $\nabla_x F$ on finite intervals. The angular derivative equation of §10 then does the same for $F_\theta$. The continuation criterion in §§13–14 applies. This proves the partial result, including (2) in the range (3).

\newpage

# 16. Numerical diagnostics and limitations

![](mixing.png){width=100%}

A separate periodic angular collocation test sets $K=1$ in (4) and uses the original variable $g_k$, without the chain transformation. Left: minus the largest real part of a matrix eigenvalue divided by $\sqrt\nu$. Right: the largest singular value of the evolution matrix at time $1/\sqrt\nu$. Lines join data at four diffusivities. Operator norms above one are compatible with the estimate: it is the equivalent $S$ norm that contracts. These tests do not establish an asymptotic spectral constant.

The script **audit.py** also differentiates a nonconstant test density with periodic spatial and angular Fourier differentiation. It computes the instantaneous derivative of the third-spatial-derivative energy from the full nonlinear flux and compares with the right side of (8) less dissipation, on three grids. All three non-dissipative terms are nonzero. The residual is below $10^{-14}$ in the saved run. This is a sign and normalization test, not a simulation of the long-time nonlinear dynamics.

The symbolic checks in **verify.py** test finite sections of the similarity, the diffusion correction, both ends of the commutator, and the weighted flux Jacobian for unequal quadrature weights. They also detect the wrong first pivot, deletion of the far boundary term and reversal of the sign in the energy. The proof for infinitely many modes and the full nonlinear equation is analytic.

**What is missing.** The observation estimate controls a square integral of the density in time. Converting it to a time integral by Cauchy–Schwarz and applying the linear decay kernel costs $\nu^{-1/4}$. Nothing here proves that nonlinear interactions must realize this loss. Conversely a bound in a norm with a constant deteriorating as $\nu\downarrow0$ would not prove (2).

\newpage

# 17. Sources and scope

[1] M. Coti Zelati, L. Ertzbischoff and D. Gérard-Varet, [Stability analysis for active Brownian particle models](https://arxiv.org/abs/2512.17649v1), 19 December 2025. See Eq. (1.1), Theorem 1.4, Remark 1.5(3) and (5), Eqs. (2.3)–(2.4), footnote 2 and Lemma 6.1. In our notation $\beta=2\pi\zeta$ in the linearized mode. The authors suggest the enhanced linear scale and identify a nonlinear stability threshold as an important goal. Our question asks for a specific **uniform** ball, with the given norm loss, removal of the mean mode, fixed affine law and fixed density. We found no assertion of that precise uniform estimate there.

[2] M. Bruna, M. Burger, A. Esposito and S. Schulz, [Phase separation in systems of interacting active Brownian particles](https://arxiv.org/abs/2110.07054v4), Model 2; [Well-posedness of an integro-differential model for active Brownian particles](https://arxiv.org/abs/2111.13245v2), Eq. (1.2). The latter equation includes a **positive** translational diffusivity. See also M. Burger and S. M. Schulz, [arXiv:2309.17326v1](https://arxiv.org/abs/2309.17326v1), on a crowded system with size exclusion.

[3] M. Coti Zelati, H. Dietert and D. Gérard-Varet, [Orientation mixing in active suspensions](https://arxiv.org/abs/2207.08431v3) and [Nonlinear stability for active suspensions](https://arxiv.org/abs/2404.01906v3), especially Theorem 1 of the latter. See also D. Albritton and L. Ohm, [On the stabilizing effect of swimming in an active suspension](https://arxiv.org/abs/2205.04922v2). These concern kinetic models of rodlike swimmers with fluid interactions, distinct from the scalar local speed in (1).

We consider only this continuum equation near the specified dilute state. The estimates do not locate a phase boundary in a microscopic gas. The accompanying log records the search and checks. OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivations, code and writing. Original text and data: CC BY 4.0. Original code: Apache-2.0.
