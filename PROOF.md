# Critical stability of massless Brown–Ravenhall matter

## Theorem and strategy

Put $L=\pi/2$, $k=2/(L+1/L)$, $\alpha=1/137$ and $z=k/\alpha$. For every finite set of distinct nuclei of charges in $[0,z]$, the electrostatic quadratic form of the question is nonnegative on the antisymmetric positive free massless Dirac subspace. In particular equality in the charge constraint is allowed.

The proof localizes the *extension* of positive spinors. In the two coupled lowest angular channels the extension satisfies a first-order differential system. An integration by parts retains the exact critical constant, with a boundary cost controlled by only four angular moments per spin component. Fermi statistics bounds these moments and the exterior contribution.

Use Hermitian Dirac matrices $A_j$ satisfying $A_iA_j+A_jA_i=2\delta_{ij}I$, $D_0=-iA\cdot\nabla$ and $p=-i\nabla$. The Fourier transform is unitary with kernel $(2\pi)^{-3/2}e^{-ip\cdot x}$. The positive projection has multiplier $P(p)=(I+A\cdot p/|p|)/2$ of rank two.

## 1. Electrostatic reduction

For a fixed normalized state the energy is affine separately in each charge, so it suffices to consider vertices of the charge box. Discard zero charges. With no remaining nuclei the claim is immediate. For one nucleus the claim follows by dropping electron repulsion and applying the single-center inequality, also obtained below by sending the localization radius to infinity.

Suppose there are at least two nuclei $a_i$ of charge $z$. Write $r_i=|x-a_i|$, $r=\min r_i$, $R_i=\tfrac12\min_{j\ne i}|a_j-a_i|$, $b_i=4R_i/5$. Let $V$ be the complete Coulomb potential including nuclear repulsion, without its prefactor $\alpha$. We claim the pointwise lower bound

$$
 \alpha V\ge \sum_i \frac{\alpha z^2}{8 R_i} -\sum_e W(x_e),\qquad
 W(x)=
 \begin{cases}
 k/r_i+0.015/b_i & r_i<b_i,\\
 1.04/r & \text{elsewhere}.
 \end{cases}                                             \tag{1}
$$

Indeed $\phi=z\sum_i 1/r_i-z/r$ is the Coulomb potential of a positive measure $\mu$ on the Voronoi faces. In each cell $i$ it is smooth and harmonic even at $a_i$. On a face between $i,j$ the density of $\mu=-\Delta\phi/(4\pi)$ per unit area is $z|a_i-a_j|/(4\pi r^3)$, by taking the jump of the normal derivative. In fact the two gradients differ only in their contributions from the two exchanged nuclei, whose separation is normal to the common face. Integration by parts over the cells gives this formula with no edge contribution. These bounded face densities decay as $O(r^{-3})$ at infinity and have finite total mass. Their potential is continuous and tends to zero (split the integral at a fixed large distance from the evaluation point and use the bounded area of local face sections). It agrees with $\phi$ by harmonic uniqueness.

Write $D(\mu)=\tfrac12\int\phi\,d\mu$. By symmetry of the Coulomb kernel,

$$
 z^2\sum_{i<j}|a_i-a_j|^{-1}-D(\mu)=\frac z2\int r^{-1}\,d\mu.
$$

If $\ell_i(\omega)$ is the ray length inside cell $i$ from $a_i$ in direction $\omega$, assigning zero reciprocal length to escaping rays, then

$$
 \int r^{-1}d\mu=\frac z{4\pi}\sum_i\int_{S^2}\ell_i(\omega)^{-1}\,d\omega
 \ge \frac z4\sum_i R_i^{-1}.
$$

In fact the solid angle element from $a_i$ on a shared face is $|a_i-a_j|\,dS/(2r^3)$, and both cells contribute. The nearest neighbor with direction $n$ cuts off the ray at most at $R_i/(\omega\cdot n)$ if $\omega\cdot n>0$.

Replace each electron by uniform probability measure $\nu_e$ on a sphere centered at $x_e$ of radius $s_e$. Its self energy is $1/(2s_e)$ and mutual repulsions can only decrease, by Newton's theorem twice. Positivity of the Coulomb energy of $\mu-\sum_e\nu_e$ (equivalently its nonnegative field energy) bounds electron repulsion below by $\sum_e \int\phi\,d\nu_e-D(\mu)-\sum_e 1/(2s_e)$. For $r_i<b_i$ take $s_e=R_i/5=b_i/4$, so $\phi$ averages to its center value and $\alpha/(2s_e)<0.015/b_i$. Else take $s_e=r/16$. The nuclear potentials average to their center values while the subtracted $z/r$ averages to at most $16z/(15r)$. Since $16k/15+8\alpha<1.04$, (1) follows.

## 2. Extension and exterior estimate

It suffices initially to consider finite orthonormal families $\psi_j$ of smooth positive spinors with smooth compactly supported Fourier transforms away from zero, and occupation numbers $0\le n_j\le1$. Write

$$
 U(t,x)=(\sqrt{n_j}\,e^{-t|p|}\psi_j(x))_j,\qquad t\ge0.
$$

All squared norms include the sum over this family. Then

$$
 U_t=iA\cdot\nabla_x U,\qquad
 \int_{t>0}|\nabla_{t,x}U|^2\,dx\,dt=\sum_j n_j\langle\psi_j,|p|\psi_j\rangle .          \tag{2}
$$

Only the disjoint spatial balls of radii $b_i$ require the critical estimate. Elsewhere, at fixed $x$, $|\nabla_{t,x}U|^2\ge (4/3)|U_t|^2$ by (2) and $|A\cdot\nabla_xU|^2\le3\sum_j|\partial_j U|^2$. Bessel's inequality gives

$$
 |U(t,x)|^2\le (2\pi)^{-3}\int e^{-2t|p|}\operatorname{tr}P(p)\,dp=(2\pi)^{-2}t^{-3}.
$$

For $a=|U(0,x)|>0$, $c=1/(2\pi)$, set $h=(5c/(2a))^{2/3}$. The straight tangent from $(0,a)$ to $ct^{-3/2}$ at $h$, continued by that curve for $t\ge h$, minimizes the Dirichlet integral under this upper obstacle. Indeed expansion around this comparison function and integration by parts gives a nonnegative cross term since its second derivative is nonnegative and supported on the contact set. Apply this to $|U|$, whose derivative is bounded by $|U_t|$. The line contributes $(9/4)c^2h^{-4}$ and the tail contributes $(9/16)c^2h^{-4}$. Thus

$$
 \int_0^{+∞} |\nabla_{t,x}U|^2 dt\ge\frac43\frac{45}{16}c^2 h^{-4}
 = C a^{8/3},\qquad C=\frac{15}4 c^2(5c/2)^{-8/3}>1 .
$$

The inequality also holds at $a=0$. Minimizing $a^{8/3}-Wa^2$ gives $-27 W^4/256$. Outside the balls, integrate $r^{-4}$ over each Voronoi cell with the central ball removed and bound this by the integral over the entire exterior of its ball. The total cost is at most

$$
 \frac{27}{256}4\pi (1.04)^4 \sum_i b_i^{-1} <1.6\sum_i b_i^{-1}.                         \tag{3}
$$

## 3. Critical estimate on one ball

Translate a ball of radius $b$ and center $a$ to the origin and scale to unit radius. Under $U(t,x)\mapsto b^{3/2}U(bt,a+bx)$ both the positive spectral constraint and the orbital orthonormality persist and the bound below scales back with a factor $1/b$. We prove

$$
 \int_{|x|<1,\ t>0}|\nabla_{t,x}U|^2\,dxdt\ge
 \int_{|x|<1}(k/|x|+0.015)|U(0,x)|^2\,dx-7.                                      \tag{4}
$$

For this section write $r=|x|$, $\omega=x/r$. Project angularly onto

$$
 (4\pi)^{-1/2}(f(t,r)+i A\cdot\omega\,g(t,r)).
$$

The coefficients $f,g$ are the angular integrals of $U$ and $-i(A\cdot\omega)U$, respectively, each divided by $\sqrt{4\pi}$. The two embeddings are isometric since $(A\cdot\omega)^2=I$, and orthogonal since the average of $\omega$ vanishes. Their images have spherical harmonic degrees zero and one, respectively. The angular complement has zero mean. The energy and radial potential split orthogonally, since each space is invariant under the spherical Laplacian. On the complement, the angular gradient gives at least $2/r^2$ times the squared norm. Together with the time derivative this pays $\sqrt2/r$ on the bottom boundary by integrating the nonnegative square $|U_t+\sqrt{2}\,U/r|^2$ on that complement. This exceeds the required potential since $k+0.015<\sqrt{2}$.

The projected functions satisfy

$$
 f_t=-g_r-2g/r,\qquad g_t=f_r.                                                       \tag{5}
$$

Indeed $iA\cdot\nabla$ maps this sector to itself by the Clifford relations and preserves its orthogonal complement by testing against smooth compactly supported radial coefficients. Set $F=rf$, $G=rg$. The function $F$ is harmonic in $(t,r)$ by (5), since $f_{tt}=-f_{rr}-2f_r/r$. Substitution of (5) gives the radial energy identity

$$
 r^2(|f_t|^2+|f_r|^2+|g_t|^2+|g_r|^2)+2|g|^2
 =2|\nabla_{t,r}F|^2-2\partial_r\left(\frac{|F|^2+|G|^2}r\right).                    \tag{6}
$$

Restrict the original nonnegative integrand to the quarter disk $t^2+r^2<1$. Use $t=e^s\cos u$, $r=e^s\sin u$, $-∞<s<0$, $0<u<L$. Write $D=\partial_s$, $F_b=F(s,L)$, $G_b=G(s,L)$, and use $\|\cdot\|$ for the norm integrated in $u$. Unless marked otherwise, integrals in $s$ are from $-∞$ to zero. Formula (6) gives the lower bound

$$
 2\int(\|DF\|^2+\|F_u\|^2)ds -2(\|F(0,\cdot)\|^2+\|G(0,\cdot)\|^2).              \tag{7}
$$

The factor $e^{2s}$ of area cancels in the planar Dirichlet integral. The boundary term follows by integrating first in $r$ at fixed $t$ and using $dt=-r\,du$ on the circular arc. The potential in (4) equals $\int(k+0.015e^s)(|F_b|^2+|G_b|^2)ds$ in this sector. As $r\to0$, smoothness gives $f=O(1)$ and $g=O(r)$, also after any fixed number of time derivatives. Thus the lower endpoint of the radial flux gives zero, all integrations at $s\to-∞$ have zero boundary terms, and factors of $\cot u$ below cause no divergence at $u=0$.

### Angular identities

Let

$$
 H=\int_0^L \sin u\, F\,du,\quad T=\sin u-u/L,\quad J=\int_0^L T\,DF\,du,\quad
 v=F-u F_b/L,\quad g_0=1-u\cot u .
$$

From (5) and harmonicity one has

$$
 DF=F-G_u-\cot u\,G,\quad (1+D)G=F_u-\cot u\,F,\quad D^2F=-F_{uu}.
$$

Consequently

$$
 G_b=H-DH,\qquad H=F_b/L+DJ,\qquad
 J=\int_0^L(TF-g_0G/L)du .                                                         \tag{8}
$$

The first identity follows from $\partial_u(\sin u\,G)=\sin u(F-DF)$. For the second, integrate $DJ=-\int T F_{uu}\,du$ by parts twice, using $T(0)=T(L)=F(s,0)=0$, $T'(L)=-1/L$ and $T''=-\sin u$. For the third, insert the first differential equation and use $T'-T\cot u=-g_0/L$.

Write $X=\int\|DF\|^2ds$ and $Y=\int\|v_u\|^2ds$. Using $\|F_u\|^2=|F_b|^2/L+\|v_u\|^2$ and $k(1+L^{-2})=2/L$, the excess of the bulk term of (7) over the critical part of the potential is

$$
 2X+2Y-k\int(|G_b|^2-|F_b/L|^2)ds .
$$

By (8), the last integral is the integral of $|H-DH|^2-|H-DJ|^2$. Expanding and integrating the two cross terms by parts gives

$$
 \int (|DH|^2-2\operatorname{Re}\langle DH,J\rangle-|DJ|^2)ds
 +[2\operatorname{Re}\langle H,J\rangle-|H|^2]_{s=0}
 \le (L/3)X+|J(0)|^2,
$$

since $DH-J=\int(u/L)DF\,du$ and $\|u/L\|^2=L/3$. Thus the excess is at least

$$
 1.5 X+2Y-k|J(0)|^2.                                                               \tag{9}
$$

### Paying for the noncritical potential and boundary

First $H-F_b/L=\int\sin u\,v\,du=\int T'v_u\,du$ and $\|T'\|^2=L/2-1/L<0.15$. Using $|a+b|^2\le1.5|a|^2+3|b|^2$ twice yields

$$
 |F_b|^2+|G_b|^2\le 5.25|H|^2+3|DH|^2+1.125\|v_u\|^2 .
$$

Integration by parts and Young's inequality give $\int e^s |H|^2ds\le2|H(0)|^2+4\int |DH|^2 ds$. Since $\int |DH|^2ds\le (L/2)X$, the extra potential costs at most

$$
 0.16|H(0)|^2+0.29X+0.02Y.                                                        \tag{10}
$$

Let $Q$ and $S$ be the orthogonal projections in the angular variable off $u$ and $g_0$, respectively. As $v$ vanishes at both endpoints, $\|QF\|\le\|v\|\le \|v_u\|/2$ by the interval Poincaré inequality. Integrating $D\|QF\|^2=2\operatorname{Re}\langle QF,QDF\rangle$ and applying Cauchy–Schwarz yields

$$
 2\|QF(0,\cdot)\|^2\le 2\sqrt{XY}\le(6/5)X+(5/6)Y .
$$

Also $(1+D)SG=S(v_u-\cot u\,v)$ and $\|v_u-\cot u\,v\|^2=\|v_u\|^2-\|v\|^2$ by parts. Solving this first-order equation and using $\int e^{2s}ds=1/2$ gives $2\|SG(0,\cdot)\|^2\le Y$. These estimates, (9) and (10) leave only the cost

$$
 2\|(1-Q)F(0,\cdot)\|^2 + 2\|(1-S)G(0,\cdot)\|^2 + k|J(0)|^2 +0.16|H(0)|^2 .       \tag{11}
$$

## 4. Fermi bounds on the angular moments

In this section $F,G$ stand for the restrictions to $s=0$. For any bounded nonnegative angular weight $w$ define

$$
 B(w)=\frac1L\int_0^1\!\int_0^1
 \frac{w(\arccos a)w(\arccos b)}{a+b}\,da\,db .
$$

We claim

$$
 \left|\int_0^L w F\,du\right|^2\le B(w),\qquad
 \left|\int_0^L w G\,du\right|^2\le B(w).                                        \tag{12}
$$

To see this, let $q=|p|$ and $y=q\sin u$. The angular integral of a plane wave divided by $\sqrt{4\pi}$ is $\sqrt{4\pi}\sin y/y$. In the second channel the extra factor $-iA\cdot\omega$ gives $\sqrt{4\pi}(A\cdot p/q)(\sin y/y^2-\cos y/y)$, by differentiation. Bessel's inequality on the positive subspace, applied componentwise to the evaluation functionals integrated against $w$, now gives the upper bound

$$
 \frac4\pi\int_0^{+∞}\left|\int_0^L
 w(u)e^{-q\cos u}h(q\sin u)du\right|^2dq,
 \qquad h(y)=\sin y\ \text{or}\ \sin y/y-\cos y ,
$$

respectively. Here $r=\sin u$ from $F,G$ cancels the angular denominator leaving $1/q$, and the prefactor is $(2\pi)^{-3}(4\pi)^2\operatorname{tr}P$. These functionals are square integrable in momentum since $h$ is bounded and $\int_0^L e^{-q\cos u}du=O((1+q)^{-1})$. The same estimate justifies expanding the square and integrating first in $q$.

For two angles $u,v$ put $a=\cos u$, $b=\cos v$, $m=\sin u$, $n=\sin v$, $d=a+b$, $D_\pm=d^2+(m\pm n)^2$. For almost all pairs, $d,m,n>0$. For the sine choice the inner kernel is

$$
 \frac4\pi \int_0^{+∞} e^{-dq}\sin(mq)\sin(nq)dq
 =\frac{2d}\pi (D_-^{-1}-D_+^{-1})=\frac{mn}{L(a+b)},
$$

using $D_-D_+=4d^2$. For the second choice, before multiplication by $4/\pi$ the integral is

$$
 \frac d2(D_-^{-1}+D_+^{-1})-\frac{d}{4mn}\log(D_+/D_-).
$$

Indeed the product differs from $\cos(mq)\cos(nq)$ by $-(mn)^{-1}\partial_q(\sin(mq)\sin(nq)/q)$. Integrating by parts and using $\int_0^{+∞} e^{-dq}\sin(mq)\sin(nq)\,dq/q=\tfrac14\log(D_+/D_-)$ gives the formula. The latter identity follows by differentiating the corresponding cosine difference in its frequency. Since $\log(D_+/D_-)\ge 4mn/D_+$, this kernel is bounded above by the first. Changing variables to $a,b$ proves (12).

We use the estimates

$$
 \frac{B(u)}{\|u\|^2}<1.1,\qquad
 \frac{B(g_0)}{\|g_0\|^2}<1.4,\qquad B(\sin u)<0.9,\qquad B(T)<0.225 .
$$

In fact $\arccos a\le L-a$, $0\le g_0\le1-a$ since $u\ge\sin u$ and $\tan u\ge u$, and $0\le T\le1/2$ by concavity and $\sin u\le\min(1,u)$. For the weight $A-a$ the double integral without the factor $1/L$ is

$$
 2 A^2\log 2 - A + \tfrac23(1-\log 2).
$$

Indeed $\iint (a+b)^{-1}=2\log 2$, and symmetry followed by $b=at$ on the triangle $0<b<a<1$ gives $\iint ab/(a+b)=2\int_0^1 a^2\,da\int_0^1 t/(1+t)\,dt$. Also $\|u\|^2=L^3/3$ and $\|g_0\|^2=L-L^3/3$ by integrating $(u^2\cot u)'$. These formulas and $3.1415<\pi<3.1416$, $0.6931<\log2<0.6932$ imply the displayed bounds. The decimal enclosures follow, for instance, from eight terms each of the series for the arctangents in $\pi=16\arctan(1/5)-4\arctan(1/239)$ and for $\log 2=2\operatorname{arctanh}(1/3)$, with alternating and geometric tail estimates respectively.

Thus $|J(0)|^2\le2B(T)+2 B(g_0)/L^2 <0.8$ by (8), since $\|g_0\|^2<0.28$. Also $|H(0)|^2<0.9$. Expression (11) is bounded by $2(1.1+1.4)+0.8+0.16\cdot 0.9<7$, proving (4).

## 5. Conclusion and domains

Combining (1)–(4) and $b_i=4R_i/5$ proves a lower bound of

$$
 \left(\frac{137k^2}{8}-\frac54(7+1.6)\right)\sum_i R_i^{-1}\ge0,
$$

since $k>0.9$. For a single nucleus use (4) with any radius $b$, drop the extra potential and let $b$ increase to infinity. The extension energy on the whole half-space bounds the energy on each cylinder.

For completeness, start with finite linear combinations of Slater determinants of the test spinors used in Section 2. The normalized state's one-body density matrix is finite rank with eigenvalues between zero and one by antisymmetry (in any orbital basis an orbital occurs at most once in each determinant). Diagonalizing within their span produces exactly the occupations in (2). The one-body inequalities apply to the kinetic and potential expectations after (1). For arbitrary form-domain states, the finite sums are dense for the norm whose square uses Fourier weight $1+\sum_i |p_i|$. This follows by cutting off each momentum away from zero and infinity, approximating on the product of annuli by smooth tensor products, projecting each factor and antisymmetrizing. Each Coulomb expectation is continuous in this norm by the scalar inequality $|x|^{-1}\le(\pi/2)|p|$ applied in one coordinate with all others frozen. One direct proof uses the Schur test on $|p|^{-1/2}|x|^{-1}|p|^{-1/2}$ in Fourier variables with weight $|p|^{-3/2}$ and kernel $(2\pi^2)^{-1}|p|^{-1/2}|p-q|^{-2}|q|^{-1/2}$. The required convolution is $\int |q|^{-2}|p-q|^{-2}dq=\pi^3/|p|$, obtained by combining denominators with $1/(AB)=\int_0^1 (tA+(1-t)B)^{-2}dt$ and integrating radially. Thus the nonnegative bound passes to the full restricted form.

At the endpoint one can also take the Friedrichs extension. On the above test space the differential and Coulomb expressions are square integrable, and orthogonal projection gives a densely defined nonnegative symmetric operator. Its quadratic form is closable. The same continuity and density show that the restricted form on the full kinetic form domain has the same closure. Its associated self-adjoint operator therefore has spectrum in $[0,∞)$.
