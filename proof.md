# An energy estimate and localization at the first separation in molecular TDDFT

## 1. Statement

Use the hypotheses of [PC-90558](https://github.com/OpenRSI-Foundation/physics-commons/issues/4117). In atomic units let

$$
 H_0=-\tfrac12\sum_i\Delta_i-\sum_{i,A}Z_A|x_i-R_A|^{-1}
                  +\sum_{i<j}|x_i-x_j|^{-1},\qquad
 M_f=\sum_i f(x_i).
$$

The spin variables are included in every inner product. The common initial state $\Psi_0$ is a normalized antisymmetric bound ground state in $H^2$, with one-particle density positive almost everywhere. Let $\Psi_j$ solve $i\partial_t\Psi_j=(H_0+M_{u_j})\Psi_j$ for real, jointly smooth potentials on $[0,T]\times\mathbb R^3$ of common compact spatial support. Suppose their one-particle densities agree for the entire time interval. Write $\rho$ for this density of mass $N$, $w=u_1-u_2$, and $K$ for a compact set supporting $w(t)$ for all $t$. Use inhomogeneous Sobolev norms $\|\cdot\|_s$ on $\mathbb R^3$ for scalar fields.

**Theorem.** For any $t_0$ with identical wave functions at that time, for $t_0\le t\le T$ we have

$$
 \|\Psi_1(t)-\Psi_2(t)\|_{H^1(\mathbb R^{3N})}
 +\|\operatorname{div}(\rho(t)\nabla w(t))\|_{-3}
 \le C\int_{t_0}^t\|w(s)\|_{-1}\,ds .
 \tag{1}
$$

There is no density floor in (1). The constant may depend on the pair of evolutions but is uniform in time.

If $w$ is nonzero, put $t_*=\inf\{t:w(t)\ne0\}$, $n=\rho(t_*)$ and $U=\{n>0\}$, using the continuous representative. Write $U_{\rm ext}$ for the union of components of $U$ intersecting $\mathbb R^3\setminus K$. Then for every smooth $\chi$ compactly supported in $U_{\rm ext}$,

$$
 \lim_{h\downarrow0}
 \frac{\sup_{t_*\le t\le t_*+h}\|\chi w(t)\|_{-1}}
      {\sup_{t_*\le t\le t_*+h}\|w(t)\|_{-1}}=0.
 \tag{2}
$$

Thus any first separation requires a zero of $\rho(t_*)$ on the contrast support $K$. In particular **pointwise positivity on $[0,T]\times K$ alone suffices for uniqueness**, with no frequency, time analyticity or profile restriction on $w$. The theorem also gives a small-drive criterion depending on just one potential and the initial state in §6.

This is a partial result. The problem assumes only almost-everywhere positivity at the initial time. We do not infer strict positivity at all later times from that assumption. In particular (2) permits concentration at a node and does not settle full injectivity.

### Relation to earlier work

[Qian and Yu, #4839](https://github.com/OpenRSI-Foundation/physics-commons/issues/4839) prove weak-star rigidity for the contrast normalized by its sup norm at a first separation. That condition allows the limit to vanish through arbitrarily rapid spatial oscillation. Here (2) compares **strong norms with the same normalization** and excludes even pure high-frequency onsets on locally positive supports. The two norms and resulting criteria are different.

Our argument uses the force equation as in the [review by Ruggenthaler, Penz and van Leeuwen](https://arxiv.org/abs/1412.7052). The energy method is related to [Lauritsen, Lewin and Oldenburg, Lemma 3.11](https://arxiv.org/pdf/2611.22942) on a torus, where continuity cancels a differentiated potential term. We symmetrize the two evolutions and move the entire Hamiltonian onto their mean after a commutator cancellation. This closes the molecular estimate at the $H^{-1}$ level with point nuclei and no global elliptic inverse. We use only the forward solutions, with no construction of an inverse trajectory.

## 2. Regularity

Hardy's inequality in a particle or relative coordinate gives infinitesimal Laplacian boundedness of each Coulomb multiplier. Hence $H_0$ has domain $H^2$ with equivalent graph norm. Its group acts isometrically in the graph norm. The smooth multipliers $M_{u_j(t)}$ have bounded continuous time derivatives in operator norm on $H^2$. In fact

$$
 \Psi_j\in C^1([0,T];H^2).
 \tag{3}
$$

To see this use the Duhamel equation in the graph space with group $G(t)=e^{-itH_0}$. Its free term $G(t)\Psi_0$ is differentiable there since $\Psi_0$ is an eigenfunction. For a graph-space $C^1$ function $f$,

$$
 \frac d{dt}\int_0^t G(t-s)f(s)\,ds
 =G(t)f(0)+\int_0^tG(t-s)f'(s)\,ds .
$$

This follows by changing the integration variable before differentiating. Applied with $f=M_{u_j}\Psi_j$, the Duhamel map is a contraction in the $C^1$ norm on a short interval among functions with the prescribed initial value, since the boundary term cancels in differences. Equivalently on $[0,T]$ use the weighted norm $\sup_t e^{-Lt}(\|\Psi(t)\|_{H^2}+\|\dot\Psi(t)\|_{H^2})$ with $L$ large, which makes the integral terms in the difference $O(L^{-1})$. This proves (3). The evolution equation gives $H_0\Psi_j\in C H^2$.

View any one particle's position as the independent three-dimensional variable and the other positions and spins as a Hilbert-space fiber. In this variable $H^2$ embeds in $L^\infty$, first derivatives are in $L^6$, and the scalar fiber inner product maps $H^1\times H^2$ boundedly to $H^1$ and $H^2\times H^2$ to $H^2$. The product rule and Hölder's inequality give both bounds, using $L^4$ for the product of first derivatives in the second bound. The fiber estimates follow from the scalar Sobolev inequalities applied to norms, or from the Hilbert-valued embeddings. Summation over the particles gives $\rho\in C^1 H^2(\mathbb R^3)$, in particular continuity in space and time.

## 3. The energy cancellation

Set

$$
 H=H_0+M_{(u_1+u_2)/2},\qquad W=M_w,\qquad
 d=\Psi_1-\Psi_2,\qquad s=(\Psi_1+\Psi_2)/2 .
$$

With inner products linear in the second slot,

$$
 i\dot d=Hd+Ws,\qquad i\dot s=Hs+Wd/4.
$$

Density equality says $\operatorname{Re}\langle d,O s\rangle=0$ for every fixed $O=M_g$ with real smooth compactly supported $g$. Differentiate this identity using the two equations. The terms involving $W$ have zero real part after multiplication by $i$, since $O$ and $W$ are commuting self-adjoint multipliers. This gives

$$
 \operatorname{Im}\langle d,[H,O]s\rangle=0 .
 \tag{4}
$$

At each time we can insert the value $O=W(t)$ after differentiating. Take $c$ large enough that $E=\langle d,(H+c)d\rangle$ is uniformly equivalent to $\|d\|_{H^1}^2$ by the Coulomb form bounds. By (3) and (4),

$$
 E'=\langle d,\dot H d\rangle+
       2\operatorname{Im}\langle d,(H+c)Ws\rangle
   =\langle d,\dot H d\rangle+
       2\operatorname{Im}\langle d,W(H+c)s\rangle .
$$

By §2 the vector $(H+c)s$ is uniformly bounded in $H^2$. Thus the last term is a sum of scalar dual pairings of $w$ with functions of $H^1$ norm at most $C\|d\|_{H^1}$. In particular

$$
 E'\le CE+C\sqrt E\|w\|_{-1}.
$$

Apply Grönwall to $\sqrt{E+\epsilon}$ and let $\epsilon\downarrow0$. This gives the first term of (1). Neither the estimate nor the differentiation requires a spatial derivative of $w$ on the right.

## 4. Force balance in $H^{-3}$

For a fixed real $g\in C_c^\infty(\mathbb R^3)$, let

$$
 Q=\sum_i\left(\nabla g(x_i)\cdot\nabla_i+\tfrac12\Delta g(x_i)\right).
$$

This is skew symmetric and $[H_0+M_{u_j},M_g]=-Q$. The second derivative of $\langle M_g\rangle$ in state $\Psi_j$ is the expectation of the form $[H_0+M_{u_j},Q]$, by differentiating the expectation of $-iQ$. The kinetic part in a state $\Psi$ equals

$$
 \sum_{i,\alpha,\beta}\int
 (\partial_{\alpha\beta}g)(x_i)\operatorname{Re}
 (\overline{\partial_{i,\alpha}\Psi}\,\partial_{i,\beta}\Psi)
 -\tfrac14\int_{\mathbb R^3}\rho_\Psi\Delta^2 g .
$$

All many-body integrals include the spin sum. The potential part for a scalar many-body multiplier $V$ is the expectation of $-\sum_i\nabla g(x_i)\cdot\nabla_i V$. These identities follow on smooth compactly supported vectors by integration by parts and distributional differentiation of the Coulomb terms. Passage to $H^2$ uses continuity of the commutator form $\langle H_j\Psi,Q\Psi\rangle+\langle Q\Psi,H_j\Psi\rangle$, with $H_j=H_0+M_{u_j}$, and the Hardy bounds below.

Subtract the equations for $\Psi_1,\Psi_2$. The fourth derivative term and the nuclear terms cancel by equal density. The latter are integrable even for $\nabla g(R_A)\ne0$ by Hardy's inequality for $|x_i-R_A|^{-2}$ in the quadratic form. The external difference contributes $-\int\rho\nabla g\cdot\nabla w$. Bound the two remaining differences as follows.

* Each kinetic stress difference is bounded by $C\|D^2g\|_{L^3}\|d\|_{H^1}\|s\|_{H^2}$. Indeed factor it into first derivatives of $d$ and $s$ and use the fiber $L^2$ and $L^6$ bounds in the same variable.
* The pair forces are bounded by $C\|\nabla g\|_\infty\sum_{i<j}\int |d||s|/|x_i-x_j|^2$. Cauchy–Schwarz and Hardy give $C\|\nabla g\|_\infty\|d\|_{H^1}\|s\|_{H^1}$.

Both norms of $g$ are bounded by $C\|g\|_3$. Thus

$$
 \left|\int\rho\nabla g\cdot\nabla w\right|
 \le C\|g\|_3\|d\|_{H^1}.
$$

Duality and §3 prove (1).

## 5. Strong localization

In fact (2) holds if $K$ in the definition of $U_{\rm ext}$ is replaced by the smaller compact set

$$
 K_*=\bigcap_{0<h\le T-t_*}
 \overline{\bigcup_{t_*\le t\le t_*+h}\operatorname{supp} w(t)} .
 \tag{5}
$$

The wave functions agree at $t_*$ by the common history. For any $h_j\downarrow0$ and $t_j\in[t_*,t_*+h_j]$, put

$$
 v_j=w(t_j)\left/\sup_{t_*\le t\le t_*+h_j}\|w(t)\|_{-1}\right. .
$$

The denominators are nonzero by definition of first separation. Pass to any subsequence with $v_j\rightharpoonup v$ weakly in $H^{-1}$. Then $\operatorname{supp}v\subseteq K_*$, since the supports eventually miss every compact subset of its complement. Write $L_a v=\operatorname{div}(a\nabla v)$. The map $H^2\times H^{-1}\to H^{-3}$, $(a,v)\mapsto L_a v$, is bounded by duality using $\|\operatorname{div}(a\nabla g)\|_1\le C\|a\|_2\|g\|_3$. Hence (1) and continuity of $\rho$ in $H^2$ imply

$$
 L_n v_j\longrightarrow0\quad\text{in }H^{-3},
 \qquad L_n v=0.
 \tag{6}
$$

### Compactness away from the zero set

For $z_j=v_j-v$ we have

$$
 (1-\Delta)(n z_j)=n z_j-L_n z_j-\operatorname{div}(z_j\nabla n).
 \tag{7}
$$

The product $H^{-1}\times H^1\to H^{-2}$ is bounded by duality with the product $H^2\times H^1\to H^1$. Thus for any fixed coefficient in $H^1$, multiplication is compact from $H^{-1}$ to $H^{-2}$. Indeed approximate the coefficient in $H^1$ by smooth compactly supported functions and use local Rellich compactness for those multipliers. This proves that the right side of (7) tends to zero in $H^{-3}$. Applying $(1-\Delta)^{-1}$ gives $n z_j\to0$ in $H^{-1}$. For any $\chi\in C_c^\infty(U)$ the multiplier $\chi/n$ belongs to $H^2$, by the local positive lower bound and the product and chain rules. It follows that

$$
 \chi v_j\longrightarrow\chi v\quad\text{strongly in } H^{-1}.
 \tag{8}
$$

### Identification of the limit

On $U$ set $y=nv$ and $b=\nabla\log n\in H^1_{\rm loc}$. The distributional equation (6) is

$$
 \Delta y=\operatorname{div}(b y).
$$

Products here are meaningful by the preceding bounds and the identity $b n=\nabla n$ locally. We give details of regularity since $v$ was obtained only in $H^{-1}$.

For a smooth cutoff $\xi$ compactly supported in $U$, extend $b$ by multiplying with a second cutoff equal to one near $\operatorname{supp}\xi$. Write $z=\xi y$. Then

$$
 (1-\Delta)z=-\operatorname{div}(b z)+F,\qquad
 F=z+\nabla\xi\cdot b y-2\nabla\xi\cdot\nabla y-(\Delta\xi)y .
$$

Initially $F\in H^{-2}$, and it belongs to $H^{-1}$ once $y\in L^2_{\rm loc}$, since $b y\in L^{3/2}_{\rm loc}$ in the latter case. For $c\in H^1$ the operator $T_c z=-(1-\Delta)^{-1}\operatorname{div}(c z)$ is bounded on each of $H^{-1}, L^2, H^1$ with norm at most $C\|c\|_1$. For the first use $H^{-1}\cdot H^1\subset H^{-2}$, for the second $L^2\cdot L^3\subset H^{-1}$, and for the third $L^6\cdot L^3\subset L^2$.

Split the extended $b=b_0+c$ with $b_0$ smooth and compactly supported and $\|c\|_1$ small enough for all three operator norms to be below $1/2$. In

$$
 (I-T_c)z=T_{b_0}z+(1-\Delta)^{-1}F
$$

the right side is initially in $L^2$. The inverse Neumann series agrees on nested spaces, so $z\in L^2$. Doing this for all cutoffs yields $y\in L^2_{\rm loc}$. Repeat with $F\in H^{-1}$ to obtain $y\in H^1_{\rm loc}$. Consequently $v=y/n\in H^1_{\rm loc}(U)$.

Put $a=\sqrt n$ on $U$ and $u=av$. Since $a\in H^2_{\rm loc}$ and $a>0$, expanding $L_n v=0$ gives

$$
 \Delta u=(\Delta a/a)\,u\quad\text{on }U .
$$

This also follows by testing the weak equation with a smooth compact test divided by $a$. The potential is locally in $L^2$ and $u\in H^1_{\rm loc}$, so $\Delta u\in L^{3/2}_{\rm loc}$ and $u\in W^{2,3/2}_{\rm loc}$ by interior elliptic regularity. The [Jerison–Kenig unique continuation theorem](https://annals.math.princeton.edu/1985/121-3/p01) applies on each component, since the potential is locally in $L^{3/2}$ and $u$ is locally in $W^{2,6/5}$. On every component meeting the complement of $K_*$, $u$ vanishes on a nonempty open subset. It therefore vanishes throughout the component.

Now (8) gives $\chi v_j\to0$ for every cutoff supported on these components. As every subsequence admits a weakly convergent further subsequence, this conclusion is independent of the choices of $h_j,t_j$. Choosing times maximizing the numerator proves (2), even with (5).

If $n$ were strictly positive on $K_*$, every component of $U$ meeting that compact set would also meet its complement. Indeed a component contained in $K_*$ would be bounded and its nonempty boundary, where $n=0$, would also lie in $K_*$. A cutoff supported in the indicated components and equal to one near $K_*$ is therefore available. All supports in the defining union in (5) lie in that neighborhood for small enough $h$ by nested compactness. This makes the ratio in (2) equal to one, a contradiction. Any first separation must thus meet a node even on $K_*$.

## 6. Criteria depending on one evolution

If the density produced by $u_1$ is strictly positive on $[0,T]\times K$, any $u_2$ with the same density history and contrast supported in $K$ must equal $u_1$. No lower bound is needed away from the compact contrast support. In particular there is no restriction on the smoothness scales of $u_2$ beyond the problem assumptions.

There is an input-only neighborhood of uniqueness. Take any compact $K$ on which the initial continuous density is strictly positive. Such sets with nonempty interior exist by the initial assumptions. Put

$$
 M=\int_0^T\|u_1(t)\|_{W^{2,\infty}}\,dt .
$$

For $M$ sufficiently small in terms of $H_0,\Psi_0,K$, the conclusion holds for every admissible $u_2$ with contrast supported there. Indeed the graph-space Duhamel equation and Grönwall give

$$
 \sup_t\|\Psi_1(t)-e^{-itH_0}\Psi_0\|_{H^2}
 \le C\|\Psi_0\|_{H^2} M e^{CM}.
$$

The stationary reference has the initial density, and the density map is locally Lipschitz from $H^2$ to $L^\infty$ by §2. Thus for small $M$ the density stays above half the initial minimum on $K$. This also gives short-time uniqueness on any such fixed support for unrestricted smooth drives by shortening the common interval.

A different criterion follows directly from (2). If at every possible separation time a fixed positive fraction of the running $H^{-1}$ size of the contrast remains visible along a sequence in a compact subset of an exterior positive component, separation is impossible. The estimate leaves unresolved contrasts concentrating near nodes or confined to positive components cut off from the exterior by them.

## 7. Two electrons and drives with no spatial smallness requirement

For $N=2$ **every compact contrast support** meets the initial positivity requirement in §6. Consequently arbitrary admissible drives with the same density must agree at least on an initial time interval. We also obtain a duration-independent sufficient condition under a ground-state gap.

### Positivity of every ground-state density for two electrons

Write $f(x,y)$ for the Euclidean norm of the spin components of any normalized ground state. It is symmetric and in $H^1$, with gradient norm no larger than that of the original state by the chain rule. Multiplying $f$ by the normalized spin singlet gives an admissible antisymmetric state, with unchanged potential energy. It too must minimize. Thus $f$ is a nonnegative weak solution of the scalar ground-state equation, by variation in the symmetric spatial sector and exchange symmetry of the Hamiltonian.

On $\mathcal O=\{(x,y):x\ne y\}$ the potential $V$ is locally bounded **above**, including at nuclear positions. In each relatively compact ball, $\Delta f=2(V-E_0)f\le C f$ in distributions for a suitable positive constant $C$, where $E_0$ is the ground energy. Hence $f$ is bounded below by a strictly positive constant almost everywhere in some neighborhood of each point of $\mathcal O$.

Here are details of this last step. On the ball times $|s|<\pi/(2\sqrt C)$ the nonnegative function $F(x,y,s)=f(x,y)\cos(\sqrt C\,s)$ has $\Delta F\le0$. It satisfies the superharmonic mean inequality on interior balls at Lebesgue points, by convolution with positive mollifiers and passage to the limit. The set of points of $\mathcal O$ having neighborhoods on which $f=0$ almost everywhere is open and also relatively closed. Indeed at a limit point use such a cylinder and take a Lebesgue point where $F=0$ arbitrarily near the center with $s$ near zero. The mean inequality on a ball of fixed small radius around that point gives a zero neighborhood of the center. Since $\mathcal O$ is connected and $f$ has norm one, the set is empty. The integral of $F$ over every small central ball is therefore positive. Applying the same mean inequality on slightly larger balls centered nearby gives a uniform positive lower bound there almost everywhere, proving the assertion for $f$.

Given any $x$, take some $y\ne x$ and a product neighborhood of $(x,y)$ with this bound. Integration in the second coordinate yields a positive lower bound for $2\int f(x',y')^2\,dy'$ almost everywhere near $x$. The density is continuous by §2 and is therefore positive at $x$. This argument works for each normalized ground vector, including in the presence of degeneracy.

### Control by amplitude and time variation

Define
$$
 D_T=\|u_1(0)\|_\infty+\int_0^T\|\partial_t u_1(t)\|_\infty\,dt,\qquad
 A_T=\int_0^T\|u_1(t)\|_\infty\,dt .
$$

For any $N$ and any $K$ with strictly positive initial density on it, the conclusion of §6 holds if $D_T+A_T$ is sufficiently small, independently of the spatial derivatives of either drive. To see this put $r=(i\partial_t-E_0)\Psi_1$. Differentiation gives

$$
 i\partial_t r=(H_0+M_{u_1})r+iM_{\partial_t u_1}\Psi_1,\qquad
 r(0)=M_{u_1(0)}\Psi_0 .
$$

This is legitimate in $L^2$ by (3) and the equation. Unitarity gives $\|r(t)\|_{L^2}\le ND_T$ and so $\|(H_0-E_0)\Psi_1(t)\|_{L^2}\le2ND_T$. Also the $L^2$ distance to the free ground trajectory is at most $N A_T$ by Duhamel. Graph norm equivalence gives the required $H^2$ distance bound $C(D_T+A_T)$, and positivity on $K$ follows as in §6.

For two electrons with an isolated ground energy of finite multiplicity, the conclusion holds for **all durations** under just $D_T\le c(H_0,K)$ for a sufficiently small positive constant. Indeed for the ground projection $P$ and spectral gap $g>0$ the spectral theorem gives

$$
 \|(1-P)\Psi_1(t)\|_{L^2}\le 2N D_T/g,\qquad
 \|(1-P)\Psi_1(t)\|_{H^2}\le C(H_0,g)D_T.
$$

For small $D_T$ the normalized projection is then $O(D_T)$ away in $H^2$. The ground unit sphere is compact by finite dimensionality, and the density map is continuous jointly with the position. The positivity result above therefore gives a strictly positive common minimum on that sphere times $K$. This proves positivity on $[0,T]\times K$ for the driven state at small $D_T$. The gap is used only for this duration-independent corollary. In all these criteria the comparison drive $u_2$ remains unrestricted within the problem's smoothness and support assumptions.
