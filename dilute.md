# Uniform extension toward zero density

Here we give a variant of the [unit-filling proof](proof.md) that keeps the condensate fraction positive even as density decreases. The extra steps concern occupancy fluctuations and the dimension cost of a marked path. Fix a finite upper density $\rho_+>0$. There exist $u_*,c_T,c_*>0$ such that
$$
 \frac{\langle b_0^\dagger b_0\rangle}{N}\ge c_*
 \quad\text{for}\quad
 0<\rho=N/V\le\rho_+,\quad 0<u\le u_*,\quad 0\le\tau\le c_T u\rho
$$
once $L$ is sufficiently large depending on $u,\rho$. For example one may take $L\sqrt{u\rho}$ larger than a fixed constant after choosing all cutoffs. The bound concerns the fraction of particles occupying the constant mode. Its density has the lower bound $c_*\rho$. For each fixed sufficiently small $u$ the allowed positive temperatures are proportional to $\rho$. The dilute lattice result of [Goel v5](https://github.com/david44hello/paper_bose-hubbard-condensation/blob/v5/paper/bose_hubbard_condensation_v5.tex) treats all repulsions bounded away from zero, including the hard core, with a temperature scale $\rho/\log(1/\rho)$. The present argument uses the smallness of $u$.

Write $w=u\rho$, $s=L/\lfloor L\sqrt w/K\rfloor$, $\delta=s^2$, $m=\rho s^3=N/M$. Use these definitions throughout and keep $K$ large and fixed. In the marked-particle comparison of [paths §2](paths.md#2-paying-for-the-marks), rename the auxiliary mark loss $C\Sigma/\delta$ to $w_{\rm mark}$ to distinguish it from $w=u\rho$. We detail the modifications needed in the three proofs. In particular
$$
 s^{-3}\le C\rho,\qquad
 m\ge c u^{-3/2},\qquad \sqrt w\, m\ge K^3/u .
$$

## 1. Energy in a box

For a rectangular box $B$ of side lengths comparable to $s\ge2$ write $b=|B|$. In the sector with $n$ particles its Neumann kinetic and interaction energy obey
$$
 K_B+\tfrac u2\sum_{x\in B}n_x(n_x-1)\ \ge\ c u\, n(n-1)/b.        \tag{D1}
$$
This uses the three-dimensional point estimate in [Goel v5, §4, Canonical free energies](https://github.com/david44hello/paper_bose-hubbard-condensation/blob/v5/paper/bose_hubbard_condensation_v5.tex). On a subbox of side comparable to $r\ge2$, its Neumann form $\mathcal D$ satisfies
$\|f\|^2\le C r^3(\mathcal D(f)+|f(y)|^2)$
uniformly in $y$. Indeed each normalized cosine eigenfunction has squared sup norm at most $C r^{-3}$, and the nonconstant eigenvalues dominate $c|k|^2/r^2$ for the integer mode indices. The squared deviation from the mean at any point is bounded by the energy times
$C r^{-1}\sum_{0<|k|\le Cr}|k|^{-2}\le C$,
by Cauchy–Schwarz. This proves the estimate by comparing all values with $f(y)$.

The assertion is trivial if $n\le1$. For $n\ge2b$ use $\sum n_x^2\ge n^2/b$. For $2\le n<2b$, subdivide each side into $q=\max(1,\lfloor c_0 n^{1/3}\rfloor)$ almost equal intervals with fixed small $c_0>0$. Then $q^3\le n/2$, and the subboxes have side lengths comparable to $(b/n)^{1/3}$ and at least two for large $s$. Drop edges between subboxes and work in sectors assigning the labeled coordinates to subboxes. There are at least $n/4$ disjoint pairs of labels in the same subbox. For each, the point estimate in its first coordinate with $y$ its second position charges $cu n/b$ to its kinetic and coincidence energy since $u\le1$. This proves (D1).

Applying (D1) on disjoint grid cells, dropping the intervening edges, gives a lower bound $cu\rho N$ on the $N$-particle energy by $\sum n_Q^2/|Q|\ge N^2/V$ and $N s^{-3}=o(\rho N)$ uniformly as $u\downarrow0$. One may reserve a fixed fraction of kinetic energy for entropy. In fact for a state on $i$ particles supported in $\Omega$, any fixed $\alpha>0$, the ideal grand partition estimate gives
$$
 \alpha\langle K_{\rm tot}\rangle-\tau S
  \ge -\tau i-C_\alpha\tau |\Omega|(V^{-1}+\tau^{3/2}).           \tag{D2}
$$
Use fugacity $e^{-1}$ and the on-diagonal heat bound of the torus, which also bounds the kernel killed on exiting $\Omega$. Since $V^{-1}+\tau^{3/2}\le C\rho$, this proves the free-energy lower bound (1) with $u$ replaced by $w$ when $c_T$ is sufficiently small. The monotonicity argument is unchanged.

## 2. Energy to add a particle

The upper increment bound in [local.md](local.md#1-canonical-energy-estimates) now reads
$$
             F_j^W-F_{j-1}^W\le C_F w,\qquad
                   1\le j\le 2N,\quad 0\le W\le w.                \tag{D3}
$$
In its proof use $Q=e^{-K_1/w}$ and $h=\operatorname{Tr}Q\asymp V w^{3/2}$. The product trial costs $O(wi)$ with $i=j-1$. The same grand partition estimate gives
$$
 \langle K_{\rm tot}\rangle+
 u\left\langle \sum_x n_x(n_x-1)\right\rangle\le Cw(i+h).
$$
This suffices for the bound $D\ge c(h+j)$ and the kinetic and potential parts of $A_1\le Cw(h+j)$.

For the interaction part observe
$$
 \left\langle \sum_{x,y}Q_{xy}n_x n_y\right\rangle
   \le C s^{-3}\sum_B\langle n_B^2\rangle
   \le C\rho(i+h).                                               \tag{D4}
$$
Here $B$ ranges over the grid cells. For the first inequality,
$Q_{xy}\le C_K s^{-3}\exp(-c\,d_{\rm cell}(B_x,B_y))$
with $B_x$ the cell of $x$ and $d_{\rm cell}$ the periodic sup distance of cell indices. This follows by the same half-time heat and excursion bounds as in [paths.md](paths.md#1-closed-paths-and-excursions), at time $1/w$ comparable to $s^2$ for fixed $K$. Sum the resulting cell pairs by $2ab\le a^2+b^2$ and exponential decay. The second inequality follows from (D1) summed over cells and the energy estimate, using $s^{-3}\le C\rho$ for the remaining linear term. To avoid any dependence of $C_F$ on $K$, use here a separate auxiliary grid with $K=1$. Then all comparison constants in (D4) are independent of $K$.

By Cauchy–Schwarz as in the original proof, the normally ordered interaction sum costs at most
$$
 u\left(\left\langle\sum_x n_x(n_x-1)\right\rangle
 \left\langle\sum_{x,y}Q_{xy} n_xn_y\right\rangle\right)^{1/2}
 \le Cw(i+h).
$$
The diagonal terms cost $O(u w^{3/2}i)=O(wi)$ by $Q_{xx}=h/V$. This proves (D3) by the same spectral Jensen argument.

## 3. Position and path tests

The counterpart of the [local bound (2)](local.md#2-a-local-bound-with-a-quadratic-term) is
$$
 \mathcal F^W(\sigma)-F_j^W\ \ge\
 Aw\langle n_\varphi\rangle+
 c u\Big\langle\sum_{x\in B}n_x(n_x-1)\Big\rangle-C_A w\rho |B|.
$$
Indeed in the first color reserve fixed positive fractions of the energy for (D2), the displayed factorial moment and (D1). For $i$ particles supported on a union of cells of volume $V'$ the last part gives at least $cu i^2/V'-Cu s^{-3}i$, hence any fixed multiple of $wi$ minus a corresponding constant times $w\rho V'$ by completing the square. Use cell covers of volume at most $C(t+4)^3|B|$ at mask radius $ts$. The error $C\tau(1+\sum_i i w_i)$ from sector entropy is absorbed since $\rho |B|\ge c m$. Use (D3) for the other color. In particular Gibbs means on test sets are $O(\rho|B|)$.

The [tilt identity (3)](local.md#3-tilt-and-upper-tails) is unchanged. For (4) we obtain $\log\mathbb E e^{2\lambda n_\varphi}\le C\lambda\rho|B|$. For (5) take $0\le\lambda\le\sqrt w$ and replace $\eta|B|$ by $\eta\rho|B|$. The factorial moment bound under the tilted law is $C\rho^2 |B|$, and $(n-J_0)_+\le n(n-1)/J_0$ for integer $J_0\ge1$. Since $\rho\le \rho_+$, choosing $J_0$ sufficiently large now gives the bound $\exp(-c_\eta\sqrt w\,\rho |B|)$. For the [lower tail (6)](local.md#4-lower-tail) insert $k=\lfloor\eta\rho|B|\rfloor$ particles, costing $C k/s^2+Cu k^2/|B|$. The gain is $cwk$ by (D3) and the free-energy lower bound. Control the first-color entropy by (D2), choose $c_T$ after $\eta,K$, and use the same negative tilt to prove (6) at the new $m$.

In the [marked-path argument](paths.md#1-closed-paths-and-excursions), replace $m$ in the geometric estimate for $|\Omega_{Qh}|$ by $s^3$. Add to each marked one-body Hamiltonian $H_{Qh}$ the Neumann lattice Laplacian on that box. It commutes with the constant projection and has nonnegative heat kernel, so the refresh part of the semigroup and its lower bound are preserved. In the conjugation argument these additional edges have the same increment loss as the old edges, bounded by $C\Sigma/\delta$. The original-color potential now obeys $W\le w$ and its partition cost is at most $C\beta mb\Sigma/\delta$ by the new mean bound. Take $D$ sufficiently large. Half the marked gap pays $w_{\rm mark}+C_Fw$ since $w\delta\le4K^2$. For the logarithm of the marked partition sum use the Neumann heat trace in place of the box dimension,
$$
 \operatorname{Tr}e^{-\beta K_{\Omega_{Qh}}}
      \le C(1+h)^3 ,
$$
since the side lengths are at most $C(1+h)s$ and $\beta\ge2s^2$. This follows by summing the cosine frequencies on each side, or periodic frequencies in directions where the box fills the torus. Thus the logarithmic cost is at most $Cb\Sigma$ by geometric summation over modes, and (7) holds.

The [two scores](paths.md#3-scores-and-selection) have total bound $2J_0 u\int n_{B'}(t)dt$ on the low-multiplicity labels as before. The test-set volume is now $O_D(s^3 b)$, and the typical time average is $O_D(mb)$ by the new (4). Since $u\delta$ need not stay bounded, the multiplicity threshold alone does **not** make this score bound uniform in $\rho$.

## 4. A single deletion count on all scales

Use the following auxiliary estimate for a snapshot of particle positions. For a union $B$ of grid cells and for each dyadic integer $1\le r\le s$ partition the whole torus into boxes of side lengths between $r$ and $2r$, using singletons for $r=1$. Fix $A\ge4$. For each box $Q$ in the partition require the count of retained labels anchored in $B\cap Q$ to be at most
$$
          |Q| M_r,\qquad M_r=A(r^{-5/2}+\rho s/r).
$$
Let $D_B$ be the **minimum total number of labels removed from $B$** to enforce all these constraints simultaneously. This is a symmetric function of the snapshot. A single jump changes $D_B$ by at most one. Indeed on moving one label one may discard it if necessary and leave all other choices fixed, and the same reasoning works for the reverse move. Only jumps touching $B$ can change it.

For fixed $\eta>0$ and sufficiently large $A$,
$$
 \mathbb P(D_B>\eta\rho |B|)\le\exp(-c_\eta\sqrt w\,\rho |B|).    \tag{D5}
$$
To prove this take $G=\lambda D_B$, $0\le\lambda\le\sqrt w$ in the tilt estimate. Enlarge $B$ by a fixed number of grid cells in every direction to $B^+$ covering every $Q$ meeting $B$ at every scale. The local lower bound of §3 for $B^+$ also holds retaining on its right an additional fixed positive fraction of the restricted Neumann kinetic and interaction energy $H_{B^+}$, since the first color equals the original on this region, including both endpoints of every internal kinetic edge. This follows by reserving one more fixed fraction in the splitting proving that lower bound. Combining with the tilt estimate as in §3 gives
$$
                  \langle H_{B^+}\rangle_g\le Cw\rho|B|.
$$
Here the jump bound contributes at most $Cw\mathbb E_g n_{B^+}$ and the entropy term at most $2\tau\lambda\mathbb E_g n_B$, both absorbed by choosing the number term in the local lower bound sufficiently large.

At any fixed $r$, (D1) on disjoint $Q$ gives
$$
          \mathbb E_g \sum_{Q:Q\cap B\ne\emptyset}
                 n_Q(n_Q-1)/|Q|\le C\rho^2 |B|.
$$
The singleton case is immediate and bounded small boxes use the same pair estimate with changed constants. Removing **all** labels in $B$ lying in any box with $n_Q>|Q|M_r$ is a feasible deletion. In each such box $n_Q\le 2n_Q(n_Q-1)/(|Q|M_r)$ since $|Q|M_r\ge4$. As a result
$$
        \mathbb E_g D_B\le C\rho^2 |B|\sum_r M_r^{-1}
           \le C A^{-1}\rho |B|,
$$
using $\sum_r r/s\le2$. Integrate the derivative of the logarithmic moment and apply exponential Markov at $\lambda=\sqrt w$. This proves (D5) for one tilt, with no union factor growing with the number of scales.

Apply this estimate separately to start and end anchors in grid-cell covers of the $(D+2)s$ enlargement of the specified cells. The cover has volume at most $C_D s^3 b$. Choose $\eta$ so small that each deletion count costs at most $\eta_0 mb/2$ labels outside an event of weight at most $\exp(-c\sqrt w\,mb)$, with $\eta_0$ as in [paths §3](paths.md#3-scores-and-selection). This deletion is only an auxiliary estimate in the probability proof. **No eligibility rule depends on an optimal subset.**

For any retained anchor set $\mathcal A$, any point $y$ and $0\le t\le\delta/2$, choose $r$ dyadic comparable to $\sqrt{1+t}$, rounding down. Then
$$
        \sum_{a\in\mathcal A} k_t(y-a)
            \le C M_r
            \le CA\big((1+t)^{-5/4}+\rho s (1+t)^{-1/2}\big).
$$
Here anchors are counted with multiplicity. Indeed splitting the kernel at half-time and using the heat and excursion estimates gives $k_t(y-a)\le C r^{-3}e^{-c d(y,a)/r}$. Group the anchors by boxes of this scale and use the count ceilings and a summable exponential. Thus the sum of scores over retained anchors is at most
$$
 CuA\int_0^{\delta/2}
 \big((1+t)^{-5/4}+\rho s(1+t)^{-1/2}\big)n_{B'}(t)\,dt
$$
with a fixed enlargement $B'$ of volume at most $C_D s^3 b$ as in [paths §3](paths.md#3-scores-and-selection), including the score radius. The weight including $u$ integrates to at most $C(u+w s^2)\le C_K$. Normalize it to a probability measure and apply Jensen, stationarity and the new (4) as for the uniform time average. Choosing $H$ large now bounds the probability of at least $\eta_0 mb$ score failures among **all** the original short labels ending in the specified cells by $C\exp(-c\sqrt w\,mb)$, including the deletion probability. The reverse estimate is identical. Since $\sqrt w\,m\ge K^3/u$, the category argument still gives (8) with $q_{\rm cl}\to0$ uniformly. The dummy score has mean at most $w\delta/2$. Per-trajectory costs are still $Cu$ by integrability of the heat bound, so the restoration and locality proofs require no other change.

## 5. Final comparison

In the second moment calculation $m_a=N|a|/V\asymp m$ and $m_a m^{-2}|b|/V\le C/N$. The two squared norms for (15) in [the main proof](proof.md) are bounded by $C m^2Z_N/\rho$ and $C m^2 Z_N\mathbb P_{\rm cl}(E)^{1/2}/\rho$, respectively. Indeed $|a|,|b|\asymp m/\rho$, and the new (4) supplies the cell second moment. Since $m^2/(\rho NV)=M^{-2}$, (15) and the remaining summation apply with uniform constants. This proves the claimed extension.
