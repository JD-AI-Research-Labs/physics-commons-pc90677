# Local control at unit filling

Throughout we use the normalization and cell grid of the [proof](proof.md). The one-particle Laplacian has off-diagonal entries $-1$ on nearest-neighbor bonds and diagonal 6. The interaction on a configuration is $u\sum_x n_x(n_x-1)/2$. The temperature $\tau$ satisfies $0<\tau\le c_T u$ for a sufficiently small fixed $c_T>0$, the particle number is $N=V=L^3$, and $u$ is small. For fixed large $K$, let $n=\lfloor L\sqrt u/K\rfloor$, $s=L/n$, $m=s^3$ and $\delta=s^2$. We use sufficiently large $L$ after fixing $u$, so $K\le s\sqrt u\le2K$.

We follow the localization and Gibbs tilt arguments of [Goel v5, §4](https://github.com/david44hello/paper_bose-hubbard-condensation/blob/v5/paper/bose_hubbard_condensation_v5.tex). Their dilute hypotheses are replaced throughout. Here $u$ controls the interaction, the cost of adding a particle and the scale of a density fluctuation. Cell populations are of order $u^{-3/2}$. High site multiplicity replaces proximity to another particle as the obstruction at a bridge endpoint.

## 1. Canonical energy estimates

Write $F_j^W$ for the canonical free energy at particle number $j$ with extra potential $-\sum_x W(x)n_x$, $F_j=F_j^0$. With constants independent of $u,V,\tau$,
$$
 F_N\ge c u N,\qquad F_{N+k}\ge F_N+c u k\quad(k\ge0),\qquad
 F_j^W-F_{j-1}^W\le C_F u\quad(1\le j\le 2V,\ 0\le W\le u).       \tag{1}
$$

To see the first assertion, partition the torus into boxes of side lengths two or three. On two distinguished particles in one box the sum of their Neumann kinetic energies plus the coincidence indicator has a strictly positive bottom. Its kernel would require a constant vanishing on the diagonal, and there are only finitely many box shapes. Pair off labels in each occupied box in the sectors specified by which box contains each label, dropping interbox kinetic edges and all unused interactions. This gives a lower bound $cuN$, even with half the kinetic energy reserved, since there are at most $V/8$ boxes and $u\le1$. For entropy we use the elementary dimension estimate on $i$ symmetric particles supported on $d$ sites,
$$
 S\le\log\binom{d+i-1}{i}\le (i+d)\log 2 .
$$
Thus the entropy cost for $N$ is at most $2c_T u N\log 2$, which can be absorbed. The free energy per particle is nondecreasing. In a symmetric state strong subadditivity on overlapping label sets makes the marginal entropies concave in the number of labels, starting at zero. Deleting a label keeps kinetic energy per particle, reduces interaction per particle and cannot reduce entropy per particle. Apply the variational principle to the resulting marginal. This proves the second assertion.

For the third assertion use a heat-weighted creation operator estimate. Write $K_1=-\Delta$, $K_{\rm tot}=d\Gamma(K_1)$, $Q=e^{-K_1/u}$ and $h=\operatorname{Tr}Q\asymp V u^{3/2}$ for sufficiently large $L$. The trace estimate follows from the quadratic dispersion on the frequency cube, and also holds at twice the heat time or half of it. Put $i=j-1$, and take expectations in the old Gibbs state of $i$ particles and potential $-W$. Denote the full number-preserving Hamiltonian with this potential by $\mathcal H$. We have
$$
 \langle K_{\rm tot}\rangle+u\sum_x\langle n_x^2\rangle
 \le C u(i+h).
$$
Indeed the uniform product trial costs at most $ui(i-1)/(2V)$. For the lower bound on the functional, the free grand partition sum with kinetic coefficient $1/2$ and fugacity $e^{-1}$ gives
$$
 \tfrac12\langle K_{\rm tot}\rangle-\tau S\ge
 -\tau i-C\tau\operatorname{Tr}e^{-K_1/(2\tau)}\ge -u i-Cu h
$$
by the geometric sums over modes and $\tau\le u$. Use $W\le u$ and retain the other half of the kinetic energy.

Let $a_k$ denote the annihilator of the plane wave of energy $\lambda_k$, and $q_k=e^{-\lambda_k/u}$. Define
$$
 D=\sum_k q_k\langle a_k a_k^\dagger\rangle=h+\langle d\Gamma(Q)\rangle,\qquad
 A_1=\sum_k q_k\langle a_k[\mathcal H,a_k^\dagger]\rangle.
$$
Then $D\ge c(h+j)$, since $h\ge1$ and for $i\ge h$ Jensen on the normalized populations gives $\langle d\Gamma(Q)\rangle\ge i\exp(-\langle K_{\rm tot}\rangle/(iu))$. Also $A_1\le C u(h+j)$. The kinetic part uses $\lambda_k q_k\le C u e^{-\lambda_k/(2u)}$. The potential part has absolute value at most $u(h+i)$ by the trace term and $\|WQ\|\le u$. With site annihilators $a_x$, the interaction part is
$$
 u\sum_x\left\langle (a_x^2)^\dagger a_x a(Q\delta_x)+2Q_{xx}n_x\right\rangle .
$$
This follows by commuting $a(Q\delta_x)$ past $a_x^\dagger n_x$. The heat matrix is nonnegative and doubly stochastic, so
$$
 \sum_x\langle (a_x a(Q\delta_x))^\dagger a_x a(Q\delta_x)\rangle
 \le\sum_{x,y}Q_{xy}\langle n_x n_y\rangle\le\sum_x\langle n_x^2\rangle .
$$
Use convexity of the squared norm for the first inequality and the arithmetic mean of the squares for the second. Cauchy–Schwarz proves the asserted bound on the interaction part.

Finally in consecutive energy eigenbases use weights $q_k e^{-E_\alpha/\tau}|\langle\gamma|a_k^\dagger|\alpha\rangle|^2/(Z_i^W D)$, with $\alpha$ in sector $i$ and $\gamma$ in sector $j$. Their mean energy increment is $A_1/D$. The average of the exponential of minus the increment over $\tau$ is at most $j Z_j^W/(D Z_i^W)$ since $d\Gamma(Q)\le j$ on the new sector. By Jensen this ratio is at least $\exp(-A_1/(\tau D))$, proving (1) with a uniform constant for $\tau\le c_Tu$.

## 2. A local bound with a quadratic term

For a union $B$ of $b\ge1$ grid cells put $\varphi(x)=\exp(-d_\infty(x,B)/s)$, using periodic distance. For a state $\sigma$ of $j\le N$ particles write $\mathcal F^W(\sigma)$ for the free energy functional and $n_p=\sum p(x)n_x$. For $0\le W\le u$, any fixed $A>0$ and small $u$ we have
$$
 \mathcal F^W(\sigma)-F_j^W\ \ge\
 Au\langle n_\varphi\rangle_\sigma+
 c u\Big\langle\sum_{x\in B}n_x^2\Big\rangle_\sigma-C_A u |B| .   \tag{2}
$$

Use a one-particle isometry $f\mapsto(pf,qf)$ with $p^2+q^2=1$. Apply its tensor power, dephase by the number $i$ of labels in the first color and take the two conditional marginals. With weights $w_i$ of the sectors, the original functional dominates the average of the two marginal functionals minus $\tau H(w)$ and the localization cost
$$
 \langle n_E\rangle_\sigma,\qquad
 E(x)=\tfrac12\sum_{y\sim x}\big((p(x)-p(y))^2+(q(x)-q(y))^2\big).
$$
Indeed dephasing increases entropy, subadditivity bounds each sector entropy, cross interactions are nonnegative and expansion of the edge forms gives the cost. Also $H(w)\le C(1+\sum i w_i)$ by comparison with geometric weights, and $\sum i w_i=\langle n_{p^2}\rangle$.

Take $p=1$ up to distance $hs$ from $B$, cosine taper to zero over the next $s$ and use the complementary sine for $q$. Its first support has size at most $C(h+4)^3|B|$. In the first color retain $u\sum n_x^2/4$ and use the remaining quadratic term to bound the energy below by any fixed multiple of $ui$ minus a corresponding constant times $u$ times the support size. This absorbs $W$, entropy by the dimension estimate, sector entropy in the average and the loss $C_F ui$ from (1) on the other color. On $B$ the first color has exactly the original occupations in distribution after averaging. Integrate in $h\ge0$ against $e^{-h}dh$. The averaged $p^2$ dominates $\varphi$, while the averaged $E$ is at most $Cs^{-2}\varphi$ by the taper and unit edge length. Since $s^{-2}\le u$, this proves (2). In particular the Gibbs mean of $n_B$ at any such $j,W$ is at most $C |B|$.

## 3. Tilt and upper tails

Write $\Gamma$ for the $N$-particle Gibbs state at $W=0$. For a symmetric real position function $G$ of bounded increments under one jump, set $g=e^G$, $M=\operatorname{Tr}\Gamma g^2$, $\sigma_g=g\Gamma g/M$ and let $\mathbb E_g$ denote its position average. Then
$$
 \mathcal F^0(\sigma_g)-F_N
 \le C\mathbb E_g\sum_{X'\sim X}(G(X')-G(X))^2
       +\tau(2\mathbb E_g G-\ln M).                              \tag{3}
$$
The sum moves one label by one step. To check this, $\omega=\Gamma^{1/2}g^2\Gamma^{1/2}/M$ has the same spectrum as $\sigma_g$. The energy difference times $M$ equals the sum over unordered configuration edges of $\operatorname{Re}\Gamma(X,X')(g(X)-g(X'))^2$, by commuting the Hamiltonian with $\Gamma$ on the labeled space with the symmetric projector included. Bound the matrix element by the geometric mean of the two diagonals, and the squared difference by $C g(X)g(X')(G(X)-G(X'))^2$. The arithmetic mean then gives the first term. The relative entropy of $\omega$ to $\Gamma$ is bounded by the relative entropy of the two position laws by preparing the same normalized vectors $\Gamma^{1/2}|X\rangle/\sqrt{\Gamma(X,X)}$ from those laws. This gives the second term.

Write $\mathbb P$ for the original position law. The following consequences hold for arbitrary specified unions $B$:
$$
 \log\mathbb E e^{2\lambda n_\varphi}\le C\lambda |B|
                     \quad(0\le\lambda\le1),                    \tag{4}
$$
$$
 \mathbb P\Big(\sum_{x\in B} n_x\mathbf1_{\{n_x>2J_0\}}>\eta |B|\Big)
    \le e^{-c_\eta\sqrt u |B|}                                  \tag{5}
$$
for any fixed $\eta>0$ and sufficiently large fixed integer $J_0=J_0(\eta)$. For (4) put $G=\lambda n_\varphi$. The edge cost is at most $Cs^{-2}\mathbb E_g n_\varphi$, and $\ln M\ge0$. Use (2) with large $A$ and integrate $\partial_\lambda\ln M=2\mathbb E_g n_\varphi$. In particular $\mathbb E n_Q^2\le C m^2$ for a cell $Q$ by tail integration.

For (5) let $G=\lambda\sum_{x\in B}(n_x-J_0)_+$, $0\le\lambda\le\sqrt u$. The edge cost is bounded by $Cu\mathbb E_g n_\varphi$ since only jumps meeting $B$ matter. Using (2) and (3) gives $\mathbb E_g\sum_{x\in B} n_x^2\le C|B|$ uniformly in $J_0$. Thus $\ln M\le 2C\lambda |B|/J_0$ by integration. A site with $n_x>2J_0$ contributes at least $n_x/2$ to the sum of positive parts. Exponential Markov at $\lambda=\sqrt u$ proves (5).

## 4. Lower tail

There are constants $b_->0$ small and $b_+$ large, for $K$ sufficiently large and fixed, such that
$$
 \mathbb P(n_Q<2b_-m\ \text{for all }Q\subset B)
 +\mathbb P(n_Q>b_+m/2\ \text{for all }Q\subset B)
 \le C e^{-c m b}.                                             \tag{6}
$$
The upper tail follows from (4). For the lower tail take disjoint cosine masks $p$ on the test cells equal to one within $s/4$ of their centers and zero beyond $s/3$, using a sine complement. Let $0\le\psi\le1$ equal one on these supports and their nearest neighbors, vanishing outside the concentric cubes of radius $5s/12$. Use the square of a $C/s$-Lipschitz cutoff. Then $E\le Cs^{-2}\psi$ and
$\sum_{y\sim x}|\psi(x)-\psi(y)|^2\le Cs^{-2}(\psi(x)+s^{-2}\mathbf1_B(x))$.

In the second color insert $k=\lfloor\eta |B|\rfloor$ particles in the normalized equal superposition of disjoint smooth lattice bumps of radius $s/8$ in the cells, each individually normalized. Its sup norm squared is at most $C/|B|$ and its kinetic energy at most $C/s^2$ by scaling a fixed smooth bump. Use the pure symmetric product. The second color vanishes there, so insertion preserves entropy under the Fock tensor decomposition on disjoint supports. The cost is at most $C k/s^2+Cu k^2/|B|$, including all on-site pairs. Thus the original second-color functional in sector $i$ is at least
$$
 F_{N-i+k}-Ck/s^2-Cu k^2/|B|\ge
 F_N+cuk-C_Fui-Ck/s^2-Cu k^2/|B|
$$
by (1). Choose $\eta$ small, then $K$ large and finally $c_T$ small enough to absorb the entropy cost $C\tau |B|$ into the insertion gain. Applying the dimension bound in the first color and the sector entropy bound gives
$$
 \mathcal F^0(\sigma)-F_N\ge c'u |B|-C u\langle n_\psi\rangle_\sigma .
$$
Use a sufficiently small fixed proportion of (2) in this inequality to retain half the positive constant and gain a positive multiple of $u\langle n_B\rangle$. Now use (3) with $G=-\lambda n_\psi$, $0\le\lambda\le1$. The extra positive term absorbs $Cs^{-4}\mathbb E_g n_B$. For $f(\lambda)=-\ln M$ this gives
$Cu f'(\lambda)+\tau f(\lambda)\ge c'' u |B|$, since $f'=2\mathbb E_g n_\psi$. Thus $f(1)\ge c'''|B|$ by integration, using $\tau/u\le1$. On the shortage event $n_\psi\le2b_- m b$, proving (6) by choosing $b_-$ small. All statements apply uniformly for sufficiently large $L$ and arbitrarily small positive temperature in the indicated range.
