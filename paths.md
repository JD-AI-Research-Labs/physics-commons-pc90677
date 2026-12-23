# Slab controls with multiple occupancy

Use the [local bounds](local.md) and their notation. In particular $m=s^3$ and $u\delta$ is between $K^2$ and $4K^2$. The full inverse temperature is $\beta=1/\tau>2\delta$. We work on the periodic cubic lattice, in sup distances. This file supplies the path inputs for the [opening proof](proof.md). The marked-color method is adapted from [Goel v5, §4](https://github.com/david44hello/paper_bose-hubbard-condensation/blob/v5/paper/bose_hubbard_condensation_v5.tex). Only one kind of mark is needed here.

## 1. Closed paths and excursions

Take a labeled slab of duration $\delta$ with independent continuous-time walks of rate one to each neighbor and weight
$$
 \prod_{i<j}\exp\left(-u\int_0^\delta\mathbf1_{\{\omega_i(t)=\omega_j(t)\}}dt\right).
$$
Sum over starts and ends, close by the kernel for the remaining time with the bosonic projection and divide by $Z_N$. This is a probability law by the finite-matrix product formula and trace composition. Symmetric positions at each time have the Gibbs law. A path is long if its lift has sup diameter greater than $Ds$, with $D$ a large fixed integer. For $b$ specified cells let $J$ count such paths ending there. We claim
$$
                  \log\mathbb E_{\rm cl}e^J\le C e^{-cD^2}mb.       \tag{7}
$$
Here $c,C$ are independent of large $D$, with $u$ sufficiently small depending on $D$.

Write $k_t$ for the free heat kernel. It is at most $C(1+t)^{-3/2}$ up to time $\delta$ by the Fourier sum for $L\gg s$. On the infinite lattice the same bound follows by integration, and $k_\delta(x)\ge c_D s^{-3}$ for $|x|\le(D+10)s$ by the local central limit theorem. The latter follows by scaling frequencies by $1/s$ in Fourier inversion, with Gaussian domination from the lattice dispersion and uniform absolute error in the rescaled position. A walk up to time $\delta$ travels more than $hs/4$ from its start with probability at most $Ce^{-c h\min(h,s)}$ by the coordinate exponential martingales, using parameters of order $\min(1,h/s)$ with a small factor. Hence the free kernel for paths with diameter in $(hs,2hs]$, $h=2^jD$, is at most $Cs^{-3}e^{-c B_h}$, $B_h=h\min(h,s)$. Split at half time. One half has large excursion relative to its outer endpoint, and the other gives the heat bound, using reversibility.

For a marked path with end cell $Q$ and bin $h$ both endpoints are within $2hs$ of $Q$. On the neighborhood $\Omega_{Qh}$ of radius $(2h+3)s$ choose a multiplier $p_{Qh}$ equal to one up to $2hs$, tapering to zero over the next $s$ with Lipschitz bound $C/s$. Let $\Pi_{Qh}$ project on constants there. Use
$$
 g_h=\kappa B_h/\delta,\qquad \eta_h=e^{-\kappa B_h},\qquad
 H_{Qh}=(1-\Pi_{Qh})/\delta+g_h .
$$
For small fixed $\kappa$ and large $D$ the free bin kernel times $e-1$ with end in $Q$ is dominated entrywise by $\eta_h p_{Qh}\exp(-\delta H_{Qh})p_{Qh}$. Indeed the uniform refresh part has entries $(1-e^{-1})e^{-\kappa B_h}/|\Omega_{Qh}|$ and $|\Omega_{Qh}|\le C(h+3)^3m$. This comparison includes all lifts, even for wrapping boxes.

## 2. Paying for the marks

Here are details to ensure uniformity in $u$ and at very low temperature. First restrict to finitely many bins. Add a one-particle color for each $(Q,h)$ above. Keep the original Hamiltonian on the original particles and give the other colors only their respective one-body Hamiltonians $H_{Qh}$. Write $\mathcal H$ for this Hamiltonian on the enlarged symmetric $N$-particle space and
$$
 v f=(f,(\sqrt{\eta_h}p_{Qh}f)_{Q,h}),\quad
 \mathcal V=v^{\otimes N},\quad
 a(x)=\tfrac12\ln(1+\sum_{Q,h}\eta_h p_{Qh}(x)^2),\quad A=n_a .
$$
Use $a$ on all colors. Expanding the marked exponential as a product of one plus the mark and dropping interactions incident to marked labels gives entrywise domination of the tested slab by $\mathcal V^*e^{-\delta\mathcal H}\mathcal V$ on symmetric configurations. This follows first on labeled paths, then by permutation averaging. The map $e^{-A}\mathcal V$ is an isometry since multiplication intertwines and $\mathcal V^*\mathcal V=e^{2A}$ on the original space. Compose with the nonnegative outer kernel. Schatten Hölder with exponents $\beta/(\beta-\delta)$ and $p=\beta/\delta$ and compression by this isometry give
$$
 \mathbb E_{\rm cl} e^J
 \le\left(\frac{\operatorname{Tr}(e^A e^{-\delta\mathcal H} e^A)^p}{Z_N}\right)^{1/p}
$$
with $J$ temporarily counting the included bins.

Set $\Sigma=\sum_h(h+3)^3\eta_h\le C e^{-c'D^2}$ for $s\ge D$, by splitting at $s$. In the numerator one can use $\operatorname{Tr}\exp(-\beta\mathcal H')$ as an upper bound, where $\mathcal H'$ subtracts
$$
 W(x)=C\delta^{-1}\sum_{Q,h}\eta_h\mathbf1_{\Omega_{Qh}}(x)
 \quad\text{on original particles},\qquad
 w=C\Sigma/\delta\quad\text{on marked particles}.
$$
Indeed, for $Y_t=e^{(2t/\delta-1)A}e^{-t\mathcal H}e^A$ one has
$\tfrac12\partial_t\|Y_t f\|^2\le-\langle Y_t f,\mathcal H'Y_t f\rangle$. In the real part of the conjugated kinetic form the loss per edge of rate $q$ is bounded by $q(\cosh(a(x)-a(y))-1)$ times the sum of endpoint squares. Original edge increments are at most $Cs^{-1}\sum\eta_h\mathbf1_{\Omega_{Qh}}(x)$ by padding. This sum without $Cs^{-1}$ is $O(\Sigma)$ by counting possible centers. Marked total jump rates are at most $1/\delta$ and $\|a\|_\infty\le C\Sigma$. These estimates and the differentiated multiplier $2a/\delta$ give the claimed losses, additive in the particle labels. Apply the same norm inequality on each exterior power of the many-body space with the sum of copies of $\mathcal H'$. Since $Y_0=1$, the top $k$ log eigenvalues of the positive $Y_\delta$ have sum bounded by $-\delta$ times the sum of the $k$ lowest energies of $\mathcal H'$. Subtract $kz$, maximize over $k$ including zero, and integrate against $p^2e^{pz}dz$ to get the trace bound.

Choose $D$ large so $\|W\|_\infty\le u$, $g_h/2\ge w+C_Fu$ for every bin. By integrating the Gibbs mean of $W$ and using (1)–(2) of [the local estimates](local.md) on cell covers,
$$
 \log(Z_j^W/Z_N)\le C_F\beta u(N-j)+C\beta mb\Sigma/\delta
                  \qquad(0\le j\le N).
$$
In the symmetric direct sum each occupation vector occurs once. The $N-j$ marked particles pay the first cost and their $w$ from half their gaps. Removing their total-number constraint costs at most $2\sum_{Q,h}|\Omega_{Qh}|e^{-\beta g_h/2}$ in the logarithm by geometric summation over modes. This is $O(mb\Sigma)$ since $\beta\ge2\delta$. After the power $1/p$ this proves (7) by monotone convergence in the bins.

## 3. Scores and selection

Take $R=D+30$, $R_*=1000R$, and a small $\varepsilon$ as in the [opening proof](proof.md), of order $(1+R_*)^{-2}$. For a family of paths $\mathcal F$ define the start score at a site $a$ by
$$
 A^-(a;\mathcal F)=u\int_0^{\delta/2}\sum_{\omega\in\mathcal F}
 k_t(\omega(t)-a)\mathbf1_{\{d(\omega(t),a)\le 3Rs\}}\,dt .
$$
The end score $A^+$ uses the reversed family. Each individual trajectory contributes at most $Cu$ by the three-dimensional heat bound, regardless of occupancy, jumps or coincident endpoints.

Use all paths in scores, including the path being tested. A label with end in $Q$ is eligible if

- its lift has diameter at most $Ds$,
- the multiplicity at its start among all starts and at its end among all ends is at most $2J_0$,
- both respective scores are at most $H$.

Call a cell usable if its end count lies in $[b_-m,b_+m]$ and at least a $1-\varepsilon$ fraction is eligible. The stricter test uses the same counts, fraction $1-\varepsilon/2$ and scores at most $H/2$. For the symmetric **defect** test on actual paths, call a cell defective if its count is outside $[2b_-m,b_+m/2]$ or more than an $\varepsilon/4$ fraction fail eligibility with scores at threshold $H/2$. We choose $b_-$ small and $b_+$ large as in (6).

For every set of $b$ specified cells,
$$
 \mathbb P_{\rm cl}(\text{all defective})\le q_{\rm cl}^b,\qquad
                 q_{\rm cl}\longrightarrow0\quad(u\downarrow0).   \tag{8}
$$
Here is the choice of constants and proof. After (6), take $D$ large. The chance each specified cell has at least $\eta_0 m$ long labels is exponentially small in $mb$ by (7), with $\eta_0=\varepsilon b_-/20$, since exponential decay in $D^2$ beats the inverse polynomial. For short labels the starts lie in a fixed enlargement of the cells by $(D+2)s$. For either multiplicity failure, use (5) at the corresponding time on a union of grid cells covering this enlargement, of volume at most $C_D mb$ and at least $c mb$. Choose $J_0$ large with $\eta$ there smaller than $\eta_0/C_D$. The probability of at least $\eta_0 m$ such failures in every specified cell is at most $\exp(-c_D\sqrt u mb)$.

For the remaining labels with low multiplicities sum the start scores over all such labels in the specified cells. The sum is bounded by
$$
                   2J_0 u\int_0^{\delta/2} n_{B'}(t)\,dt
$$
by summing the heat kernel over distinct anchor sites. Here $B'$ is a union of cells covering a $(D+3R+3)s$ enlargement, of volume $\le C_D mb$. The reversed bound holds for end scores. The time average on a half slab has the exponential moment bound (4) with $B'$ in place of $B$ by Jensen and stationarity of symmetric positions. Since $u\delta\le4K^2$, choosing $H$ sufficiently large makes the probability of at least $\eta_0 m$ failures per specified cell at most $\exp(-c mb)$ for either score. Combine with (6). In a defective cell with ordinary count at least one of the five failure categories reaches $\eta_0 m$. Assign categories including high and low counts to the cells and take the largest subcollection, losing at most a factor seven in the exponent and $7^b$ in the prefactor. This proves (8) since $\sqrt u m\to\infty$.

For a uniform dummy site independent of the closed configuration, the average end score is at most $u\delta/2$ by summing the heat kernel and $N/V=1$. By increasing $H$ the rejection probability at threshold $H$ for two dummy sites is arbitrarily small. There is no dummy multiplicity condition.

## 4. Restoration of bridges

Use the cut that the path stays within $Rs$ of its lifted end. For displacement $\le(D+10)s$ and large $L$ this selects at most the nearest endpoint lift, since $L/s$ tends to infinity. The free bridge on this lift has cut probability at least $p_D>0$ uniformly for large $s$. For example, on the infinite lattice its rescaling by $s$ converges along any converging sequence of rescaled endpoints to the corresponding Brownian bridge of coordinate diffusivity 2. Finite-dimensional convergence follows by the local limit estimate, and tightness on each half by bounded density relative to the free walk there (use time reversal on the second half) and the walk invariance principle. The open tube of radius 5 around the straight segment has strictly positive limiting probability and is contained in the cut. Compactness of endpoint displacements gives the assertion.

Conditioned on this cut the bridge's first half law is dominated by $C_D$ times the free walk law, by the heat bounds and $p_D$. The second half has the same property from the end. On the first half the distance from the start is at most $(R+D+10)s<3Rs$. Thus if the two endpoint scores against a fixed background are at most $H$, the mean interaction action against that background under the cut bridge is at most $2C_D H$. Against **any one** further fixed path it is at most $C_D u$ by the same heat integral. Only $O_R(1)$ further selected paths can interact in the application, since each grid cell carries a bounded number of selected ends and the cuts localize them.

Apply Jensen to the free bridge conditioned on the cut, then multiply by the cut probability. The integral of the cut and interaction weights for an added row against the original probability bridge is at least $p_D e^{-C_D(1+H)}$. The same lower bound holds with any subset of these additional interactions. Consequently the normalized single-row law under those existing interactions and the cut is dominated by a fixed constant times the cut bridge law. Inserting a missing pair between such an integrated row and a frozen path thus costs a factor at least $1-Cu$ by $e^{-x}\ge1-x$. Conditioning on all other rows proves the same comparison inside a multirow integral. These insertions are applied to unconstrained cut integrals, with no conditioning on selection. The two estimates charge a bounded cost for a whole row and a vanishing cost for a pair.
