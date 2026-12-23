# Arbitrary repulsion at low filling

This note gives a second extension. It uses [Dave Goel, v5, §§4–6](https://github.com/david44hello/paper_bose-hubbard-condensation/blob/v5/paper/bose_hubbard_condensation_v5.tex), denoted by G, including the contact avoidance and second moment estimates there. We take those parts of the preprint as inputs. We modify the proof of G's Theorem A at the two places where a logarithmic temperature loss occurs and check the remaining uses of small temperature. This extension has a separate dependency on G's dilute estimates. The [unit-filling proof](proof.md) does not require these estimates.

Use hopping units as in [the main proof](proof.md), in particular $u=U/t$ and $\tau=T/t$. Let the exact filling be $\rho=N/V$, $V=L^3$, with periodic boundary conditions.

**Proposition.** Given any $a>0$, there are $\rho_a,c_a,b_a>0$ such that
$$
 \frac{\langle b_0^\dagger b_0\rangle}{N}\ge b_a
 \quad (0<\rho\le\rho_a,\quad a\le u\le\infty,\quad 0\le\tau\le c_a\rho)
$$
for all sufficiently large $L$ depending on $\rho,a$. Here $u=\infty$ means the restriction of the kinetic Hamiltonian to configurations with all positions distinct, and the observable is compressed to this subspace as well.

Together with [the weak-coupling argument](dilute.md) this gives absolute constants $\rho_0,c,b>0$ for the same conclusion at $0<\rho\le\rho_0$, **all** $0<u\le\infty$ and $0\le\tau\le c\min(1,u)\rho$, allowing the size threshold to depend on $u,\rho$. Indeed use the weak-coupling threshold at upper density one, decreased to at most one, as the fixed $a$ here and take minima of the constants. Neither argument reaches the ideal-gas temperature scale of order $\rho^{2/3}$.

## 1. Inserting a particle on a vacant site

First take finite $u\ge a$ and $0<\tau\le\rho$. We need G's canonical increment estimate only with potential $-W$, $0\le W\le\rho$, and prove
$$
 F_j^W-F_{j-1}^W\le C_a\rho\qquad (1\le j\le4\rho V).             \tag{R1}
$$
This avoids a cost proportional to $\tau\log(1/\rho)$ for distinguishing a new particle. The local creator below can be used directly on symmetric states.

Write $i=j-1$, $\mathcal H=d\Gamma(K_1)+u\sum_x n_x(n_x-1)/2-n_W$, $K_1=-\Delta$, $K_{\rm tot}=d\Gamma(K_1)$. Write $\langle\cdot\rangle$ for the old $i$-particle Gibbs state. Put $Q=e^{-K_1/\rho}$, $h=\operatorname{Tr}Q\asymp V\rho^{3/2}$, as in [local §1](local.md#1-canonical-energy-estimates). Then
$$
 \langle K_{\rm tot}\rangle+u\sum_x\langle n_x(n_x-1)\rangle
       \le C\rho(i+h).                                            \tag{R2}
$$
Indeed, a constant wave function on distinct tuples, extended by zero, has cost at most $6i(i-1)/(V-i+1)$, by the conditional chance that a neighbor site is occupied, or by counting outgoing forbidden edges. Use the entropy bound with half the kinetic energy as in local §1. The factor of two on the interaction is absorbed in $C$. All constants below may depend on $a$.

Two consequences of (R2) are
$$
 \sum_{x,z:\ z\sim x}\langle n_x n_z\rangle
 +\sum_{x,y}Q_{xy}\langle n_x n_y\rangle\le C_a\rho(i+h).          \tag{R3}
$$
For the first sum use (D1) of [the dilute proof](dilute.md) with coupling $\min(1,a)$ on translates of a cube of side two. Each kinetic edge or interaction is used a bounded number of times, and the factorial moment of each box counts all distinct-site pairs in it. For the second sum repeat (D4) at scale $s\asymp\rho^{-1/2}$, again using the smaller coupling in (D1). Explicitly the heat bound and the decay in grid-cell distance give a bound $C s^{-3}\sum_B\langle n_B^2\rangle$. The factorial part is controlled by (D1) and (R2), and the rest by $s^{-3}i\le C\rho i$.

For the site projections $P_{r,x}=\mathbf1_{n_x=r}$ put
$$
 B_x^\dagger=a_x^\dagger P_{0,x},\qquad B_x=P_{0,x}a_x .
$$
Thus $B_x^\dagger$ takes zero to one and vanishes on all other occupations. Let $B_k$ be the corresponding unitary Fourier combinations, $q_k=e^{-\lambda_k/\rho}$ with $\lambda_k$ the one-body kinetic energies. Define
$$
 D=\sum_k q_k\langle B_k B_k^\dagger\rangle,\qquad
 A_1=\sum_k q_k\langle B_k[\mathcal H,B_k^\dagger]\rangle .
$$
We will show $D\ge c_a(h+j)$ and $A_1\le C_a\rho(h+j)$.

For the first estimate,
$$
 D=\sum_k q_k\langle B_k^\dagger B_k\rangle+
 (h/V)\sum_x\langle P_{0,x}-P_{1,x}\rangle .
$$
The second term is at least $h(1-2i/V)$. For $i\ge h$ the corresponding ordinary annihilators have weighted squared norm $\sum q_k\langle a_k^\dagger a_k\rangle\ge c i$ by Jensen and (R2). The weighted squared norm of their difference from $B_k$ is at most the unweighted one, equal to $\sum_x\langle n_x\mathbf1_{n_x\ge2}\rangle\le C_a\rho(i+h)$. The triangle inequality and small $\rho$ give the claimed bound in both regimes since $h\ge1$.

The interaction commutes with $B_x^\dagger$. The remaining commutator is exactly
$$
 [\mathcal H,B_x^\dagger]=(6-W(x))B_x^\dagger-
 \sum_{z\sim x}\left[a_z^\dagger(P_{0,x}-P_{1,x})
                  +(a_x^\dagger)^2 P_{0,x} a_z\right].           \tag{R4}
$$
It follows by applying the on-site matrices. In the occupation basis every entry of the Gibbs density matrix is nonnegative, by the sign of the hopping and the exponential product formula. Also $Q_{xy}\ge0$. Thus in the sum of (R4) paired on the left with $Q_{xy}B_y$ we can drop the negative terms involving $W$, $(a_x^\dagger)^2P_{0,x}a_z$ and, after splitting off $-a_z^\dagger$, the term $-(a_z^\dagger-B_z^\dagger)$. These three discarded operators have nonpositive entries including their signs. This leaves the kinetic sum with $B$ and a correction:
$$
 A_1\le\sum_k\lambda_k q_k\langle B_k B_k^\dagger\rangle+
 \sum_{x,y}\sum_{z\sim x} Q_{xy}\langle B_y a_z^\dagger R_x\rangle ,
 \qquad R_x=1-P_{0,x}+P_{1,x}.
$$
Here the sum ranges over $x$, its six neighbors $z$ and all $y$. The kinetic part is $O(\rho(h+i))$ since $\lambda_k q_k\le C\rho e^{-\lambda_k/(2\rho)}$, the commutator contribution is bounded by the doubled-scale trace and $\sum B_x^\dagger B_x\le i$ in the old sector.

For $y$ distinct from $x,z$ commute $a_z^\dagger$ to the left. The expectation is at most
$$
 \tfrac12\langle R_x(n_z+B_y^\dagger B_y)\rangle
 \le\langle n_x n_z+n_x n_y\rangle
$$
by $0\le R_x\le2n_x$. This is summable as required by (R3) and stochasticity of $Q$. For $y=z$ use $B_z a_z^\dagger=P_{0,z}$, giving a bound $2\langle n_x\rangle$. For $y=x$ use $B_xR_x=2B_x$, giving at most $\langle n_z+n_x\rangle$. Both exceptions cost at most $C(h/V)i$ in total, since $Q_{xy}\le h/V$. This proves the estimate for $A_1$.

Apply the spectral Jensen argument of local §1 with these creators. On the new sector
$\sum_k q_k B_k^\dagger B_k\le\sum_x P_{1,x}\le j$.
Hence
$$
 e^{-A_1/(\tau D)}\le \frac{jZ_j^W}{D Z_i^W}.
$$
Since $D/j$ is bounded below and $\tau\le\rho$, this gives (R1), uniformly in the strength of the repulsion.

## 2. Temperature in the local estimates of G

Here we give the changes to G, using the exact density as its reference density. In §4.1 retain the energy lower bound in the canonical free energies lemma, using the fixed lower coupling $a$ for the two-label box estimate. The entropy cost there is at most $C\tau N+C\tau V(V^{-1}+\tau^{3/2})$ by (D2). At $\tau\le c_a\rho$ the first term can be made smaller than any prescribed fraction of the positive energy bound of order $\rho N$. The rest is $o(\rho N)$ for small density and large volume. Free-energy monotonicity is unchanged. For the upper increment use (R1). In §4.2 all uses have $W\le\rho$, and this also holds for the interpolation in §4.3.

In the first-color localization of §4.2 the number and sector-entropy costs of order $\tau i$ are bounded by $C\rho i$, absorbed in the choice of the large density multiplier. The other costs are bounded by $C\tau+C\tau^{5/2}(h'+4)^3|B|$ for mask radius $h's$, as there. Both are negligible against $\rho^2(h'+4)^3|B|$ since $|B|\ge c s^3$ and $s\asymp K/\sqrt\rho$. In the lower-tail proof keep the distinct-position insertion of G. The term $C\tau i$ is charged to the negative local number term, and the same two negligible costs are absorbed into the insertion gain. The differential inequality for $-\log M_g$ uses only that $\tau/\rho$ is bounded. The spatial isolation test keeps the same constants after decreasing $c_a$ if necessary.

## 3. Temperature in the marked trace of G

In §4.3 of G keep the three markings, cutoffs, multipliers and gaps. Change **every** marked operator on its torus box $\Omega_{Q,h}$ to
$$
 K_{\Omega_{Q,h}}+\delta^{-1}(1-\Pi_{Q,h})+g_h
$$
with $K_\Omega$ the Neumann lattice Laplacian. This is the change used in [dilute §3](dilute.md#3-position-and-path-tests). The semigroup still dominates the same uniform refresh kernel because the Laplacian preserves constants and its heat kernel is nonnegative. The extra kinetic jumps contribute at most $C\Sigma/\delta$ in the tilted comparison by the original edge increment bound. Thus the loss on marks is at most $C\Sigma/\delta$ with an enlarged constant, and $W\le\rho$ is obtained by the same bin choices.

Take $c_a$ small enough after fixing $K$ so $\beta/\delta\ge4$. Each mark still pays the number change and tilt loss from half its gap. The logarithm of its unrestricted bosonic partition function for the remaining energy is at most
$$
 2e^{-\beta g_h/2}\operatorname{Tr}e^{-\beta K_{\Omega_{Q,h}}}
 \le C (B_0+h+4)^3 e^{-\kappa B_h},
$$
where $g_h=\kappa B_h/\delta$ and $B_0,h,B_h$ are G's neighborhood and bin parameters. Indeed $e^{-\beta g_h/2}\le1/2$ at the chosen gap, so use the geometric sums over the modes. The heat trace is bounded by the product of $C(1+\ell/\sqrt\beta)$ for side lengths $\ell\le C(B_0+h+4)s$, by the cosine or periodic spectrum. Summing and taking the trace power gives at most $Cb\Sigma$ in the logarithm for $b$ tested cells. This suffices for G's $Cmb\Sigma$ since $m=\rho s^3$ is large. The original-color contribution still has that latter bound by (R1) and the local mean estimate. This proves the required closed-slab visitor bounds throughout the enlarged temperature range.

## 4. Completion and scope

With these estimates the hypotheses used in G §§4.4–4.6 and 5 are unchanged. In detail the isolation, occupation and visitor probabilities are the same bounds, and the remainder of the local test and survival estimates concern a slab of fixed duration $\delta$ at each density. G's transfer to an open slab requires $\beta\ge2\delta$. Its comparisons of bridge integrals, selection probabilities and summation over paths then use only those bounds and the geometric input. Use the order of choices in G §6, step (5) with the heat trace just proved in place of its use of $\log(1/\rho)$. Thus the accepted mass stays bounded below and the second moment stays bounded above uniformly for $u\ge a$. Cauchy–Schwarz gives the proposition at positive temperature and finite $u$.

At fixed finite volume the hard-core limit first projects out repeated occupations by the positive gap of the interaction on their span. For instance the eigenvalues on the penalized subspace diverge by the min–max principle, and the bounded-energy eigenvectors have vanishing component there, with the limiting operator equal to the compressed kinetic matrix. This yields the hard-core Gibbs state at each positive temperature. At finite $u$ and at hard core the hopping on allowed unlabeled configurations is connected at these fillings. Perron–Frobenius and the limit $\tau\downarrow0$ give the asserted ground-state bound.

The new step for strong repulsion is the uniform canonical increment at temperature proportional to filling, together with the marked heat trace. The proof does not independently establish G's estimates on avoidance by conditioned bridges. A change to those inputs would require their use here to be revisited.
