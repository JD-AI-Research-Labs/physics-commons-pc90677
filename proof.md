# From local estimates to canonical condensation at unit filling

## 1. Statement and normalization

On the periodic cubic lattice of side $L$ let $V=L^3$, $N=V$. Divide the original Hamiltonian by the hopping $t$ and add $6N$. The resulting Hamiltonian on the symmetric subspace of the labeled tensor product is
$$
          \mathcal H_N=\sum_{i=1}^N(-\Delta_i)
                        +u\sum_{i<j}\mathbf1_{\{x_i=x_j\}},
 \qquad u=U/t,\qquad \tau=T/t,\qquad \beta=1/\tau .
$$
Here $T$ is physical temperature in energy units. The number of ordered nearest-neighbor hops per site is six. With $u_0$ the normalized constant orbital write
$q_0=N^{-1}\langle a^\dagger(u_0)a(u_0)\rangle$. This is precisely the condensate density in the question at unit filling.

**Theorem.** There are absolute constants $u_*,c_T,c_*>0$ such that for every $0<u\le u_*$ and every sufficiently large $L$ depending on $u$,
$$
                     q_0\ge c_* \qquad(0\le\tau\le c_Tu).
$$
All local Hilbert spaces are unrestricted. For the finite calculations the sector constraint itself makes the space finite.

We adapt the opening and cross comparison of [OpenAI, §§8–10](https://github.com/openai/math/blob/main/preprints/A-density-uniform-condensate-bound-for-dilute-Bose-gases-September-27-2026/paper.pdf) (O) and its lattice version [Goel v5, §5](https://github.com/david44hello/paper_bose-hubbard-condensation/blob/v5/paper/bose_hubbard_condensation_v5.tex) (G). The gas-independent route lemmas of O are used as mathematical inputs. The local estimates in [local.md](local.md) and [paths.md](paths.md) replace the dilute-gas assumptions and the hard-core endpoint restrictions. We detail how they enter, in particular the effect of replacing paths on the selection probabilities.

## 2. Scales and route inputs

For $0<\tau\le c_Tu$ take $n=\lfloor L\sqrt u/K\rfloor$, $s=L/n$, $M=n^3$, $m=N/M=s^3$ and $\delta=s^2$. Grid cells have boundaries $\lfloor is\rfloor$ in each coordinate. Their sizes are $(1+O(1/s))m$. Use torus sup distances, in cell units for cells. We take $K$ large by [local (6)](local.md), $c_T$ sufficiently small for those estimates and $4K^2c_T<1/2$. Thus $\beta>2\delta$. We can use a slab of duration $\delta$ with an outer kernel of duration $\beta-\delta$.

Here are the purely geometric inputs of O, Lemmas 8.1 and 8.2. For all large $n$, at least a fixed fraction $\upsilon>0$ of ordered cell pairs $(a,b)$ are admissible, with distinct endpoints. For each such pair O constructs a law of nearest-neighbor skeletons from $a$ to $b$. For two independent samples $\gamma,\gamma'$ let $J_0$ count occurrences on either within $R_*$ of the other, in both directions. Let $S_B=\sum_{z\in\gamma}\exp(-d(z,\gamma')/B)$. Uniformly in pairs and $n$,
$$
 \mathbb E e^{\alpha J_0}\le C,\quad \alpha=c_{\rm hit}/(1+R_*)^2,\qquad
 \mathbb E e^{\xi(B)S_B}\le C_B\quad(B>0),                       \tag{9}
$$
where $c_{\rm hit},\xi(B)>0$. Decrease $c_{\rm hit}$ so that $\alpha\le1$. Use $R_*=1000R$, $R=D+30$, $\varepsilon=\alpha/20$, choosing $D$ sufficiently large and then $J_0$ of the site cap in [paths.md](paths.md) and $H$ as specified there. In this file we call that cap $2J_{\rm site}$ to distinguish it from the encounter count.

Given a set of bad cells, reject if a nearest-neighbor component has size at least $n/4$ or an endpoint lies in a component with its holes filled. Otherwise O's deterministic detour and loop erasure returns a simple path with sup steps of one through good cells. Its vertices are skeleton vertices or exterior neighbors of a bad component hit by the skeleton, at most six detour vertices per cell of that component. Removing any whole components missed by the accepted skeleton preserves acceptance and the output path. We use exactly these properties.

Use unusable cells of [paths §3](paths.md) as bad cells. By (8) the probability of geometric rejection for given endpoints is bounded by
$$
        M(Cq_{\rm cl})^{\lceil n/4\rceil}
           + C\sum_{k\ge1}(k+1)^3(Cq_{\rm cl})^k .
$$
Indeed connected sets containing a root are bounded in number by $C^k$ by tree walks, large sets contain connected subsets of the threshold size, and a filled small component lies in its lifted bounding box. The bound is small for small $u$ and large $n$.

## 3. Opening the trace

Write $S,Y$ for slab starts and outer ends. Keep the same symmetric closing kernel from $Y$ to $S$, divided by $Z_N$, in all measures. For a finite positive measure $\mu$, choose a label $i_0$ with weight $1/N$ and replace its **inner** end by a uniform site $z$ with weight $1/V$, leaving $Y$ unchanged. Sum over all $S,Y$ and use the interacting slab kernel to these inner ends. Add a dummy site $x$ uniformly in the cell $a$ of $Y_{i_0}$. Its total conditional mass is one. The mass of $\mu$ is $q_0$, since the replacement inserts the constant-orbital projection in that slot, averaged over slots.

Construct a second measure $\nu$ starting with the closed probability law $C$ of [paths §1](paths.md) and two independent uniform sites $x,z$ in the full torus. Denote their cells by $a,b$. Require admissibility and successful adaptation of a skeleton. Also require the two dummy end scores in $C$ to be at most $H$. By (8), the rejection estimate and the uniform-site bound of [paths §3](paths.md), its accepted mass is at least $\upsilon/2$ after increasing $H$ and taking $u$ small, $L$ large. Here the pair probabilities are $(1+O(1/s))/M^2$.

Along the adapted path choose one eligible label independently and uniformly at each cell according to its outer end. This gives an ordered tuple $I$ with first label $i_0$. Write $h_\gamma(C,I)$ for the product of selection probabilities, including acceptance and path indicators. Replace the starts by $p_I S$, where each label on the tuple receives the cyclic predecessor's start. Replace the inner end of $i_0$ by $z$. Resample the tuple paths from their interacting conditional measure with these endpoints, on the cuts of [paths §4](paths.md), keeping all other paths fixed. The displacements are at most $(D+10)s$ by the short-path condition and adjacency, including the last start moved to the first label ending at $z$. Every proposal integral is positive.

For any state $X$ let $dW_I^X$ be the product of unnormalized free bridge measures on $I$ times each interaction weight touching $I$ once, with complement paths fixed. Write $c_I^X$ for the cut indicator and $Z_I(X)=\int c_I^X dW_I^X$. The density at an open state $O$ is
$$
 f(O)=\frac{d\nu}{d\mu}(O)
 =m_a\mathbb E_\gamma
 \sum_{I:\ {\rm first}(I)=i_0}\frac{c_I^O}{Z_I(O)}
                    \int h_\gamma(\widehat C,I)dW_I^{\widehat C},
 \qquad m_a=N|a|/V ,                                             \tag{10}
$$
with inverse starts $p_I^{-1}S^O$, inner ends $Y$ and the same complement for $\widehat C$. Omit terms without an accepted witness. This follows by the permutation change of variables, invariance of the closing kernel under start permutation and cancellation of the resampling weights with those of $\mu$. The two site weights and first-label weight leave the factor $N|a|/V$. Coincident sites give no factorials since the change is on labeled tuples.

We prove $\int f^2d\mu\le C$ independently of volume, temperature and small $u$. This implies $q_0\ge\upsilon^2/(4C)$ by Cauchy–Schwarz.

## 4. Comparing two paths

Evaluate $\int f d\nu$. Let $I'$ on $P'$ for skeleton $\gamma'$ produce $O$ from $C$. Let $I$ on $P$ for the independent skeleton $\gamma$ be used in (10). Both start with $i_0$. Let $e$ be the last label of $I$. With outer ends $Y$ fixed throughout, the assignments are

| State | Starts | Inner ends |
|---|---|---|
| $C$ | $S$ | $Y$ |
| $O$ | $p_{I'} S$ | $Y$ with slot $i_0$ changed to $z$ |
| $\widehat C$ | $p_I^{-1}p_{I'} S$ | $Y$ |
| reverse $B$ | $p_I^{-1} S$ | $Y$ with slot $e$ changed to $x$ |

Partition the slots by
$$
 h=I\cap I',\quad d=h\cup\operatorname{pred}_I(h),\quad
 j=I\setminus d,\quad l=I'\setminus h,\quad \mathcal L=(I\cup I')^c .
$$
Thus $e\in d$ and $|d|\le2|h|$. Let $J$ count near occurrences on the two paths as in (9). With common sums, closing kernel and site factors suppressed, the integrand is
$$
 dW(C)\,h_{\gamma'}(C,I')\,
 \frac{c_{I'}^O\,dW_{I'}^O}{Z_{I'}(O)}
 \frac{c_I^O}{Z_I(O)}\, dW_I^{\widehat C}\, h_\gamma(\widehat C,I),
                                                                    \tag{11}
$$
where $dW(C)$ is the full interacting slab measure.

On nonzero contributions all selected paths in all witnesses and $O$ are on their cuts by selection or resampling. Every selected start and ordinary end has score at most $H$ against the untouched $\mathcal L$. Indeed the two selections cover the starts on the union as a multiset, since $p_{I'}$ permutes only its own starts, and each ordinary end is selected in at least one witness. Dummy ends are tested as well. Scores only decrease by restricting the background. For $B$ a successor on $I$ either belongs to $h$, so its start in $C$ was eligible, or its start agrees with that used on the predecessor in $\widehat C$. The slot $e$ takes the first start in $C$ and ends at $x\in a$. Thus all reverse displacements too are at most $(D+10)s$. By simplicity a cell has at most two selected outer slots and at most one extra inner end. Every row on its cut can meet at most $C_R$ other selected rows.

Factor out the free nearest-lift kernel from each selected cut measure, using free probability bridges thereafter. In the ratio to $B$ the net factor is at most $e^{C|h|}$. To check, the factors on $I'$ in $O$ cancel its first normalizer. On $I$ the $\widehat C$ numerator and $O$ denominator cancel against the change from $C$ to $B$ on $j$ since $O_j=C_j$ and $\widehat C_j$ has the $B_j$ endpoints. Other unchanged factors cancel. On $d$ the numbers of factors match and each is comparable to $s^{-3}$.

Write $Z[A,X]$ for the cut integral in these probability bridges with internal interactions on group $A$ and interactions only to $\mathcal L$ outside it, using endpoints of $X$. By [paths §4](paths.md) the two stripped normalizers in (11) are bounded below respectively by
$$
           Z[l,O]e^{-C|h|-CuJ},\qquad Z[j,C]e^{-C|h|-CuJ}.          \tag{12}
$$
For the first, restore missing pairs from $l$ to frozen $j,d\setminus h$, then insert $h$ as whole rows. For the second, restore the pairs from $j$ to frozen $l$, then insert $d$. Pairs between $j$ and $l$ can interact only within end-cell distance $2R+5$, so number at most $C_R J$. Pairs involving $d$ cost only $O_R(|h|)$ in the exponent. Each restored pair involving an integrated row costs a factor at least $1-Cu$ and each inserted row at least a fixed positive constant. This proves (12).

Keep in the numerator the internal weight of $\mathcal L$ and the group weights (including interactions with $\mathcal L$) of $C_j,C_l,O_l,\widehat C_j$. Discard the other interaction weights by positivity, retaining all original indicators for now. Thus $C_j,O_l$ have normalized group laws and $C_d,O_h,\widehat C_d$ have at most free probability weights. The candidates for $B_l,B_j$ are $C_l,\widehat C_j$.

Let $j_n$ consist of slots of $j$ within end-cell distance $2R+5$ of $l$. Fix the endpoints, tuples, skeletons and paths, meaning here the **cell paths**, and the following trajectory data only:
$$
                 \mathcal L,\qquad C_l,\qquad \widehat C_{j\setminus j_n}.
$$
If the remaining integral has no witness its contribution is zero. Otherwise allow every cut replacement of $B_{j_n},B_d$. The weights of $C_l,\widehat C_j$ together with the untouched weight can be restored to the full $B$ measure at cost at most $\exp(C|h|+CuJ)$ after integration in these replacements. Indeed first insert the $j_n$ to $l$ pairs, one at a time with the $j_n$ row integrated. Then insert the $d$ rows. No other $j$ to $l$ pair can meet. This argument concerns weights only. The next step treats the selection factors that are needed to make this comparison legitimate.

## 5. Selection on every replacement

In $B$ count ends and end multiplicities with $Y$ and mark $e$ ineligible. Scores use actual trajectories. Write $S_0,S_1$ for the sets failing the ordinary and stricter tests of [paths §3](paths.md). For every cut replacement as above,

- the unusable sets in both witnesses are subsets of $S_1$,
- the usability, eligibility indicators and individual choice factors of $C$ agree with $B$ outside distance $R_*$ of $P$, and those of $\widehat C$ agree outside that distance of $P'$.

Indeed the changed trajectories for $C$ are confined to $I$, and those for $\widehat C$ to $l,d,j_n$. Their outer cells are respectively on $P$ or within $2R+5$ of $P'$ (predecessors are adjacent except for the wrap, whose last cell is also on $P'$). The two exceptional endpoint cells are on both paths. At each cell there are at most two changed slots. The start multiset and outer ends stay fixed, so multiplicities for unchanged slots are identical. Each score at a short unchanged slot changes by at most $C_Ru$ by the spatial cutoff and the per-path bound. Only a bounded number of changed trajectories can enter its score. For small $u$ this is less than $H/2$ and $2\le\varepsilon b_-m/2$. Thus passing the stricter test in $B$ implies ordinary usability in both witnesses. Beyond $R_*$ even the score contributions are identical, since changed trajectories stay within $Rs$ of their inner ends, short anchors are within $Ds$ of their outer cell and scores use radius $3Rs$. A long unchanged trajectory fails eligibility anyway.

These are the hypotheses for the path lists in O, Lemma 10.3. In $S_1$ join cells within $K_b=2R_*+10$. Let $b_{\rm tot}$ count the cells in components within distance $R_*+2$ of both skeletons. The lists depend only on $B,e,\gamma,\gamma'$ and the endpoints. They contain our two paths on **every** replacement. The number of pairs is at most $4^{b_{\rm tot}}$ and each satisfies
$$
                       J\le J_0+C_R b_{\rm tot}.                   \tag{13}
$$
In brief, on components near both skeletons guess arbitrary bad subsets for each path. On the other components intersecting its skeleton use $S_0$ and ignore all remaining components. The far equality and the detour rule justify this since a detour of the opposite path near such a component would connect it to an obstacle hit by the opposite skeleton. Each extra near occurrence outside the skeleton count involves a detour in a component near both skeletons or its bounded neighborhood, giving (13) by simplicity and the detour size bound.

For each occurrence farther than $R_*$ from the opposite path keep the exact factor, the eligible indicator divided by the eligible count, set to zero for zero count. By the far equalities these factors agree with those evaluated in $B$ for every witness and every replacement. Their product is therefore common on the fixed data. For near occurrences use $[(1-\varepsilon)n_Q(Y)]^{-1}$ and retain the count restrictions along both paths. Now factor the far product out, integrate the normalized and free extra laws for at most one and perform the weight restoration of §4. The laws normalized by (12) depend only on the fixed endpoints and $\mathcal L$. On every replacement we can put back the list indicator and far product. Extend the nonnegative integral to the uncut reverse measure. This proves the integrated comparison, with loss $\exp(C|h|+CuJ)$ and the stated far and near factors. There is no constant charged at every step of a long path.

## 6. Summation under the reverse insertion

Change variables from $S$ to the reverse starts and group by $e$. At fixed $B,e$ the lists no longer depend on other labels. Each far occurrence sums to at most one. Remove the factor $(1-\varepsilon)^{-J}$. At an ordinary common cell the two choices weighted by $e^C$ for equal labels give $1+(e^C-1)/n_Q$. At $a$ the labels must agree giving $e^C/n_a$. At $b$ one is fixed giving $[1+(e^C-1)/n_b]/n_b$. A single near occurrence sums to one. Thus including the pair costs each listed pair contributes at most
$$
               C m^{-2} e^{\kappa J},\qquad
               \kappa=2\varepsilon+C(u+m^{-1}).
$$
Using (13), summing the lists and integrating $z$ gives an additional factor $e^{C'b_{\rm tot}}|b|/V$ with $J$ now replaced by $J_0$. Since $m_a m^{-2}|b|/V\le C/N$, the sum over $e$ and the original $x$ weight $1/V$ yield the reverse insertion measure $\mu_{ab}$ with slot averaged by $1/N$, outer end in $b$, new inner end in $a$ uniform with weight $1/V$ per site. This is the unnormalized restriction to those cells. Consequently
$$
 \int f^2d\mu\le C\sum_{a,b\ {\rm admissible}}
 \mathbb E_{\gamma,\gamma'}\left[e^{\kappa J_0}
             \int e^{C'b_{\rm tot}}d\mu_{ab}\right].             \tag{14}
$$

For a symmetric event $E$ on actual trajectories,
$$
 \mu_{ab}(E)\le C M^{-2}\mathbb P_{\rm cl}(E)^{1/4}.             \tag{15}
$$
To verify this let $K_E$ be the tested interacting slab kernel with actual ends indexing rows and $B_E=K_E e^{-(\beta/2-\delta)\mathcal H_N}$ on the symmetric space. By summing the replaced label,
$$
 NV Z_N\mu_{ab}(E)
 =\operatorname{Tr}e^{-\beta\mathcal H_N/2}a^\dagger(\mathbf1_b)a(\mathbf1_a)B_E.
$$
Apply Hilbert–Schmidt Cauchy–Schwarz. The first squared norm is at most $|b|Z_N\langle n_b\rangle\le C m^2Z_N$. The second is bounded by $|a|\operatorname{Tr}B_E^* n_a B_E$. Replacing the adjoint tested slab by the untested one increases this last trace by entrywise positivity. The result before the factor $|a|$ is $Z_N\mathbb E_{\rm cl}(n_a\mathbf1_E)\le C Z_N m\mathbb P_{\rm cl}(E)^{1/2}$ by [local (4)](local.md). Since $m^2/(NV)=M^{-2}$ we get (15).

To use (15), replace the exceptional outer end by its actual end for counting and for the multiplicity threshold. This shifts counts by at most one and affects at most $2(2J_{\rm site}+1)$ other multiplicity flags at the two sites. Scores already use the actual trajectories. Allow also slot $e$. Thus for large $m$ any cell in $S_1$ is defective under the symmetric test, by the slack in the counts and fractions. By (8) and (15) the reverse mass of any $k$ specified cells lying in $S_1$ is at most $CM^{-2}q_{\rm cl}^{k/4}$, also valid for $k=0$.

Expand the exponential of $C'b_{\rm tot}$ as a product of one plus the excess factor per qualifying component. The components in a term are disjoint, so the preceding bound applies to their union. In the resulting numerical sum drop disjointness. A component of size $k$ must have a root near a skeleton occurrence $z\in\gamma$ and $d(z,\gamma')\le 2(R_*+2)+K_b k$. At most $C_R^k$ connected sets can be so rooted. Bounding the distance indicator by $\exp([2(R_*+2)+K_bk-d(z,\gamma')]/K_b)$ and using the exponential series for unordered collections gives
$$
        \int e^{C'b_{\rm tot}}d\mu_{ab}
              \le C M^{-2}\exp(\vartheta S_{K_b}),\qquad
        \vartheta\le C_R\sum_{k\ge1}(C_R e^{C'+1} q_{\rm cl}^{1/4})^k
              \longrightarrow0 .
$$
All constants in restoration and selection have been fixed before decreasing $u$. Thus $2\kappa\le\alpha$ and $2\vartheta\le\xi(K_b)$ for small enough $u$. Apply Cauchy–Schwarz and (9) in (14) and sum at most $M^2$ pairs. This finishes the second moment proof.

The bound is uniform down to arbitrarily small positive $\tau$. At fixed $L,N$ the connected hopping graph gives a unique ground state by Perron–Frobenius and its expectation is the limit as $\tau\downarrow0$. This gives the zero-temperature statement with the same constants. Returning to the original units one can take $r_0=1/u_*$ and inverse temperature threshold $1/(c_T U)$, without a grand-canonical adjustment.

## 7. Other fixed positive fillings

The same condensate **fraction** theorem holds uniformly on each fixed interval $0<\rho_-\le N/V\le\rho_+<\infty$ with constants allowed to depend on both endpoints. Here are the changes.

- In local (1) use boxes with sides $l$ or $l+1$ for a fixed $l$ with $l^3\ge 4/\rho_-$. There are at most $N/4$ boxes. The two-particle minimum is positive on the finite list of shapes as before. The entropy cost is at most $C_{\rho_-}c_T uN$. The insertion estimate up to $j\le(\rho_++1)V$ uses the uniform product cost $ui(i-1)/(2V)\le C_{\rho_+}ui$. Thus (2)–(6) follow with the same proof, the added number in the lower-tail estimate being at most $V$.
- Keep $m=s^3$ throughout. Cell count thresholds and constants in (7)–(8) can depend on the interval. The uniform-site score average is at most $\rho_+u\delta/2$, and the mark trace needs only insertion up to $N$. The cut and interaction estimates are unchanged.
- In (10) use the exact $m_a=N|a|/V\asymp m$. We have $m_a m^{-2}|b|/V\le C_{\rho_+}/N$ and $m^2/(NV)\le \rho_-^{-1}M^{-2}$. The first norm in (15) uses $\langle n_b\rangle=(N/V)|b|$. These changes only alter fixed constants. At these fillings the zero-mode density equals $(N/V)q_0$.

The [separate extension to low density](dilute.md) gives a uniform result down to arbitrarily small filling with a different choice of length and temperature scales. The high-density limit remains open here.
