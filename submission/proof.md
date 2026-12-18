# Alternating Ising phases with a sharp prediction exponent for a graded grid

**PC-90232: Xinglang Zhang and Zhiqing Cui**

## 1. Result

Use the planar nearest-neighbor heat bath of [1], at zero field and rate one per site. Fix a sufficiently large finite $\beta$ for the equilibrium estimates below. Fix any real $K\ge2$ for which the worst-case mixing time to total variation $1/4$ in a side-$n$ square with plus boundary is at most $n^K$ for all sufficiently large $n$. Some finite such $K$ exists by Ganguly and Gheissari [4, Theorem 1.1]. Set
$$
 s_*=\frac{K}{2(K-1)}=\frac12+\frac{s_*}{K}.
$$

**Theorem.** Given any $0<\varepsilon<1/2$, there is a translation-equivariant function of independent uniform labels giving an initial field with plus density above $1-\varepsilon$ whose time marginals tend along two deterministic subsequences to the two respective Ising phases. This **one** construction has all the following properties.

* On the same labels it admits radius-$R$ predictors with error $O_s(R^{-s})$ for every $0<s<s_*$.
* For **any** representation of its law by a translation-equivariant function of iid labels, along a common sequence $R_j\to\infty$ every such block predictor has error at least
$$
 c(\log R_j)^3 R_j^{-s_*}.
$$

Thus the supremal prediction exponent for this law is exactly $s_*$, and the endpoint is not attained. For the same admissible integer $K$ as in [1], the previous two-stage construction reached exponents below $1/2+1/(4K)$. We improve this to every exponent below $1/2+1/(2(K-1))$. We do **not** assume that the mixing input is known with $K=2$. Even in that case our construction misses $O(1/R)$. This is a **partial result**, not an impossibility theorem for other laws.

We replace sequential preparation by simultaneous overwriting on a hierarchy of squares. The critical observation is that two disturbances need to remain separate only up to the earlier of their two erasure times. At these shorter times one can use the equilibrium interface bound for a **clipped** square. This gives the size-dependent separation rule in Section 2. Sections 3 and 4 respectively pack squares according to that rule and construct the initial law. Sections 5 and 6 prove the geometric and probabilistic lower bounds.

## 2. A short-time separation rule

Use sup distance on sites and write $B^{+r}$ for the closed enlargement by $r$. Let $L=2^k$ tend to infinity, $n_0=k^{16}$, and take dyadic size parameters $n_0\le n\le L$. A hole of parameter $n$ is a square of odd side in $[n/2,n]$. Set
$$
 T_n=k^3 n^K,\qquad
 d(n,M)=\min\{\sqrt M,n^{K/2}\}\quad(n\le M).
$$

**Forcing lemma.** Suppose any pair of holes, of respective parameters $n\le M$, has distance at least
$$
 1000\,k^3 d(n,M).\tag{1}
$$
Holes are independent of the graphical randomness. Starting plus on the complement of the holes, with arbitrary spins in the holes, the dynamics at time $T_L$ dominate a stationary plus sample on any fixed finite window except with probability smaller than every inverse power of $L$. This is a coupling statement using common clocks and update uniforms and is uniform in the arrangement. It also holds with signs and order reversed.

### Inputs and the single-hole comparison

We detail the coupling since the patching times differ. Use a stationary plus process $\eta$ independent initially of holes and updates. For one hole $B$, let $\xi^B$ start from $\eta(0)$ changed to minus on $B$. All use the same updates, which preserve order.

Here and below write “negligible” for $O_b(L^{-b})$ for every fixed $b>0$. For any odd square $S$ of side $p\in[n_0/2,L]$, set $w=\lceil k\sqrt p\rceil$. Compare $\eta,\xi^S$ as in Köppl and Steenbeck [2, §4], between two stationary processes:

1. below, plus phase conditioned on minus throughout $S$, frozen there;
2. above, the plus-boundary Gibbs law in $S^{+3w}$, frozen plus outside.

The monotone initial sandwich follows from Gibbs monotonicity; the lower state remains below even after the overwrite. Freezing gives stationarity by the conditional Gibbs identities. At every exterior nearest neighbor of $S^{+w}$, at any fixed time, the probability the two extremes disagree is their difference of plus probabilities. By [2, Lemma 4.1(a),(b)], based on [3, Lemmas 3.3 and 3.5], this is at most
$$
 Cp^C\left(e^{-c w^2/p}+e^{-c p}+e^{-c w}\right).
$$
Indeed compare both with the plus phase marginal, using a side increase $2w$ for the inner square and decrease $4w-2$ for the outer one. Uniformly $2w\le p/100$ eventually. These bounds are negligible since $w^2/p\ge k^2$. A union bound over these sites and a factor $1+T_L$ per site suffice for the entire time interval: a disagreement either persists to the end or is present just before a clock ring there, and the expected count of such rings is the integral of the disagreement probability by the rate-one compensator. Hence, except for negligible probability, $\xi^S$ and $\eta$ agree everywhere outside $S^{+w}$ up to $T_L$ by the common updates.

For $S$ a hole of parameter $n$, at $T_n$ there is also agreement inside except for negligible probability. Run the two extremal initial states in $S^{+3w}$ with plus boundary. These bracket the stationary upper process there. On the preceding boundary agreement event they therefore also bracket $\eta,\xi^S$ on $S^{+w}$ throughout, by comparison from the boundary of this smaller region. Since $p+6w\le2n$, submultiplicativity of the maximal pairwise total variation distance [2, (4.1)] and monotonicity bound the probability of any disagreement between the extremal chains at $T_n$ by
$$
 (2n)^2 2^{-\lfloor k^3/2^K\rfloor}.
$$
This too is negligible. We used the unconditional failure probabilities, not a mixing bound conditional on boundary success. Once merged, the two original processes stay merged. These are estimates on the joint law of the original pair; no simultaneous sandwich for different $S$ is needed.

### Localization for unequal lifetimes

If two initial states agree within $b=\lceil4e^2 t\rceil$ of a site $x$, the probability of disagreement there **at any time** up to $t$ is at most $2e^{-b}$. A violation requires a backward path from $x$ with $j>b$ ordered rings within this interval, bounded by $4^jt^j/j!\le e^{-j}$ for each length after summing over paths. Repetitions of vertices are allowed by Poisson factorial moments. This argument also justifies local comparisons in infinite volume.

Fix a hole $B$ of parameter $M$, and a smaller or equal parameter $n$. Up to time $T_n$, we claim that with negligible failure, all disagreements of $\xi^B$ with $\eta$ lie in
$$
 B^{+r},\qquad r=\lceil20 k^3 d(n,M)\rceil.\tag{2}
$$
To prove it, take one exterior nearest neighbor $x$ of that enlargement. Set $b=\lceil4e^2 T_n\rceil$. If $B$ misses $x+[-b,b]^2$, use the path estimate. Otherwise choose a square $S\subset B$ of side
$$
 p=\min\{\operatorname{side}(B),2b+1\}
$$
containing the intersection. This is possible by extending each coordinate interval within $B$, even at a corner. The side is odd, $n_0/2\le p\le L$, and
$$
 p\le\min\{M,64 k^3 n^K\},\qquad \lceil k\sqrt p\rceil\le r .
$$

The processes $\xi^B$ and $\xi^S$ agree initially in the whole radius-$b$ box about $x$, and $x$ lies outside $S^{+\lceil k\sqrt p\rceil}$. Combining finite influence and the preceding single-square estimate gives agreement with $\eta$ at $x$ through $T_n$. Here $b\gg k^2$ and there are polynomially many boundary sites. Agreement throughout this boundary, and identical initial data outside, imply (2).

### Pasting

To determine a fixed finite window at $T_L$, keep only the holes intersecting its enlargement by $\lceil4e^2T_L\rceil$, at negligible cost. There are at most polynomially many by disjointness. For every kept hole take its own full-plane single-hole trajectory with the same $\eta$ and graphical updates. Use a union bound for erasure at its deadline and for (2) at each smaller deadline. On success the disagreement sets of every pair are always at distance greater than two: until the earlier deadline this follows from (1),(2) for both members (the smaller radius uses $\sqrt n\le d(n,M)$); afterwards at least one set is empty.

Start with the stationary path and replace the spins at each disagreement by their values in the corresponding single-hole path. This pasted process starts from simultaneous overwriting of the kept holes. It obeys every update: just before a ring the closed nearest-neighbor star meets at most one disagreement set, so it matches that single trajectory on the star, and every other trajectory updates there as $\eta$ does. If there is no such set the same reasoning gives the stationary update. These rules apply also to left limits, and there are almost surely no simultaneous rings. The pasted process thus equals the simultaneous one, and at $T_L$ it equals $\eta$. Restore the other holes by finite influence. A state forced plus off the holes dominates the simultaneous overwrite initially. This proves the forcing lemma.

## 3. The graded frame

All tiles here have dyadic side. Write $a=1000k^3$. In a tile of side $n<n_0$ force every site. Otherwise carve out a central hole with margins $w_n=\lceil a\sqrt n\rceil$ at the lower ends of the coordinates and $w_n+1$ at the upper ends. Its side $n-2w_n-1$ is odd and at least $n/2$ for large $k$, uniformly. The rest is the frame.

Use the usual dyadic subdivision of the tile. In the frame take all maximal dyadic child squares of side $p\ge n_0$ satisfying
$$
 \operatorname{dist}(\text{child},\text{central hole or exterior of tile})
 \ge a p^{K/2},\tag{3}
$$
where distance is to the union. Recurse inside each selected child. Force the remaining sites of the frame. Only the set of forced sites, not their eventual sign, is specified here. The recursion terminates by strict side decrease. It can be applied separately in each tile of any disjoint tiling. For two holes whose own tiles are disjoint, the larger tile's margin already gives (1). In the nested case, the child of the larger tile containing the smaller hole has side at least the smaller parameter, so (3) gives (1).

**Counting.** Let $F(n)$ be the forced fraction. Put $\sigma_0=0$, $\sigma_{i+1}=1/2+\sigma_i/K$. For every fixed $i$,
$$
 F(n)\le C_i k^{b_i} n^{-\sigma_i}\qquad(n\le L)\tag{4}
$$
for some finite $b_i$. We use induction on the estimate, not a choice of recursion depth in the algorithm. The base case holds with $C_0=1,b_0=0$. Small tiles $n<n_0$ can always be covered by increasing $b_i$.

For a fixed child side $p$, the total area of selected children at this size is at most
$$
 C_K a n\min\{\sqrt n,p^{K/2}\}.
$$
The first bound counts the whole frame. For the second, each dyadic parent of side $2p$ failed (3) or met the hole. Thus every point of the child is within $a(2p)^{K/2}+2p$ of the hole or exterior. Count strips along the eight sides, capping each bound by the whole tile area if the width exceeds $n$. Likewise the area in no selected child in the frame is at most $C_K a n n_0^{K/2}$ by failure at the smallest dyadic size at least $n_0$, which is below $2n_0$. This includes the case where that size is the tile itself.

Multiplying by the induction bound inside each child, the sum to estimate, apart from $C_i a k^{b_i}/n$, is
$$
 \sum_{p\ \mathrm{dyadic}\le n}\min(\sqrt n,p^{K/2})p^{-\sigma_i}
 \le (k+1)n^{1/2-\sigma_i/K}.
$$
Indeed the summand increases up to $n^{1/K}$ and then does not increase. The uncovered term is polynomial in $k$ times $1/n$, and $\sigma_{i+1}\le1$. This proves (4). Since $\sigma_i\uparrow s_*$, it suffices to use any fixed $i$ with $\sigma_i>s$ to obtain the desired exponent at the top scale.

## 4. A single initial law

Use the top partition of [1]. For every lattice site $x$, let its winner be the highest iid continuous priority within distance $4L$. Each winner carries an independent offset uniform in $\{0,\ldots,L-1\}^2$; use its position plus this offset as grid origin for nested dyadic sizes $1,\ldots,L$. Use the largest grid square containing $x$ all of whose sites agree on its winner. This gives a partition: singletons qualify and intersecting qualifying squares have the same winner and are nested. Ties may be resolved lexicographically. Choices at $x$ use only labels within $5L$. All variables and all independent stages below can be extracted from disjoint infinite subsequences of binary digits of the original uniform labels, up to a null set.

For the selected side $D$ at zero and dyadic $n\le L$,
$$
 \Pr(D<n)\le1-\frac{(8L-2n+1)^2}{(8L+2n+1)^2}\le n/L.
$$
Indeed the largest priority in the radius-$(4L+n)$ box lying within radius $4L-n$ gives a common winner throughout the radius-$n$ box. Hence $\Pr(D=n)\le2n/L$. Given the side, position within the tile is uniform by translation invariance (compare the possible lower corners). Applying Section 3 deterministically inside each selected tile gives a radius-$5L$ mask $M_L$ with
$$
 \Pr(0\in M_L)\le \sum_n (2n/L) F(n)
 \le C_i' k^{b_i+1} L^{-\sigma_i}.\tag{5}
$$
In particular $\Pr(0\in M_L)\le L^{-s_*+o(1)}$: take $i$ arbitrarily large but fixed before sending $k$ to infinity; no uniformity in $i$ is needed.

Choose $k_1$ sufficiently large and $k_{j+1}=k_j^2$, $L_j=2^{k_j}$. Starting from all plus, overwrite on independent masks $M_{L_j}$ with minus for odd $j$ and plus for even $j$. These are all operations at construction of the **initial** state. By (5), their total probability per site can be made below $\min(\varepsilon,1/4)$. Almost surely every site stabilizes by summability and countability; use all plus on the invariant exceptional event. This gives the claimed density and equivariance. For $5L_j\le R<5L_{j+1}$, predict by stopping at $j$. The error for each $s<s_*$ with $s>0$ is at most $O_s(L_{j+1}^{-s})=O_s(R^{-s})$, summing (5). Smaller radii are absorbed into the constant.

At the deterministic time $k_j^3 L_j^K$ apply the forcing lemma to the truncated state at stage $j$. For a plus stage the law on any fixed window is bounded below on increasing events by the plus phase up to vanishing error, and above by the law from all plus. The latter converges locally to the plus phase by comparison from below with the stationary phase and from above with finite plus-boundary boxes first run to equilibrium and then increased. Probabilities of all-plus restrictions to subsets determine the marginal. Spin reversal works for minus stages. Later overwrites affect any site in the fixed window enlarged by $\lceil4e^2 k_j^3 L_j^K\rceil$ with probability at most $O(k_j^6 L_j^{2K}L_{j+1}^{-s})=o(1)$ by a union bound for fixed $0<s<s_*$. Outside use finite influence. This proves both subsequential limits for the final law.

## 5. A matching geometric obstruction

Let a stationary arrangement of disjoint square holes have integer **actual** sides at most $P\ge1$. Assume any two holes of actual sides $n\le M$ are at distance at least $100 d(n,M)$. Then the probability $q$ that the origin is outside the holes satisfies
$$
 q\ge \tfrac12 P^{-s_*}.\tag{6}
$$
No independence is required. This estimate applies to the periodic repetition of any single tile of Section 3, with a uniform random shift: across tile seams use the individual margins, and (1) implies the stated inequality because actual sides are at most their parameters.

For bin $j\ge0$ put $D=2^j$ and include sides in $[D,2D)$. Write $p_j$ for their total area fraction and $A_j=q+\sum_{i=0}^j p_i$, $A_{-1}=q$. Give each such hole an external halo of integer width $\lceil8\sqrt D\rceil$. Same-bin halos are disjoint, and a hole meeting such a halo must be smaller than $D^{1/K}$: any side at least this large would require separation at least $100\sqrt D$, greater than the halo width. The halo area divided by hole area is at least $16/\sqrt D$, by counting the four side strips. Thus
$$
 16\,2^{-j/2}p_j\le A_{h(j)},\qquad
 h(j)=\lceil j/K\rceil-1 .
$$
This follows also by summing the probabilities of each lower corner and side whose halo covers zero; stationarity converts these sums to areas times intensities. For $j=0$ there is no smaller bin.

Inductively $A_j\le2q\,2^{j s_*}$ for $j\ge0$: for $0\le i\le j$ use $A_{h(i)}\le2q\,2^{i s_*/K}$ by earlier indices or the base $A_{-1}$. Then
$$
 A_j\le q+\frac{2q}{16}\sum_{i=0}^j2^{i s_*}
 \le q+\frac{2q}{16(1-2^{-1/2})}\,2^{j s_*}
 \le 2q\,2^{j s_*}.
$$
Take $j=\lfloor\log_2 P\rfloor$ to obtain (6). In particular $F(p)\ge p^{-s_*}/2$ for every completed tile of side $p$. This bound alone concerns masks; the next step concerns any iid coding of the resulting spin law.

## 6. A two-window lower bound for every representation

Take a large odd stage $j$ with $k=k_j,L=L_j$ and $W=w_L$. Use two deterministic boxes of width $L/8$ and height $\lfloor W/8\rfloor$, with lower corners $(0,0)$ and $(L/2,0)$. Their distance exceeds $2R$ for $R=L/8$.

With probability at least $cW/L$ both boxes are in the bottom frame of the **same** top tile of side $L$. Indeed the maximum priority within radius $6L$ lies within radius $2L$ with probability at least $1/9$. This makes the winner common throughout the radius-$2L$ box. Independently require the position of zero in the winner's side-$L$ grid to be within $[L/8,L/4]\times[W/4,W/2]$, which costs a factor of order $W/L$. The tile qualifies and contains both test boxes as stated.

On this event the mask occupies at least
$$
 v=c_0 L^{-s_*/K}
$$
of each box for some fixed $c_0>0$. Indeed any first-generation child meeting the box has side $p$ with $a p^{K/2}\le W$ by the exterior distance in (3). Hence $p\le C L^{1/K}$, which is $o(W)$ even at $K=2$ and also $o(L)$. The central half of each box in both directions is therefore covered by children wholly inside the box and by sites of the frame outside all children. Count the **whole** of these contained children, each with forced fraction at least $p^{-s_*}/2$ by (6); the uncovered frame sites are all forced. Their combined area is at least a fixed fraction of the box. This proves the claimed bound, with no assumption on the alignment of the child grids.

For either box $I$ let $Z_I$ be its final **initial-field** fraction of minus spins, and $\mu\le1/4$ the one-site minus probability before stage $j$. Use
$$
 g(z)=\min\{1,\max\{0,4(z-\mu-v/4)/v\}\}.
$$
Conditional on all priorities and offsets of the new stage, the immediately post-stage fraction has expectation $\mu+(1-\mu)|I\cap M_L|/|I|$. Its variance and the variance before the stage are bounded by
$$
 V=\frac{(20L_{j-1}+1)^2}{|I|}=L^{-3/2+o(1)},
$$
since the earlier field uses only radius $5L_{j-1}$, is independent of this mask, and fixing some spins cannot create dependence between sites farther than twice that radius. Thus $V/v^2=L^{2s_*-5/2+o(1)}\le L^{-1/2+o(1)}$.

On the shared event the conditional expectation is at least $\mu+3v/4$. By Chebyshev and a union bound, both post-stage tests equal one with conditional probability at least $1-32V/v^2$. Subsequent overwrites have probability $\rho$ per site smaller than every power of $1/L$; by Lipschitz continuity the final product expectation is at least
$$
 c(W/L)(1-32V/v^2)-8\rho/v .
$$
For each test separately, before the stage its expectation is at most $16V/v^2$ by the dead zone in $g$. Thus unconditionally
$$
 \mathbb E g(Z_I)\le16V/v^2+4(\Pr(0\in M_L)+\rho)/v
 \le L^{-1/2+o(1)}
$$
by (5). The product of the two means is $o(W/L)$. In particular the covariance is at least $c' W/L$.

For any iid representation, apply the same proposed radius-$R$ predictor at every site and write $\delta$ for its error probability. The two predicted fractions are independent because their underlying label sets are disjoint. Each true fraction differs from its prediction by at most $\delta$ in expected absolute value. In passing to predictions both the expectation of the product and the product of expectations change by at most $8\delta/v$ each. Hence
$$
 \delta\ge c' v W/(16L)\ge c'' k^3 L^{-s_*}
$$
by the identity defining $s_*$. This completes the proof. The two-window idea is from [1]; here the width, geometric lower bound and dead zone allow the estimate for the recursively perforated frames, including the limiting case $s_*=1$.

## References

1. X. Zhang and Z. Cui, [PC-90232, proposal #2370](https://github.com/OpenRSI-Foundation/physics-commons/issues/2370), [previous partition, square estimate, two-stage masks and obstruction](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/6e3ebffe07e02cd27031cb479d4d2e7f1f726b24/corridors).
2. J. Köppl and Y. Steenbeck, [Generic non-convergence of low-temperature Ising Glauber dynamics on the square lattice](https://arxiv.org/pdf/2611.34193v1), §§3–4, in particular Proposition 3.3, (4.1) and Lemma 4.1.
3. R. Gheissari and A. Sly, [Rapid phase ordering of Ising dynamics on the square lattice](https://arxiv.org/pdf/2605.08052v1), Lemmas 3.3 and 3.5.
4. S. Ganguly and R. Gheissari, [Polynomial mixing for 2D Ising with plus boundary conditions](https://arxiv.org/pdf/2611.31180v2), (1.2), (1.3) and Theorem 1.1.
