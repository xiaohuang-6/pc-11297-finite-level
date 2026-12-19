# Transferring the four-dimensional flag inequalities to level 58

**Claim for PC-11297.** Using the geometric results of [Manvir Jaswal, *The sphere packing problem in dimension 4*, 15 December 2026](https://manvirjaswal.github.io/papers/sphere-packing-dimension-4/jaswal-sphere-packing-dimension-4.pdf) (J), I obtain
$$
 U_{58}=\pi^2/16.
$$
In particular the same holds at every higher level. The argument gives no conclusion at level two.

**Dependency.** The inputs from J are Lemmas 2.1–2.3, Theorem 1.4, the all-orders cell inequality in Theorem 2.4 and the flag decomposition of Proposition 2.9. The first two theorems used here include computer-assisted results. I take these local geometric statements as external inputs from a recent preprint. I have not independently rerun its full certificate suite. The [author's page](https://manvirjaswal.github.io/papers/sphere-packing-dimension-4/) links the release. My additional polynomial check uses exact rationals. The new step is a bounded-degree sum of squares on the independent sets of **every finite candidate graph**, followed by a transfer to the topological hierarchy. A numerical upper bound for actual packings alone would leave this step open.

## 1. The star of a packing center

Put $a=\sqrt2$, $A=1179/100$, $c=(A-8)/24=379/2400$. Use the radial weight $K_1$ of J. By Lemma 2.1 there, $K_1\ge0$ and its positive support on $[2,\infty)$ lies in $[2,R)$, where $R=2.57273$. For a packing $X$ and $p\in X$ write $W_X(p)=\sum_{q\in X\setminus\{p\}}K_1(|p-q|)$. Theorem 1.4 of J gives $W_X(p)\le24$.

We need an independent bound on the **number** of neighbors with positive weight, even when the total weight is small. Two such neighbors have radii $r,s\in[2,R]$ about $p$, and their normalized directions have inner product at most
$$
 \frac{r^2+s^2-4}{2rs}\le1-\frac2{R^2}<\frac{349}{500}.
$$
Indeed the middle expression before maximizing is increasing in each radius because $R^2<8$.

Let $U_j$ temporarily denote the Chebyshev polynomial of the second kind. Take $F=\sum_{j=0}^{13} b_j U_j$ with coefficients in increasing order

```text
998000 1929302 2501328 2740788 2367754 1771401 923456
384228 0 0 0 93112 57026 47369
```

The included `check.py` verifies $F<0$ on $[-1,349/500]$ by exact Bernstein subdivision into ten intervals of depth at most five. It uses $U_j(x)=\sum_i(-1)^i\binom{j-i}{i}(2x)^{j-2i}$. Under $x=-1+(849/500)t$ the power coefficients $a_j$ give Bernstein coefficients $\sum_{j\le i}a_j\binom{i}{j}/\binom{13}{j}$. Repeated midpoint averaging subdivides the Bernstein representation until every coefficient is negative.

On $S^3$ the matrices of $U_j(\langle u_i,u_k\rangle)$ are positive semidefinite by the spherical harmonic addition formula, since $U_j=C_j^1$. For $n$ such directions we therefore have $b_0 n^2\le\sum_{i,k}F(\langle u_i,u_k\rangle)\le n F(1)$. The ratio $F(1)/b_0=2892539/49900<58$ gives at most **57** neighbors.

## 2. The finite graph and the moment test

Fix any finite set $P$ of candidate centers in a compact cube $C$. Join pairs of points at distance less than two. On the independent sets $X\subseteq P$ use the coordinates $z_p=1_{p\in X}$ and $z_S=\prod_{p\in S}z_p$. Nonindependent monomials vanish, and $z_Sz_T=z_{S\cup T}$. Independent monomials form a basis for real functions on these sets by triangularity under inclusion.

A level-$t$ feasible moment functional $L$ satisfies $L(1)=1$ and $L(g^2)\ge0$ whenever $g$ has degree at most $t$, with objective $L(\sum_p z_p)$. This is immediate from the independent-set moment matrix with entries $L(z_{S\cup T})$, indexed by sets of size at most $t$. All identities below are identities of functions on independent sets. Reduction to the unique basis above only decreases degree.

In particular, suppose a function of $X$ is nonnegative, vanishes when $p\notin X$, and otherwise depends only on the chosen positive-weight neighbors of $p$. Its square root is represented by $z_p$ times a polynomial of degree at most 57. Indeed, on the downward-closed family of admissible neighbor sets $T$, write the square root at the selected star as $v(T)$. Its coefficient on $z_S$ is $\sum_{J\subseteq S}(-1)^{|S|-|J|}v(J)$. Every admissible $S$ has size at most 57 by Section 1. This applies to the function $z_p(24-W_X(p))$, defined to be zero for an absent center.

We also use indicators of empty open balls of radius $a$. An independent set inside such a ball has at most five sites. Indeed its displacement vectors from the ball center have pairwise strictly negative inner products because the squared distances are at least 4 and each squared norm is below 2. Six points in $\mathbb R^4$ would admit a nonzero affine dependence. Moving the negative coefficients to the other side would express the same vector as two positive combinations of disjoint groups, making its squared norm negative. Consequently
$$
 E_b(X)=\prod_{p\in P\cap B_a^\circ(b)}(1-z_p)
$$
has degree at most five in the reduced basis. It is idempotent, as is its product with any $z_S$. Products $z_SE_b$ for $|S|\le4$ thus have nonnegative pseudoexpectation already at level nine.

## 3. Resolving each flag contribution into local indicators

Write $V(X)=|\bigcup_{p\in X} B_a(p)|$. The statements from J apply to finite sets by periodizing with period greater than $\operatorname{diam}P+3$, as in J, Corollary 2.10. No two distinct translates interact within distance $2a$. The empty set satisfies all identities with zero sums.

For clarity we record exactly how the local test enters the flag decomposition. For each independent $S\subseteq P$ of size $k+1$, $1\le k\le4$, lying on a sphere of radius below $a$, use J, Section 2.3. Let $q_S$ be the circumcenter in the affine span and $r_S$ the circumradius. For $k\le3$ set
$$
 b(e)=q_S+\sqrt{2-r_S^2}\ e
$$
with $e$ a unit vector normal to the affine span. Give this sphere its usual area, length or counting measure for $k=1,2,3$, respectively. For $k=4$ there is no apex variable.

For each order of $S$ use the flag quantities of J, Lemma 2.3. These are its volume $\Xi$, site angle fraction $\Omega$ and oriented first-edge angle fraction $\Theta$, taken as densities in $e$ where applicable. If $x_0,x_1$ begin the order, define
$$
 G_S=\sum_{\rm orders}
 [\Xi-A\Omega+c K_1(|x_0-x_1|)\Theta].
$$
By J, (2.2) and Theorem 2.4, this sum is nonnegative for each allowed shape and apex.

For $k\le3$ the indicator that these flags occur is exactly $z_SE_{b(e)}$. To see this, condition on $S\subseteq X$. By J, Lemma 2.2, $q_S$ is strictly closer to the sites of $S$ than to any other selected site. The common Voronoi face is the intersection of their equidistance plane with closed affine half spaces. The segment from $q_S$ to the apex remains in this face precisely when no other selected point is **strictly** closer than $a$ to the apex. Linearity also makes every competing inequality strict in the open segment. This agrees with the sphere tie rule in the proof of J, Proposition 2.9. The nested subfaces give every order of the same $S$ there. For $k=4$, $q_S$ itself is the Voronoi vertex, with no further test, so the indicator is $z_S$. The same geometric reasoning for rays of length $a$ from a selected site $p$ gives the unsplit angular fraction
$$
 u_p(X)=\operatorname{avg}_{e\in S^3} z_p E_{p+ae}(X).
$$
In these formulas the open-ball convention keeps boundary sites available.

Let $Q(X)$ be the sum over those $S$ of $\int G_S z_SE_{b(e)}\,de$ for $k\le3$ and $G_Sz_S$ for $k=4$, together with $(2\pi^2-A)\sum_p u_p(X)$. This last coefficient is positive. All terms have nonnegative $L$ at level nine by the indicator argument. Integration commutes with $L$ since there are only finitely many independent sets and these angular integrals are finite.

By the volume and angle partitions of J, Proposition 2.9 and the summation in the proof of (1.2), we have the **identity**
$$
 Q(X)=V(X)-A|X|+c\sum_{p\in X}W_X(p).
$$
Indeed the flag volumes and the volume $2\pi^2 u_p$ of unsplit sectors fill the truncated Voronoi cells, whose union has volume $V(X)$. The site fractions add to one per selected site. The oriented first-edge fractions add to one for every ordered pair below distance $2a$, which includes all positive weights. Thus
$$
 V(X)-8|X|=Q(X)+c\sum_{p\in X}(24-W_X(p)).
$$
Both terms on the right have nonnegative $L$ at level 58. This localization of the **separate nonnegative summands** is essential for the transfer.

## 4. Passing to Euclidean density

The uncovered volume in $C+B_a$ is $\int_{C+B_a} E_b(X)\,db$. Here $C+B_a$ denotes the closed $a$-neighborhood of the cube, and boundaries of the finitely many balls have volume zero. This last integral also has nonnegative $L$. Therefore for every finite $P\subseteq C$,
$$
 8 L\left(\sum_{p\in P} z_p\right)\le L(V)\le |C+B_a|.
$$

Take the supremum over finite candidate sets, as in [Cohn and Salmon, Definition 6.11](https://arxiv.org/pdf/2108.10936#page=34). By their [Theorem 6.13](https://arxiv.org/pdf/2108.10936#page=35) the compact topological level with nonnegative moment measures is obtained by taking the discrete bound on closed $\epsilon$-neighborhoods and letting $\epsilon\downarrow0$. Enclosing each neighborhood in the cube extended by $\epsilon$ on each side gives the same volume bound in the limit. Thus the large-cube center-density bound is at most $1/8$. The matching lower bound follows from the feasible actual packing $\sqrt2 D_4$, of covolume eight. Multiplication by the unit ball volume $\pi^2/2$ proves the claim.
