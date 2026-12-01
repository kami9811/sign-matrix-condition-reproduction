# The minimum condition number at order 26

The minimum spectral condition number over real $26\times26$ sign matrices is

$$
\kappa(26)=\sqrt{\frac{13+\sqrt{13}}{13-\sqrt{13}}}
=\sqrt{\frac{7+\sqrt{13}}{6}}
\approx1.329508134.
$$

The lower bound is analytic, and the witness is verified by integer arithmetic. This establishes the value conjectured in Table 1 of [Alexeev, Jasper, and Mixon](https://arxiv.org/html/2511.14653v2#A1).

## Lower bound

Set $R=(13+\sqrt{13})/(13-\sqrt{13})$. For any nonsingular contender $X$ with squared condition at most $R$, put $H=XX^{\mathsf T}/2=13I+S$ and $a=\lambda_{\min}(H)$. The polynomial

$$
E=(H-aI)(RaI-H)=fI+\theta S-S^2
$$

is positive semidefinite, where $f=(13-a)(Ra-13)$ and $\theta=(R+1)a-26$. Since $R/(R+1)^2=3/13$, we have

$$
f=13+\theta-\tfrac3{13}\theta^2\le \tfrac{169}{12}.
$$

Thus $\sum_{j\ne i}s_{ij}^2\le169/12$ in each row.

Split the rows by the parity of their number of negative entries. Within a parity class, each off-diagonal entry of $S$ is odd. Across classes it is even. The larger class has size $s\ge13$, so each of its rows spends at least $12$ on within-class squared correlations. Any nonzero mixed correlation would spend at least four more. Hence the mixed block vanishes. The same row bound gives $s\le15$, so each class has size at least 11. An internal correlation of magnitude at least three would add eight to its class's baseline of at least ten, which is also impossible.

Now restrict to the larger block, still denoted by $S$. It is a symmetric Seidel matrix, with zero diagonal and off-diagonal entries $\pm1$. For $i\ne j$ let $h_{ij}=s_{ij}(S^2)_{ij}$. Each such value is an integer congruent to $s-2$ modulo 2. The diagonal of the corresponding block of $E$ is $f-s+1$, so its two-coordinate principal minors give

$$
s-14+\tfrac3{13}\theta^2
\ \le\ h_{ij}\ \le\
14-s+2\theta-\tfrac3{13}\theta^2. \tag{1}
$$

The concave expression $2\theta-3\theta^2/13$ is at most $13/3$. If it is at least four, then $\theta\ge(13-\sqrt{13})/3$. This lower bound is strictly greater than $\sqrt{26/3}$, since $(13-\sqrt{13})^2>78$.

### Larger class of size 15

The only possible odd values in (1) are 1 and 3. If $h_{ij}=1$, the lower bound forces $\theta=0$, contrary to the upper bound. If $h_{ij}=3$, the lower bound forces $|\theta|\le\sqrt{26/3}$ while the upper bound requires $2\theta-3\theta^2/13\ge4$. These two requirements are incompatible.

### Larger class of size 14

The only possible even values are 0, 2, and 4. The value 0 forces $\theta=0$ and then every $h_{ij}=0$. In that case $S^2=13I$, so the trace of $S$ forces both eigenvalues $\pm\sqrt{13}$ to occur. Thus the block attains ratio $R$.

Among the positive possibilities, 2 forces $|\theta|\le\sqrt{26/3}$ and 4 requires $2\theta-3\theta^2/13\ge4$. So all entries must take the same value $h\in\{2,4\}$, giving $S^2=13I+hS$. The roots of $x^2-hx-13$ are irrational conjugates, so their multiplicities in the integral characteristic polynomial are equal. Their sum is $h$, so the trace is $7h$, contrary to the zero diagonal.

### Larger class of size 13

If $\theta=0$, the block of $E$ is $13I-S^2$, with diagonal one and all off-diagonal entries of magnitude one by (1). Such a positive semidefinite matrix has rank one, since it is the Gram matrix of unit vectors with each pair collinear. Its eigenvalues are 13 and twelve zeros. Therefore $S^2$ has eigenvalues 0 and 13, and $S$ has both eigenvalues $\pm\sqrt{13}$ by its zero trace. This block attains ratio $R$.

For $\theta\ne0$, (1) permits only 1, 3, and 5. Values 1 and 5 cannot coexist, since 1 forces $|\theta|\le\sqrt{26/3}$ and 5 requires $2\theta-3\theta^2/13\ge4$.

Conjugate $S$ by a diagonal sign matrix to arrange that all degrees of its negative-edge graph $A$ are even. To do this, switch the set of original odd-degree vertices. That set has even cardinality. Switching it reverses an odd number of incident signs at each vertex in the set and an even number outside, since the graph has 13 vertices. This preserves each $h_{ij}$.

Let $q_{ij}$ count the negative triangles on pair $ij$, where the triangle sign is the product of its three Seidel entries. Modulo two,

$$
q_{ij}\equiv 11 A_{ij}+\sum_{k\ne i,j}(A_{ik}+A_{jk})
\equiv A_{ij}.
$$

Consequently $h_{ij}=11-2q_{ij}\equiv3-2A_{ij}\pmod4$.

- If all $h_{ij}\in\{1,3\}$, the congruence gives $S^2=11I+2S+J$.
- If all $h_{ij}\in\{3,5\}$, it gives $S^2=13I+4S-J$.

Both identities make $S$ commute with $J$. Let $b$ be the eigenvalue on the all-ones vector. The first identity allows $b=6,-4$. On the orthogonal complement the eigenvalues satisfy $x^2=11+2x$, so the two irrational conjugates have multiplicity six each and sum to a trace of 12. Trace zero would give $b=-12$. The second identity allows $b=0,4$. On the orthogonal complement the two irrational conjugates solve $x^2=13+4x$ and give trace 24, which would require $b=-24$. Both are impossible. The equal-multiplicity argument applies because the all-ones vector and its orthogonal complement are rational invariant subspaces.

In each possible class allocation, either the assumed spectral bound is impossible or a principal Gram block already attains ratio $R$. By principal interlacing, this proves the unrestricted lower bound.

## Witness

Let $A$ and $B$ be the real $13\times13$ circulants whose $(i,j)$ entries are negative when $(j-i)\bmod13$ belongs to $\{6,8,11,12\}$ and $\{0,1,2,3,6,10\}$ respectively. Use

$$
X=\begin{pmatrix} A&B\\-B^{\mathsf T}&A^{\mathsf T}\end{pmatrix}.
$$

The integer verifier checks that $XX^{\mathsf T}/2$ is the direct sum of two copies of $13I+S$, where $S$ is the quadratic-character matrix with $s_{ij}=\chi(j-i)$ over $\mathbf F_{13}$. It also checks $S\mathbf1=0$ and $S^2=13I-J$. Thus the extreme half-Gram eigenvalues are exactly $13\pm\sqrt{13}$.

Run **python3 check.py** from this directory to verify the sign rows in **witness.txt** and both Gram identities.
