# Lower bounds at twice an odd integer

For every odd $m\ge11$, let $\kappa(2m)$ be the smallest spectral condition number of a nonsingular real $2m\times2m$ sign matrix. Then

$$
\kappa(2m)^2\ \ge\
\begin{cases}
 (m+\sqrt m)/(m-\sqrt m), & m+1\text{ is not a square},\\[2pt]
 (k+1)/(k-1), &m+1=k^2.
\end{cases}
$$

In the second case $k$ is even. Below the first bound, a larger parity block must have size $m+1$ or $m$ and have the specific Seidel spectra derived below. The theorem includes every prime $m\ge11$ and in particular its order-26 bound is attained by the witness in the companion README.

## Spectral and parity constraints

Set $R=(m+\sqrt m)/(m-\sqrt m)$ and suppose $X$ has squared condition at most $R$. Write $H=XX^{\mathsf T}/2=mI+S$ and $a=\lambda_{\min}(H)$. The positive semidefinite matrix

$$
E=(H-aI)(RaI-H)=fI+\theta S-S^2
$$

has $f=(m-a)(Ra-m)=m+\theta-c\theta^2$ with $\theta=(R+1)a-2m$ and $c=(m-1)/(4m)$. Thus $f\le m^2/(m-1)<m+2$.

Split the rows by parity of their number of negative entries. Within a class the off-diagonal entries of $S$ are odd. Across classes they are even. A row of the larger class already spends at least $m-1$ on its squared correlations within that class. By the diagonal of $E$, it cannot spend an additional four to support a nonzero mixed correlation. Hence the mixed block vanishes. The same budget shows the larger class has size $s\le m+2$, so the smaller class has size at least $m-2$. An internal entry of magnitude at least three would spend at least $(m-3)+8$ in its row. Both blocks therefore have off-diagonal entries $\pm1$.

In a block of size $s$, put $h_{ij}=s_{ij}(S^2)_{ij}$ for $i\ne j$. Its parity is $s-2$ modulo two. Each diagonal of the corresponding block of $E$ is $f-s+1$. The two-coordinate condition $|E_{ij}|\le f-s+1$ gives

$$
s-m-1+c\theta^2\le h_{ij}\le m+1-s+2\theta-c\theta^2. \tag{1}
$$

We will use two bounds on $2\theta-c\theta^2$. For every $\theta$ it is at most $1/c<5$. When $|\theta|\le\sqrt{2/c}$ it is strictly less than four. Indeed it is increasing up to $1/c>\sqrt{2/c}$, and at $\sqrt{2/c}$ it equals $2\sqrt{2/c}-2<4$ since $m>9$.

## Even and maximal sizes

When $s=m+2$, (1) allows only the odd values 1 and 3. The former forces $\theta=0$, contradicting the upper bound. The latter forces both $|\theta|\le\sqrt{2/c}$ and $2\theta-c\theta^2\ge4$, also impossible.

When $s=m+1$, the admissible even values are 0, 2, and 4. Zero forces $\theta=0$ and all $h_{ij}=0$, so $S^2=mI$. The eigenvalues $\pm\sqrt m$ both occur by zero trace and give block ratio $R$. Values 2 and 4 cannot coexist by the quadratic gap, since 2 forces $|\theta|\le\sqrt{2/c}$ and 4 forces $2\theta-c\theta^2\ge4$.

Constant $h=2$ gives $S^2=mI+2S$ with roots $1\pm\sqrt{m+1}$. If these are irrational, they must have the same multiplicity in the integral characteristic polynomial, violating zero trace. If $m+1=k^2$, both roots occur by zero trace, and the block ratio is $(k+1)/(k-1)$.

Constant $h=4$ gives roots $2\pm\sqrt{m+4}$. Irrational roots violate trace zero by the same conjugacy argument. If $m+4=k^2$, trace zero would give $k\mid2(m+1)$ and hence $k\mid6$. Here $k$ is odd and $k\ge5$, so this is impossible.

## Odd size

When $s=m$ and $\theta=0$, the positive semidefinite block $mI-S^2$ has diagonal one and its off-diagonal entries have magnitude one. Its rank is one because it is the Gram of pairwise collinear unit vectors. The Seidel block therefore has eigenvalues $0,\pm\sqrt m$, with both signs occurring by zero trace, so its ratio is $R$.

Suppose now $\theta\ne0$. The admissible odd values are 1, 3, and 5. Values 1 and 5 cannot coexist by the same quadratic gap. Both classes have size $m$. Work in each class separately and switch its original odd-degree vertices in the negative-edge graph $A$. The switching set has even cardinality. Because the order of the graph is odd, this toggles degree parity exactly at its members, arranging that every degree is even. The values $h_{ij}$ are preserved under diagonal sign conjugation.

Let $q_{ij}$ count the negative triangles on pair $ij$. The parity of their signs gives

$$
q_{ij}\equiv(m-2)A_{ij}+\sum_{k\ne i,j}(A_{ik}+A_{jk})\equiv A_{ij}\pmod2.
$$

Thus $h_{ij}=m-2-2q_{ij}\equiv m-2-2A_{ij}\pmod4$. Using the two allowed sets of $h$ gives the identities below.

| $m\bmod4$ | Permitted $h$ | Identity |
|---|---|---|
| 1 | 1, 3 | $S^2=(m-2)I+2S+J$ |
| 1 | 3, 5 | $S^2=mI+4S-J$ |
| 3 | 1, 3 | $S^2=mI+2S-J$ |
| 3 | 3, 5 | $S^2=(m-2)I+4S+J$ |

In each case $S$ commutes with $J$. Write $b\in\mathbb Z$ for its eigenvalue on the all-ones vector. On its rational orthogonal complement, the indicated quadratic roots have equal multiplicities whenever they are irrational conjugates.

1. The first identity has complementary roots $1\pm\sqrt{m-1}$ and row equation $b^2-2b=2(m-1)$. Irrational roots force $b=-(m-1)$ by trace zero, violating the row equation. If $m-1=k^2$, the trace gives $b=-k^2-dk$, with $d$ the difference of the complementary multiplicities. Both $k,d$ are even, so $2k\mid b$. But the row equation would give $b=1\pm\sqrt{2k^2+1}$, both nonzero and of magnitude less than $2k$ for $k>2$.
2. The second identity has complementary roots $2\pm\sqrt{m+4}$ and row roots $b=0,4$. Irrational roots force $b=-2(m-1)$, impossible. Otherwise $m+4=k^2$ with $k\ge5$ odd. Trace zero gives $b\equiv10\pmod k$. The only possibility is $k=5$, $b=0$, and $m=21$.
3. The third identity has complementary roots $1\pm\sqrt{m+1}$ and row roots $b=0,2$. Irrational roots force $b=-(m-1)$, impossible. Otherwise $m+1=k^2$ with $k$ even and trace zero gives $b\equiv2\pmod k$. Hence $b=2$ and the complementary multiplicities differ by $-k$. Both roots occur since $m-1=k^2-2>k$ for $k\ge4$. The block ratio is $(k+1)/(k-1)$.
4. The fourth identity has complementary roots $2\pm\sqrt{m+2}$ and row equation $b^2-4b=2(m-1)$. Irrational roots force $b=-2(m-1)$, violating the row equation. Otherwise $m+2=k^2$, with $k\ge5$ odd. The trace gives $b\equiv6\pmod k$ and the row equation then gives $k\mid18$. The only possibility is $k=9$, which gives $m=79$. Its row equation has irrational roots $2\pm\sqrt{160}$, excluding an integral $b$.

## Sign obstruction at $m=21$

The remaining size-21 case has $S^2=21I+4S-J$ and $S\mathbf1=0$ for both Seidel blocks. Denote the two switched Seidel blocks by $S_1,S_2$ and let $H_i=21I+S_i$. The eigenvalues of $H_i$ on $\mathbf1^\perp$ are 18 and 28 and it acts by 21 on $\mathbf1$. Thus

$$
H_i^{-1}=\frac{25I-S_i}{504}-\frac{J}{10584}.
$$

The switching preserves the existence of a sign factor. Every column $x=(u,v)$ of such a factor would have $x^{\mathsf T}(XX^{\mathsf T})^{-1}x=1$. Applying the displayed inverse formula in the two blocks gives

$$
(\mathbf1^{\mathsf T}u)^2+(\mathbf1^{\mathsf T}v)^2
=21(42-u^{\mathsf T}S_1u-v^{\mathsf T}S_2v).
$$

Since $-1$ is a nonsquare modulo 3 and modulo 7, both column sums are divisible by 21. Each sum is odd and has absolute value at most 21, so it equals $\pm21$. Every sign column is constant on each of the two classes, making the factor singular.

## Comparison with the variance bound

Write a squared ratio as $(m+t)/(m-t)$ with $0\le t<m$. The diagonal variance constraint by itself only gives $t^2\ge m^2(m-1)/(m^2+m-1)$, using the baseline $m-1$ in a larger row-parity class. The theorem strengthens this to $t^2\ge m$ outside the square-successor family and $t^2\ge m^2/(m+1)$ inside it.

The exceptional odd-size Seidel identities do occur for infinitely many abstract Gram blocks. For $k=2^r$, choose a nondegenerate alternating bilinear form $B$ on $\mathbb F_2^{2r}$ and let $K_{xy}=(-1)^{B(x,y)}$. Then $K$ is symmetric with diagonal one and $K^2=k^2I$. Delete the zero-vector row and column from $I-K$ to obtain $S\mathbf1=2\mathbf1$ and $S^2=mI+2S-J$ for $m=k^2-1$. Two copies of $mI+S$ therefore have the stated smaller ratio. Realizing such a Gram with a nonsingular sign factor is a separate question.
