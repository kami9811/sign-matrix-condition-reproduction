# Sign matrices from two choices of sign on projective half-rays

Let $p\equiv1\pmod4$ be prime and write $p=a^2+b^2$ with $a$ even and $b$ odd. There is an explicit sign matrix of order $2p^2$ with squared condition number

$$
\frac{p+b^2}{p-b^2}.
$$

In particular it attains the [unrestricted lower bound](../condition26/general.md) at every prime $p=a^2+1$, giving $\kappa(2p^2)=\sqrt{(p+1)/(p-1)}$. Examples include $p=5,17,37,101,197,257,401,577,677$. Infinitude of these exact equality orders would follow from the open infinitude of primes of the form $a^2+1$.

## Projective conference matrix

Write $F=\mathbb F_{p^2}$ as a two-dimensional vector space over $\mathbb F_p$. Let $\chi$ be the quadratic character on $\mathbb F_p$, with $\chi(0)=0$, and let $\eta$ be the quadratic character on $F$. On projective line representatives $u_i\in F^\times$ use

$$
D_{ij}=\chi(\det_{\mathbb F_p}(u_i,u_j)).
$$

This is the symmetric Paley conference matrix of order $p+1$, so $D^2=pI$. With the usual slope representatives its finite block has entries $\chi(j-i)$, zero row sums, and squared Gram $pI-J$. The remaining row and column use ones, which gives the identity for $D$. Changing vector representatives only conjugates by diagonal signs and permutes. The two-circulant form of this conference matrix is classical. [Goethals–Seidel, *Orthogonal matrices with zero diagonal*, Theorems 2.1 and 2.3](https://doi.org/10.4153/CJM-1967-091-8)

Here is a choice that specifies its two halves. Let $g$ generate $F^\times$, let $t$ be a nonsquare in $\mathbb F_p^\times$, and set $v=t g^2$ and $h=(p+1)/2$. The two lists of representatives are

$$
u_i=v^i,\qquad w_i=g v^i,\qquad 0\le i<h.
$$

They give all projective directions. The $u_i$ are squares in $F$ and the $w_i$ are nonsquares. Multiplication by $v$ has square determinant over $\mathbb F_p$. Moreover $v^h=t^h g^{p+1}$ is a square scalar in $\mathbb F_p$ because $h$ is odd and both factors are nonsquares. Thus simultaneous cyclic shifts preserve every block of $D$. Multiplication by $g$ has nonsquare determinant, so the second diagonal block is the negative of the first. The corresponding quotient of $D$ on the two class-constant vectors is

$$
\begin{pmatrix}a_0&b_0\\b_0&-a_0\end{pmatrix}.
$$

The first block has zero diagonal and $h-1$ other entries in each row, so $a_0$ is even. The mixed block has $h$ entries per row, so $b_0$ is odd. The matrix identity gives $a_0^2+b_0^2=p$. Uniqueness of the prime sum-of-two-squares representation gives $a_0^2=a^2$ and $b_0^2=b^2$.

## Two sign words

Choose signs $\alpha_0,\ldots,\alpha_{h-1}$ with sum one. Each nonzero element of $F$ has a unique representation $s u_i$ or $s w_i$ with $s\in\mathbb F_p^\times$. Define

$$
f_\pm(0)=1,\qquad f_\pm(su_i)=\alpha_i,\qquad
f_\pm(sw_i)=\pm\chi(s).
$$

Let $P,Q$ be the additive developments, with entries respectively $f_+(y-x)$ and $f_-(y-x)$. The sign matrix is

$$
X=\begin{pmatrix}P&Q\\-Q^{\mathsf T}&P^{\mathsf T}\end{pmatrix}.
$$

The two circulants commute, so the mixed blocks of $XX^{\mathsf T}$ vanish.

For the nontrivial additive character $x\mapsto e^{2\pi i\det(r,x)/p}$, $r\ne0$, the contribution of the common part of the words is $p\alpha_i$ if the direction of $r$ is $u_i$, and zero if it is a $w_i$. This follows by summing over each line and using $1-\sum_i\alpha_i=0$. The part on the $w_i$ contributes opposite signs in the two transforms. Its transform is the quadratic Gauss sum over $\mathbb F_p$ times the row sum of the corresponding $D$ block, up to the character of the scalar that relates $r$ to its representative. The Gauss sum has squared magnitude $p$. Taking the average of the two squared transform magnitudes therefore gives $p^2+p b^2$ on the $u$ directions and $p a^2=p^2-p b^2$ on the $w$ directions. At the trivial character both word sums are $p$. Thus each half-Gram block has eigenvalues $p^2$ and $p^2\pm p b^2$, and both extremes occur.

Equivalently, the half-Gram is the direct sum of two copies of $p^2 I+b^2 S$, where $S_{xy}=\eta(y-x)$. The Fourier transform of $\eta$ is $p$ on the $u$ directions and $-p$ on the $w$ directions. This follows by the same line summation since $\eta$ is constant on each projective ray away from zero, with equally many positive and negative directions.

## Exact replay

Run **python3 -B square_fields.py**. The verifier builds the words and checks all additive autocorrelations by integer arithmetic. It exercises exact equality at orders 50, 578, and 2738, and the general unequal-leg spectrum at order 338. It also checks an independent order-242 equality pair from a finite multiplicative half-ray search over $\mathbb F_{11}[t]/(t^2+1)$.

The order-242 negative masks in the coefficient encoding $x+11y\leftrightarrow x+yt$ are

- **2252373463663924168866169394781028352**
- **2119255871956429575868265330008319428**

Its squared condition is $6/5$. This finite certificate does not use the preceding $p\equiv1\pmod4$ construction. The [optional asymptotic consequence](near-equality.md) concerns near-equality on an unconditional infinite subsequence.
