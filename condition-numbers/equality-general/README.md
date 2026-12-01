# Ordinary equality and an isolated lower bound at twice an odd order

Let $m\ge11$ be odd and suppose $m+1$ is not a square. Define
$$
R_m=\frac{m+\sqrt m}{m-\sqrt m},
\qquad
R_m^+=\frac{m+\sqrt{m+1/100}}{m-\sqrt{m+1/100}}.
$$
If a $2m\times2m$ sign matrix has squared spectral condition number at most $R_m^+$, its row and column Grams, after independent signed permutations on the two axes, both have the form
$$
2\,\operatorname{diag}(mI+S_1,mI+S_2),
\qquad S_i^2=mI-J,
$$
where the $S_i$ are Seidel matrices and may differ between axes. Therefore its squared condition number is exactly $R_m$. A Seidel matrix here is symmetric, with diagonal zero and off-diagonals $\pm1$.

In particular, equality requires $m$ to be a sum of two integer squares. Every ordinary order with $m\equiv3\pmod4$ or a prime $p\equiv3\pmod4$ to odd exponent in $m$ satisfies the strict improved lower bound $\kappa(2m)^2>R_m^+$. This gives an infinite family even with $m\equiv1\pmod4$, for example $m=21(4j+1)^2$ for $j\ge0$. The result includes square $m$ in the stated range. The distinct case with $m+1$ square is outside this theorem.

## The inflated spectral window

Set $t^2=m+\eta$ with $\eta=1/100$, and let $a$ be the minimum eigenvalue of $H=XX^\mathsf T/2=mI+S$. Put $c=(m^2-t^2)/(4m^2)$, $e=\eta/m$, and $\theta=(R_m^++1)a-2m$. Positive semidefiniteness of $(H-aI)(R_m^+aI-H)$ gives
$$
E=fI+\theta S-S^2\succeq0,
\qquad f=t^2+(1+e)\theta-c\theta^2 .
$$
For $m\ge11$ we have $227/1000<c<1/4$ and $0<e<1/1000$, hence $f<m+2$. The negative-entry parities divide the rows into two classes. Entries of $S$ within a class are odd off the diagonal, and mixed entries are even. Each row of the larger class spends at least $m-1$ of the squared-correlation budget $f$ within its class. A nonzero mixed entry would add at least four, so the mixed block vanishes. The classes have sizes at most $m+2$ and at least $m-2$. A within-class entry of magnitude at least three would add at least eight above its row's baseline of at least $m-3$. Thus the two blocks of $S$ are Seidel matrices.

In a block of size $s$, let $h_{ij}=S_{ij}(S^2)_{ij}$ for $i\ne j$. It is congruent to $s-2$ modulo two. The two-coordinate principal minors of $E$ imply $|h_{ij}-\theta|\le f-s+1$. Complete the square with $\tau=\theta-e/(2c)$, and put $\delta=3/200$. The errors $\eta+e^2/(4c)$ and $\eta+e/c+e^2/(4c)$ are both less than $\delta$. Thus
$$
s-m-1-\delta+c\tau^2
\ \le h_{ij}\le\
m+1-s+\delta+2\tau-c\tau^2. \tag{1}
$$
The quadratic $g(\tau)=2\tau-c\tau^2$ is at most $1/c$. When $c\tau^2\le 2+\delta$, we have $|\tau|<3$ and $g(\tau)<6-9(227/1000)<4-\delta$. If $c\tau^2\le\delta$, then $|\tau|<26/100$ and $|\theta|<27/100$.

For the larger size $s=m+2$, (1) admits only the odd values 1 and 3. The former implies $c\tau^2\le\delta$ and $g(\tau)\ge2-\delta$, which is impossible since $g(\tau)\le2|\tau|$. The latter implies $c\tau^2\le2+\delta$ and $g(\tau)\ge4-\delta$, which is also impossible. At $s=m+1$, (1) permits 0, 2 and 4. If 0 occurs, $c\tau^2\le\delta$, so (1) forces all entries to be zero. The other two values cannot coexist since 2 gives $c\tau^2\le2+\delta$ and 4 requires $g(\tau)\ge4-\delta$. If all values are 2 or all are 4, then $S^2=mI+hS$ for $h=2$ or 4. The trace arguments for these constant cases use only that identity and exclude them when $m+1$ is not a square. [General lower-bound proof](../condition26/general.md)

## Why the unbalanced conference split cannot have a sign factor

In the remaining $s=m+1$ case the larger Seidel block is a symmetric conference matrix with square $mI$. Switch its first row positive. The remaining $m$ rows then have the same negative degree $(m-1)/2$ in their principal submatrix by orthogonality to the first row. Since $m$ is odd, the sum of those degrees is even only if $m\equiv1\pmod4$.

Let $B$ be the smaller Seidel block, of size $s=m-1$. Because 0 occurred in the larger block, $|\tau|<26/100$ and $|\theta|<27/100$. The bounds (1) for $B$ give $(B^2)_{ij}\in\{0,2,-2\}$. If $d_i$ is the negative degree in row $i$ of $B$, then
$$
(B^2)_{ij}\equiv s-2-2(d_i+d_j)\pmod4
$$
by counting the products with one negative factor. Since $s\equiv0\pmod4$, equal degree parities give entries $\pm2$, and opposite parities give zero.

Let $F=mI-B^2$. On one degree parity class, it has diagonal 2 and off-diagonal entries $\pm2$. If a triangle has negative product of its three signs, its principal submatrix in $F$ has minimum eigenvalue $-2$, by switching to all negative off-diagonals. But on that triple $E=F+(f-m)I+\theta B$. The perturbation has operator norm at most $|f-m|+2|\theta|<1$ by the stated rational bounds, contrary to $E\succeq0$. Hence all triangles within each parity class have positive sign product. Switching signs relative to a first vertex makes each class block all positive, also for sizes one and two.

It follows that $F$ switches to $2J_k\oplus2J_l$, with $k+l=m-1$. Positivity of $B^2$ gives $2k,2l\le m$, so $k=l=(m-1)/2$. The spectrum of $B^2$ consists of 1 twice and $m$ the remaining $m-3$ times. Zero trace of $B$ then forces eigenvalues $1,-1$ once each and $\sqrt m,-\sqrt m$ equally often. For irrational $\sqrt m$ this follows from algebraic conjugacy. For integral $\sqrt m>2$ the trace contribution from the two eigenvalues of magnitude one is too small to offset a nonzero imbalance of the other pair. The larger conference block has $\sqrt m,-\sqrt m$ equally often by trace zero. Thus
$$
\det H=(m^2-m)^{m-1}(m^2-1).
$$
The first factor is an integer square and the second lies strictly between $(m-1)^2$ and $m^2$. This contradicts $\det H=(\det X/2^m)^2$.

## Balanced split and the order-42 residue

For $s=m$, inequality (1) allows $h=-1,1,3,5$. If $-1$ occurs in either half, then $c\tau^2\le\delta$ and (1) permits only $-1,1$ in both. Switch each odd block so its negative degrees are even. Counting negative triangles on $ij$ then gives $h_{ij}\equiv m-2-2A_{ij}\pmod4$, where $A_{ij}=1$ marks a negative edge. For $m\equiv1\pmod4$ this forces $(S^2)_{ij}=-1$ off the diagonal, giving $S^2=mI-J$ in each half.

For $m\equiv3\pmod4$ the signs reverse and give $S^2=(m-2)I+J$. The constant line is $S$-invariant with eigenvalue $b$ satisfying $b^2=2m-2$. The complementary eigenvalues are $\pm\sqrt{m-2}$. If they are irrational, their multiplicities agree and trace zero would force $b=0$. If $m-2=u^2$, trace zero instead forces $u\mid b$, which is incompatible with $b^2=2u^2+2$ for $u\ge3$. So this alternative fails.

If $-1$ does not occur, 1 and 5 cannot coexist by the same quadratic gap. The Eulerian switching then gives exactly the four identities in the ordinary lower-bound proof. Their trace arguments exclude all such cases under the present hypothesis except the formal $m=21$ identity $S^2=21I+4S-J$, with $S\mathbf1=0$. This identity gives the half-Gram eigenvalues 18, 21 and 28, and each half has a simple eigenvalue 21 with constant eigenvector. Apply the same inflated-window reductions to $X^\mathsf T$, whose Gram has the same spectrum. The unbalanced case has already been excluded, and $m=21$ cannot have the $S^2=21I-J$ case because its eigenvalues would differ. Thus the row and column constant eigenspaces both have eigenvalue 21 for $XX^\mathsf T/2$ and $X^\mathsf T X/2$. Their $2\times2$ quotient in $X$ would have two integer entries whose squares sum to 42. This is impossible modulo 3, since both would then be divisible by 3 and $9$ does not divide $42$. [Four Eulerian identities and their trace exclusions](../condition26/general.md#odd-size)

## An exact criterion for sign-factor attainment

If the balanced ordinary core satisfies $S^2=mI-J$, its eigenvalues are $0,\pm\sqrt m$, and the latter two have equal multiplicities by trace zero. Its constant line is its kernel, and adjoining a row and column of off-diagonal ones gives a symmetric conference matrix of order $m+1$. Apply the same construction to both axes. The identity
$$
(XX^\mathsf T)X=X(X^\mathsf TX)
$$
shows that $X$ maps the two-dimensional constant eigenspace on the column side to the one on the row side. Consequently each of its four sign blocks has constant row and column sums, and the two sums in one block agree by summing its entries. On the orthonormal basis of normalized class indicators, $X$ acts as the matrix of those sums. Its Gram is $2mI_2$, so by switching and reordering entire classes one may put the sums in the form
$$
\begin{pmatrix}a&b\\-b&a\end{pmatrix},
\qquad a,b\text{ positive odd},\qquad a^2+b^2=2m.
$$
This also proves $m=((a+b)/2)^2+((a-b)/2)^2$. In particular, for a prime $p\equiv3\pmod4$, a sum of two squares has even $p$-valuation by repeated reduction modulo $p$.

There is a finite, exact block criterion with no assumption of circulancy or isomorphism among conference graphs. Put $k=(m-a)/2$, $\ell=(m-b)/2$, and
$$
L=\frac{m-1}{2}I+\frac{m+1-a-b}{2}J .
$$
Attainment is equivalent to the existence of four $m\times m$ binary matrices $A,B,C,D$ with both row and column degrees $k,\ell,\ell,k$, respectively, such that
$$
AC^\mathsf T=BD^\mathsf T,\qquad A^\mathsf TB=C^\mathsf TD,
$$
and each of
$$
L-AA^\mathsf T-BB^\mathsf T,\quad
L-CC^\mathsf T-DD^\mathsf T,\quad
L-A^\mathsf TA-C^\mathsf TC,\quad
L-B^\mathsf TB-D^\mathsf TD
$$
is a conference graph adjacency. Here a matrix is a conference graph adjacency if it is a simple adjacency matrix with Seidel matrix $T=J-I-2A_{\rm graph}$ satisfying $T^2=mI-J$.

In one direction the four binary blocks come from the normalized sign matrix. In the other direction set
$$
X=\begin{pmatrix}J-2A&J-2B\\-J+2C&J-2D\end{pmatrix}.
$$
For a binary block $U$ of constant degree $d$, $(J-2U)(J-2U)^\mathsf T=4UU^\mathsf T+(m-4d)J$. Expansion then gives the four diagonal Gram conditions, and the mixed Gram blocks vanish by the two stated product identities. This gives exactly the required conference cores and the optimal condition number. Existence of a conference matrix alone leaves the binary block criterion to be solved.

Run **python3 -B check.py** to verify the numerical margins by rational arithmetic and the block criterion on the order-26 and order-50 witnesses.
