# Equal parity sizes at the exceptional threshold and a gap at order 30

Write $m=k^2-1$ with $k\ge4$ even, $H=XX^\mathsf{T}/2=mI+S$, and $K=I-S$. The [parity and spectral reduction](../condition26/general.md) gives a lower bound $(k+1)/(k-1)$ for the **squared** condition number of a sign matrix of order $2m$. Equality requires parity classes of size $m,m$ on both axes.

Indeed, at or below that threshold the cited reduction allows either two size-$m$ cores or a larger block of size $m+1=k^2$. For the larger block $K^2=k^2I$, and $H=k^2I-K$ has both extreme eigenvalues $k^2-k,k^2+k$. Thus on the smaller block $E=k^2I-K^2$ is positive semidefinite as well. Its diagonal is 2. If $d_i$ is the negative degree of row $i$ of the smaller Seidel block $S$, its off-diagonal entries are
$$
E_{ij}=2S_{ij}-(S^2)_{ij},\qquad
(S^2)_{ij}\equiv (k^2-2)-2-2(d_i+d_j)\pmod4 .
$$
The off-diagonal entries therefore have magnitude two within a degree-parity class and vanish between classes. As a Gram matrix, $E$ switches within classes to $2J_x\oplus2J_y$. Both sizes are even by the handshake lemma and the even block order. Positivity of $K^2$ gives $x,y\le k^2/2$ and their sum is $k^2-2$, so the sizes are $k^2/2,k^2/2-2$. Over both blocks the eigenvalues of $K$ are $\pm k$ together with $0$ and a single $\epsilon 2$. The trace $2m$ and the even total multiplicity of $\pm k$ rule out $\epsilon=+1$ (that would imply $2k\mid 2k^2-4$). For $\epsilon=-1$ the multiplicities of $+k,-k$ are $k^2-2+k,k^2-2-k$, both even. Hence the rational square class of $\det H$ is $k^2+2$, contradicting $\det H=(\det X/2^m)^2$. The same proof applies to the column Gram.

## Order 30

The bound can be sharpened to
$$
\sqrt{\frac{16+\sqrt{18}}{12}}\ \le\ \kappa(30)\ \le\ \sqrt{\frac{11}{6}} .
$$
The [upper-bound witness](../condition-groups/README.md) was already available. To see the lower bound, suppose the squared condition number is less than $r_*=(16+\sqrt{18})/12$. This is below the ordinary threshold $(15+\sqrt{15})/(15-\sqrt{15})$, so the same parity reduction applies. In the unbalanced case the larger block again has extreme eigenvalues 12 and 20. The full spectrum of $H$ lies strictly between $16-\sqrt{18}$ and $16+\sqrt{18}$, since $12r_*=16+\sqrt{18}$ and $20/r_*>16-\sqrt{18}$. On the smaller block $E=16I-K^2\succ-2I$. Its diagonal is still two, so its off-diagonal entries have absolute value strictly below four. Their residues force $\pm2$ within the degree-parity classes and zero between them. A triangle of negative sign product would give a $3\times3$ submatrix of $E$ with smallest eigenvalue $-2$. Consequently each class switches to an all-positive block as before, and the same nonsquare determinant excludes the unbalanced case.

In the balanced case the reduction gives $K^2=16I-J$ and $K\mathbf 1=-\mathbf 1$ after switching. The adjacency $A=(J-K)/2$ has degree eight and $A^2=4I+4J$. Its graph is uniquely the triangular graph on the edges of $K_6$. A small exhaustive check below verifies uniqueness, so the two half-blocks are permutation equivalent. Write either block of $H$ as $H_0=16I-K$. Its eigenvalues are 17 once, 12 nine times and 20 five times, by the indicated square, constant line and trace. Thus $v_3(\det(2H_0))=9$.

For a nonsingular rational symmetric form $B$, the Hasse invariant at 3 of $B\oplus B$ equals $(\det B,\det B)_3=(-1,\det B)_3=(-1)^{v_3(\det B)}$. This follows by diagonalizing $B$ and pairing the within-copy factors. For $B=2H_0$ the invariant is $-1$, whereas the invariant of the identity is $+1$. No such $XX^\mathsf{T}$ exists. The exact minimum at order 30 is still open in this analysis.

### Finite check of the graph

Run **python3 -B check30.py** (Python 3.10+). The complement has parameters $(15,6,1,3)$. Fix one vertex. Its six neighbors induce a matching with three edges. Each of the eight remaining vertices chooses three neighbors, exactly one per matching edge. For any prescribed choice on two different edges there are exactly two outside vertices with that choice: the two chosen neighbors already have the root as one of their three common neighbors and none in the matching. The multiplicities of their three-bit words must therefore alternate between $t$ and $2-t$ by parity, for $t=0,1,2$. Each outside vertex has three neighbors outside. The checker tests all 19,355 labelled cubic graphs on those eight vertices for each $t$, and explicitly finds an isomorphism to the disjointness graph on the edges of $K_6$ for each surviving graph.
