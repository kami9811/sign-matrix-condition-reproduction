# Order 11 reduction to simple graphs

Suppose \(X\) is an \(11\times11\) sign matrix with \(\kappa_2(X)^2\le25/8\). Up to independent row sign flips, its Gram matrix has the form \(G=12I_{11}-J_{11}+4A\), where \(I_{11}\) is the identity, \(J_{11}\) is the all-ones matrix, and \(A\) is the adjacency matrix of a simple graph.

Flip rows to make their counts of negative entries even. Since 11 is odd, all rows can be normalized this way, and all Gram entries are then congruent to 11 modulo 4. Pair interlacing gives \((11+|c|)/(11-|c|)\le25/8\) for any off-diagonal entry \(c\). This implies \(|c|\le17/3\), leaving \(-5,-1,3\).

Suppose \(g_{12}=-5\) and let \((a,b)=(g_{1j},g_{2j})\) for another vertex \(j\). For a principal submatrix \(H\), any two Rayleigh quotients \(L=v^\mathsf THv/(v^\mathsf Tv)\) and \(U=w^\mathsf THw/(w^\mathsf Tw)\) must satisfy \(8U\le25L\). The following exclusions use the index order \((1,2,j)\), with vertices 1 and 2 interchangeable.

| \((a,b)\) | \(v\) | \(w\) | \(L\) | \(U\) |
| --- | --- | --- | --- | --- |
| \((-5,-5)\) | \((-1,-1,-1)\) | \((0,-1,1)\) | \(1\) | \(16\) |
| \((-5,-1)\) | \((-1,-1,-1)\) | \((-1,1,1)\) | \(11/3\) | \(17\) |
| \((-5,3)\) | \((-1,-1,0)\) | \((-1,1,1)\) | \(6\) | \(59/3\) |
| \((3,3)\) | \((-1,-1,1)\) | \((-1,1,0)\) | \(11/3\) | \(16\) |

Thus each additional vertex has type \((-1,-1),(-1,3)\), or \((3,-1)\). Suppose two have type \((-1,3)\). Let \(c\) denote their mutual Gram entry and use index order \((1,2,j,j')\). Again, interchanging 1 and 2 handles repeated type \((3,-1)\).

| \(c\) | \(v\) | \(w\) | \(L\) | \(U\) |
| --- | --- | --- | --- | --- |
| \(-5\) | \((0,-1,1,1)\) | \((-1,1,1,0)\) | \(11/3\) | \(17\) |
| \(-1\) | \((-1,-2,1,1)\) | \((-2,2,1,1)\) | \(5\) | \(18\) |
| \(3\) | \((-1,-1,0,0)\) | \((-1,1,1,1)\) | \(6\) | \(19\) |

All three cases also violate \(8U\le25L\), so at least seven vertices have type \((-1,-1)\).

The principal pair yields \(\lambda_{\min}(G)\le6\) and \(\lambda_{\max}(G)\ge16\). The ratio bound gives \(\lambda_{\min}(G)\ge128/25\) and \(\lambda_{\max}(G)\le75/4\). Compress \(G\) onto the orthonormal vectors \((e_1+e_2)/\sqrt2\) and \(k^{-1/2}\sum_{j\in S}e_j\), where \(S\) is the set of \(k\ge7\) vertices of type \((-1,-1)\) and \(e_j\) is coordinate vector \(j\). This gives
\[
Q=\begin{pmatrix}6&-\sqrt{2k}\\-\sqrt{2k}&b\end{pmatrix},\qquad b\le75/4.
\]
The eigenvalue bound requires \(Q-(128/25)I_2\) to be positive semidefinite, contrary to
\[
\det\bigl(Q-(128/25)I_2\bigr)
\le (22/25)(75/4-128/25)-14<0.
\]
Hence all off-diagonal entries belong to \(\{-1,3\}\), giving the claimed graph form.

Run `python3 verify_order11_reduction.py` for exact checks.
