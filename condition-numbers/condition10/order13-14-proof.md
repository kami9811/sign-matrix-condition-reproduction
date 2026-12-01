# Minimum spectral condition numbers of orders 13 and 14

Write \(\kappa_2(X)=\sigma_{\max}(X)/\sigma_{\min}(X)\) for a nonsingular sign matrix \(X\). If \(G=XX^\mathsf T\), then \(\kappa_2(X)^2=\lambda_{\max}(G)/\lambda_{\min}(G)\).

| Order | Minimum \(\kappa_2(X)^2\) | Gram eigenvalues at equality |
| ---: | ---: | --- |
| 13 | \(25/12\) | 12 with multiplicity 12, 25 with multiplicity 1 |
| 14 | \(13/6\) | 12 with multiplicity 12, 26 with multiplicity 2 |

## Order 13

Assume \(\kappa_2(X)^2\le25/12\). Pair interlacing rules out \(|g_{ij}|\ge5\) because \(18/8>25/12\). Flip row signs so that every row has an even number of negative entries. Then \(g_{ij}\equiv13\pmod4\), so the only off-diagonal possibilities are \(1,-3\). Write \(G=12I_{13}+J_{13}-4A\), where \(I_{13}\) is the identity, \(J_{13}\) is the all-ones matrix, and \(A\) is the adjacency matrix of the graph whose edges correspond to \(-3\).

A triangle would give a principal Gram eigenvalue ratio \(16/7>25/12\). An induced claw would give eigenvalues \(12,12,14\pm\sqrt{28}\), and its ratio is greater than \(25/12\) because \(37\sqrt{28}>182\). Thus a vertex of degree at least three is impossible, since any three of its neighbors would either produce a triangle or induce the leaves of a claw. Every component is a path or a cycle.

An induced path on five vertices has Rayleigh quotients 8 on \((-1,-1,0,1,1)\) and \(93/5\) on \((1,-1,1,-1,1)\). Their ratio \(93/40\) excludes that path. An induced four-cycle yields ratio \(20/8\), and cycles of length at least six contain an induced five-vertex path. To rule out a five-cycle component, take a vector equal to 2 on the five cycle vertices and \(-1\) on the other eight. Its squared norm is 28 and its Gram quadratic form is at most \(180+160-160=180\). The first term is the contribution of the cycle, the middle term bounds the contribution of the complementary principal block using the fact that each off-diagonal entry is at most 1, and the last term comes from the cross entries, which are all 1. Hence \(\lambda_{\min}(G)\le45/7\), while a pair on a cycle edge gives \(\lambda_{\max}(G)\ge16\). This violates the ratio bound.

All components are now paths on at most four vertices. Consequently the number of edges \(e\) is at most \(\lfloor3\cdot13/4\rfloor=9\). The all-ones Rayleigh quotient gives \(\lambda_{\max}(G)\ge25-8e/13\ge253/13\). If there is an induced three-vertex path, its Gram eigenvalues are \(12,(27+\sqrt{73})/2,(27-\sqrt{73})/2\), by separating the antisymmetric vector on its endpoints. Then
\[
\lambda_{\max}(G)\ge253/13>
\frac{25}{12}\frac{27-\sqrt{73}}2
\ge \frac{25}{12}\lambda_{\min}(G),
\]
a contradiction. Thus all nontrivial components are edges, and \(e\le6\). If at least one such edge exists, its pair gives \(\lambda_{\min}(G)\le10\) while the all-ones quotient now gives \(\lambda_{\max}(G)\ge277/13>(25/12)10\). The graph must therefore be empty.

A sign factor of \(12I_{13}+J_{13}\) comes from the point-line incidence matrix of the projective plane over \(\mathbb F_3\). Set an entry to \(-1\) when a point lies on a line and \(+1\) otherwise. Each line contains 4 points and any two lines intersect in one point, so their sign rows differ in exactly 6 columns and have inner product 1. The verifier constructs the points and lines directly using one representative per nonzero vector direction in \(\mathbb F_3^3\).

## Order 14

Assume \(\kappa_2(X)^2\le13/6\). Pair interlacing rules out \(|g_{ij}|\ge6\) because \(20/8>13/6\). Partition the rows by parity of their number of negative entries. Two rows from the same class differ in an even number of coordinates, so their inner product is congruent to 2 modulo 4. Thus all same-class off-diagonal entries are \(\pm2\).

One parity class has at least seven rows. Its principal submatrix on seven vertices has diagonal 14 and off-diagonal entries \(\pm2\). Switch signs to make the first row's off-diagonal entries positive. The remaining negative entries determine a simple graph on six vertices. The verifier finds all 156 orbits by iterating the \(2^{15}\) edge masks and marking all vertex permutations of each new representative. For each Gram block \(H\), it tests the exact definiteness of \(13I_7\otimes H-6H\otimes I_7\). Of the 156 blocks, the matrix is indefinite in 155 cases and singular positive semidefinite only for the all-positive block \(12I_7+2J_7\). Hence the global extreme eigenvalues are bounded by \(\lambda_{\max}(G)\ge26\) and \(\lambda_{\min}(G)\le12\). The ratio bound then forces \(\lambda_{\max}(G)=26\) and \(\lambda_{\min}(G)=12\).

An entry of magnitude 4 or a negative-product triangle within either parity class would force \(\lambda_{\min}(G)\le10\). Thus both parity classes are switchable to positive off-diagonal signs, and cross entries vanish. A positive block of size \(m\) has eigenvalue \(12+2m\), so neither class can have size greater than 7. This fixes the equality Gram matrix up to signed row permutations.

Use circulant \(7\times7\) matrices \(A,B\). Set \(A_{ij}=-1\) when \(j-i\) modulo 7 belongs to \(\{0,1,3\}\), and \(A_{ij}=1\) otherwise. Set \(B=J_7-2I_7\). The six nonzero ordered differences from the three-element support are all distinct modulo 7, so \(AA^\mathsf T=8I_7-J_7\). Also \(BB^\mathsf T=4I_7+3J_7\). Circulant matrices commute with each other and their transposes, so
\[
X=\begin{pmatrix}A&B\\-B^\mathsf T&A^\mathsf T\end{pmatrix}
\]
has Gram matrix equal to two copies of \(12I_7+2J_7\).

## A sparsity criterion for the Barba Gram matrix

For any \(n\equiv1\pmod4\), normalize signs to make every Gram entry congruent to 1 modulo 4. Let \(c=\max_{i<j}|g_{ij}|\) and \(L=\sum_{i<j}(1-g_{ij})\). A principal pair gives \(\lambda_{\min}(G)\le n-c\), and the all-ones Rayleigh quotient gives \(\lambda_{\max}(G)\ge2n-1-2L/n\). Therefore a nonconstant off-diagonal Gram matrix satisfying
\[
\kappa_2(X)^2 \le R=\frac{2n-1}{n-1}
\]
must satisfy \(L\ge nR(c-1)/2\). In the specific case of entries \(1,-3\) with a nonempty defect graph, this means that its edge count is at least \(nR/4\), which exceeds \((n-1)/2\). A matching of such defects consequently cannot meet the Barba Gram condition number.

Run `python3 verify_order13_14.py` for all exact graph arithmetic and sign witness checks.
