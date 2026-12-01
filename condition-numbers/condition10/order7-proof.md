# Minimum spectral condition number of order 7

The minimum of \(\kappa_2(X)=\sigma_{\max}(X)/\sigma_{\min}(X)\) over \(7\times7\) sign matrices is \(\sqrt3\). A singular matrix has infinite condition number. The row Gram spectrum at equality is \(4,4,4,4,9,12,12\).

## Lower bound and equality

Let \(G=XX^\mathsf T\) and suppose its eigenvalue ratio \(\kappa_2(X)^2\) is at most \(3\). If two different rows have inner product \(c\) with \(|c|\ge5\), their principal Gram matrix has eigenvalue ratio \((7+|c|)/(7-|c|)\ge6\). Interlacing rules this out.

Flipping a length-7 row reverses the parity of its count of negative entries. Flip rows to make all counts even, preserving the Gram spectrum. Any two rows then differ in an even number of coordinates, so every inner product is congruent to 7 modulo 4. The remaining off-diagonal possibilities are \(-1\) and \(3\). Write \(G=8I_7-J_7+4A\), where \(A\) is the graph adjacency matrix with an edge for each inner product 3, \(I_7\) is the identity, and \(J_7\) is the all-ones matrix.

A triangle would give a principal Gram matrix with eigenvalues \(13,4,4\) and ratio \(13/4>3\). An induced three-vertex path would give eigenvalues \(8,(13+\sqrt{73})/2,(13-\sqrt{73})/2\) by splitting into the antisymmetric direction on the two endpoints and its orthogonal complement. Its ratio exceeds 3 because \(2\sqrt{73}>13\). A graph with a vertex of degree at least two contains a triangle or such a path. Thus \(A\) is a matching of \(k\) edges and \(t=7-2k\) isolated vertices.

If \(k=0\), the ratio for \(8I_7-J_7\) is 8. For \(1\le k\le3\), take the unit vectors constant on the matched and isolated vertices, respectively, and zero outside their indicated sets. Their span is invariant, and the Gram operator on it is
\[
Q_k=\begin{pmatrix}12-2k&-\sqrt{2kt}\\-\sqrt{2kt}&8-t\end{pmatrix}.
\]
For \(k=1\), its diagonal entries are 10 and 3, so Rayleigh quotients give \(\kappa_2(X)^2\ge10/3>3\).

For \(k\ge2\), the difference of the indicator vectors of two edges has eigenvalue 12, and endpoint coordinate differences across an edge have eigenvalue 4. Thus \(\kappa_2(X)^2\ge3\). If \(k=2\), then \(\det(Q_2-4I_2)=4\cdot1-12<0\), so the minimum Gram eigenvalue is below 4 and the ratio exceeds 3. If \(k=3\), then \(Q_3\) has eigenvalues 4 and 9. Differences within the three edges supply three eigenvalues 4, and differences between edge indicators supply two eigenvalues 12. The only equality Gram shape up to signed permutations is therefore the graph of three disjoint edges and one isolate.

## Sign witness

Use one all-positive row. In the other six rows, place \(+1\) on the following column sets and \(-1\) elsewhere, numbering columns from 0 to 6:
\[
\{0,1,2\},\ \{0,1,3\},\quad\{0,4,5\},\ \{1,4,5\},\quad\{2,3,4\},\ \{2,3,5\}.
\]
Consecutive pairs share two positive columns and have inner product 3. Rows from different pairs share one positive column and have inner product \(-1\). The all-positive row has inner product \(-1\) with each other row. This realizes the equality Gram matrix.

Run `python3 verify.py` for exact witness and characteristic polynomial checks.
