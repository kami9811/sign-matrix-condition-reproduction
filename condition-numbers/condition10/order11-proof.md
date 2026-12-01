# Minimum spectral condition number of order 11

The minimum of \(\kappa_2(X)=\sigma_{\max}(X)/\sigma_{\min}(X)\) over \(11\times11\) sign matrices is \(5/\sqrt8\). The equality Gram eigenvalues are 8 with multiplicity eight, 16 with multiplicity two, and 25 with multiplicity one. The lower bound uses an exact finite graph enumeration.

## Reduction to graphs

Suppose \(\kappa_2(X)^2\le25/8\), and let \(G=XX^\mathsf T\). The [four-row reduction](order11-reduction.md) gives \(G=12I_{11}-J_{11}+4A\) after row signs are normalized, where \(A\) is the adjacency matrix of a simple graph, \(I_{11}\) is the identity, and \(J_{11}\) is the all-ones matrix.

A graph that is a disjoint union of cliques is determined by the component sizes, which form a partition of 11. Any other graph contains an induced three-vertex path \(P_3\), found by taking the first three vertices of a shortest path between nonadjacent vertices in the same component. Its principal Gram eigenvalues are \(12,(21+\sqrt{73})/2,(21-\sqrt{73})/2\). Interlacing therefore gives
\[
\lambda_{\max}(G)\le \frac{25}{8}\frac{21-\sqrt{73}}2<20.
\]
A \(K_4\) principal Gram matrix has eigenvalue \(20\), so a candidate with an induced \(P_3\) cannot contain a \(K_4\).

An induced four-cycle forces principal Gram eigenvalues \(4,12,12,16\), giving ratio \(4\). An induced claw forces eigenvalues \(12,12,10+\sqrt{28},10-\sqrt{28}\). Its ratio exceeds \(25/8\) because \(33\sqrt{28}>170\). Thus two lists cover all candidates.

- All \(K_4\)-free, claw-free graphs on 11 vertices, filtered to remove induced four-cycles.
- Disjoint unions of cliques with at least one clique of size at least four.

## Exact finite check

For each graph, form \(G\) and check positive definiteness. Subtracting the first row from every other row of a sign factor \(X\) shows that \(\det X\) is divisible by \(2^{10}\). Thus \(\det(G)/2^{20}\) must be an integer square.

For each Gram matrix passing both tests, form the symmetric integer matrix
\[
M=25I_{11}\otimes G-8G\otimes I_{11}.
\]
Its eigenvalues are \(25\lambda_j(G)-8\lambda_i(G)\) over all \(i,j\). Thus \(M\) is positive definite precisely when \(\kappa_2(X)^2<25/8\), and is singular positive semidefinite precisely when \(\kappa_2(X)^2=25/8\). The code computes determinant and definiteness by exact fraction-free symmetric elimination. A negative pivot proves failure of positive semidefiniteness. A zero pivot has the same implication if the corresponding row of the trailing matrix has a nonzero entry, and otherwise can be discarded. Each positive pivot passes to a positively scaled Schur complement.

| Candidate family | Graphs | Positive definite Gram | Square normalized Gram determinant | Indefinite \(M\) | Singular positive semidefinite \(M\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| No \(K_4\), induced claw, or induced four-cycle | 3114 | 3114 | 73 | 73 | 0 |
| Disjoint unions of cliques containing a \(K_4\) | 40 | 40 | 4 | 3 | 1 |

The only positive semidefinite \(M\) occurs at \(K_5\cup3K_2\), whose normalized sign determinant is \(320\). This gives the equality classification for the Gram matrix up to signed permutations. The graph corresponds to the Ehlich block matrix \(B(5,2^3)\) reported among the maximal-determinant candidates of order 11. [Orrick, The maximal {-1,1}-determinant of order 15, §4.4](https://arxiv.org/abs/math/0401179)

## Explicit attainment

Number columns \(0,\ldots,10\), and use the following negative-bit masks for the successive rows:
\[
(0,15,51,60,85,474,1626,742,1382,873,1257).
\]
A row entry is \(-1\) when its mask has bit \(j\) set and \(+1\) otherwise. The Gram graph is \(K_5\cup3K_2\), with cliques given by the first five rows and each consecutive pair of the last six rows.

Vectors that sum to zero within each clique give seven eigenvalues \(8\). Differences between indicators of the size-two cliques give two eigenvalues \(16\). On the remaining two-dimensional subspace, using normalized indicator vectors of the five-clique and of all six other vertices, the Gram operator is
\[
\begin{pmatrix}23&-\sqrt{30}\\-\sqrt{30}&10\end{pmatrix}
\]
with eigenvalues \(8,25\). The condition number is \(5/\sqrt8\).

## Reproduction

Run the following using nauty 2.9.1 and Python 3.

```sh
geng -kF 11 order11-graphs.g6
python3 verify_order11_reduction.py
python3 check_order11.py
```

The supplied `order11-graphs.g6` permits replay on a machine without nauty. Stock `geng -kF` generated 5088 graphs and the graph6 file has SHA-256 `80cd550b9b327fc31aada92ff5027bda7a43ddcb7658aa7c32b9b5fed2158c56`.
