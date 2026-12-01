# Exact minimum spectral condition number at order 18

For a square nonsingular sign matrix \(X\), let \(\kappa_2(X)=\sigma_{\max}(X)/\sigma_{\min}(X)\). The order-18 minimum is
\[
\boxed{\kappa_2(18)=\sqrt{2}}.
\]
This is below \(\sqrt{17/8}=1.457737974\ldots\), the order-18 value in [Alexeev–Jasper–Mixon, Appendix A, Table 1](https://arxiv.org/html/2511.14653#A1).

## Attainment on the \(3\times3\) affine grid

Index rows and columns by \(\mathbb F_3^2\). Let
\[
A=\{(0,0),(1,0),(2,1)\},\qquad B=\{(y,x):(x,y)\in A\},
\]
and let \(P_{uv}\) be \(-1\) if \(v-u\in A\), and \(+1\) otherwise. Define \(Q\) using \(B\). Then
\[
X=\begin{pmatrix}P&Q\\-Q^\mathsf T&P^\mathsf T\end{pmatrix}.
\]
These translation matrices commute and are normal. Thus \(XX^\mathsf T\) has zero mixed blocks and identical diagonal blocks \(PP^\mathsf T+QQ^\mathsf T\). Each of the three supported directions of the affine triangle \(A\) occurs once at each nonzero displacement in that direction. The missing direction of \(A\) is vertical, and that of \(B\) is horizontal. It follows that each half-Gram block is \(9I+S\), where \(S\) has diagonal zero, sign \(-1\) for points sharing a coordinate, and sign \(+1\) otherwise.

The rook adjacency matrix has eigenvalues 4, 1 and \(-2\) with multiplicities 1, 4 and 4. Since \(S=J-I-2A_{\mathrm{rook}}\), each half-Gram block has eigenvalues 6, 9 and 12 with multiplicities 4, 1 and 4. Thus \(\kappa_2(X)^2=2\). The complete matrix is in `witness.txt`.

## Structural reduction for the lower bound

It is enough to consider a nonsingular \(X\) with \(\kappa_2(X)^2\le R=17/8\). Put \(H=XX^\mathsf T/2=9I+S\), and let \(a=\lambda_{\min}(H)\). Here \(S\) has diagonal zero, odd off-diagonal entries within a row parity class, and even entries between classes. Since
\[
E=(H-aI)(RaI-H)=f(a)I+\theta S-S^2
\]
is positive semidefinite, with \(f(a)=(9-a)(Ra-9)\) and \(\theta=(R+1)a-18\), each row satisfies
\[
\sum_j S_{ij}^2\le f(a)\le \frac{6561}{544}<13.
\]
In particular the larger parity class has order at most 13 and all its within-class off-diagonals have magnitude 1, since raising one magnitude from 1 to 3 would raise the within-class squared mass by eight above its baseline of at least eight. If the larger class has order at least 10, any nonzero mixed entry would add at least four to a row already having at least nine, which is impossible.

If the parity split is 9+9, the same bound gives within-class magnitude 1 and a mixed matching of entries of magnitude 2. For an edge \(i,j\) of this matching, \((S^2)_{ij}=0\) and both corresponding diagonal entries of \(S^2\) equal 12. Thus positive semidefiniteness of \(E\) would require
\[
2|\theta|=|E_{ij}|\le f(a)-12\le33/544.
\]
But \(f(a)\ge12\) forces \(32/5<a<34/5\), and hence \(\theta>2\). This contradiction excludes all mixed entries.

## Exhaustive finite lower bound

Within a parity block of size \(s\), switch its first row positive off the diagonal. The signs elsewhere are specified by a simple graph on \(s-1\) vertices. The replay enumerates all unlabelled graphs at sizes 7, 8 and 9 using nauty's `geng`. For each graph, floating-point Jacobi iteration proposes two integer vectors. Rejection uses only exact Rayleigh quotient comparisons. In particular, a graph is discarded if a nonzero integer vector has nonpositive Rayleigh quotient, or if its proposed low and high quotients \(p/q,u/v\), with \(p>0\), satisfy \(8uq>17pv\).

The core sizes 8, 9 and 10 retain respectively 3 of 1,044 presentations, 2 of 12,346, and 1 of 274,668. To test size 11, append one graph vertex in all 512 ways to the unique retained size-10 presentation. This covers every size-11 core that could pass by interlacing, since a qualifying principal size-10 core through the first vertex must be retained. No extension survives. Interlacing also excludes any larger core.

The verifier calculates the characteristic polynomials of all survivors using integer arithmetic and checks their polynomial factorizations by exact integer-root division. The parity split must be 9+9 or 10+8. The determinant of \(H\) must be an integer square since \(\det H =(\det X/2^9)^2\). The remaining combinations give the following complete list.

| Parity split | Squared condition number | Square half-Gram determinant |
|---|---:|---|
| 9+9 | \(2\) | yes |
| 9+9 | \(17/6\) | no |
| 9+9 | \(17/8\) | yes |
| 10+8 | \(8/3\) | yes |
| 10+8 | \(2\) | no |

The only possibility strictly below \(17/8\) that can have a sign factor has squared condition number 2. Together with the explicit witness this gives the exact minimum.

Run `./replay.sh /path/to/geng` to reproduce the graph census and exact spectral and witness checks. The enumeration uses a C++17 compiler supporting 128-bit integers and nauty's standard `geng`.

The replay checks the counts and SHA-256 digests of the three stock geng 2.9.1 graph6 streams (1,044, 12,346 and 274,668 records), the 512 one-vertex extensions, and all four retained streams before reporting the bound. A dropped or changed record makes the replay fail. Floating-point proposals do not enter the file digests.
