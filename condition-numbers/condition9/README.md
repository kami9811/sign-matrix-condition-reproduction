# Minimum spectral condition number of an order-nine sign matrix

For a nonsingular matrix $X\in\{-1,1\}^{9\times9}$, let
$\kappa_2(X)=\sigma_{\max}(X)/\sigma_{\min}(X)$. Assign singular matrices condition number infinity. The minimum is

$$\boxed{\kappa_2(X)=\frac{1+\sqrt{41}}4 = 1.850781059\ldots .}$$

The row-normalized Gram matrix of every minimizer is permutation-similar to $8I+J-4A$, where $A$ is the adjacency matrix of $4K_2\sqcup K_1$. There is one signed row/column permutation equivalence class of minimizers.

Alexeev, Jasper and Mixon report this value for order nine in [Appendix A, Table 1 of *Asymptotically optimal approximate Hadamard matrices*](https://arxiv.org/html/2511.14653#A1). Their table labels the reported upper bounds conjectural beyond the orders verified there. The argument below certifies the matching lower bound and classifies the minimizers.

## Reduction to graph Gram matrices

Sign each row of $X$ to make its number of negative entries even. This is possible because the order is odd. The resulting row Gram matrix $G$ has diagonal 9, and distinct rows have even Hamming distance, so their inner product is 1 modulo 4. Let $r=(21+\sqrt{41})/8$, the square of the candidate condition number. If an off-diagonal entry has absolute value at least 5, then its $2\times2$ principal block has eigenvalue ratio at least $14/4=7/2>r$. A singular principal block excludes positive definiteness. Interlacing therefore allows only off-diagonals 1 and −3. Write $G=8I+J-4A$ with $A_{ij}=1$ exactly when $G_{ij}=-3$.

## A six-vertex certificate

A triangle induces a principal block with eigenvalues 3, 12 and 12, so the Gram graph is triangle-free. A vertex of degree at least two would then belong to an induced three-vertex path. Extend its three vertices to any six vertices. The script `six_vertex_certificate.py` enumerates the 4,096 labelled completions of that fixed induced path. The entries on the other 12 unordered vertex pairs are independent.

For each candidate principal block $B$, the script checks positive definiteness via the signs of the leading Bareiss pivots. It rejects 971 candidates that fail this test. For each of the remaining 3,125, it brackets the bottom eigenvalue from above and the top eigenvalue from below on the rational grid $j/128$, by checking the positive definiteness of $128B-jI$ and $jI-128B$. The least of the certified ratio lower bounds is $7/2>r$. All comparisons use integer arithmetic. Interlacing excludes every graph with this induced path, so the Gram graph has maximum degree one.

## Matching spectra and realization

For a matching with $m\ge1$ edges and $s=9-2m$ isolated vertices, the eigenspaces supported on individual matching edges with opposite coordinates give 12 with multiplicity $m$. Vectors constant on each edge, zero elsewhere and with zero overall sum give 4 with multiplicity $m-1$. Zero-sum vectors supported on the isolated vertices give 8 with multiplicity $s-1$. On the orthonormal indicators of the edge support and isolated vertices, the remaining block is

$$
\begin{pmatrix}4+2m&\sqrt{2ms}\\\sqrt{2ms}&8+s\end{pmatrix}.
$$

It has trace 21 and determinant $68+8m$, hence roots $(21\pm\sqrt{169-32m})/2$.

- $m=0$. The Gram matrix $8I+J$ has determinant $17\cdot8^8$, which cannot equal $(\det X)^2$.
- $m=1$. The extremal roots give ratio $(21+\sqrt{137})/(21-\sqrt{137})>7/2$, because $\sqrt{137}>35/3$.
- $m=2,3,4$. The smallest eigenvalue is 4, and the largest is $(21+\sqrt{169-32m})/2$. The ratio equals $r$ at $m=4$ and is greater at $m=2,3$.

The sign matrix in `witness.txt` realizes $m=4$, with edges $(1,6),(2,7),(3,8),(4,9)$ in one-based indexing. Its row masks are `0 15 58 89 275 119 177 195 150`, with a set bit denoting −1 and the least significant bit representing the first column. Its Gram characteristic polynomial is

$$(t-4)^3(t-12)^4(t^2-21t+100),$$

and the absolute determinant of the sign matrix is 11,520.

## Equivalence classification

After fixing the normalized Gram matrix, column signs can make the first row all +1. Such sign flips preserve even row parities because the first row has even weight. The script `enumerate_factorizations.py` extends one row at a time and checks all required Hamming distances. At each step it partitions columns by their existing entries. Within each block it only needs to choose the number of negative signs in the new row, because those columns are interchangeable. The script finds 8 realizations modulo column permutations.

The 384 automorphisms of $4K_2\sqcup K_1$ consist of permutations of the four edges and independent flips of their endpoints. After permuting rows, multiply each column by its first entry to restore the all-positive first row. These operations act transitively on the 8 realizations. To see that this also gives the full equivalence classification, consider any signed row and column permutations between two even-parity row-normalized factors. The parity effect of the column signs is uniform across all rows, so the row signs must all agree. Absorb that common sign into the column signs. The remaining row permutation preserves the fixed Gram matrix, and the column signs are forced by requiring the first row to be positive, up to column permutation.

## Independent order-nine checks

The C++ checker was run over all 274,668 unlabelled graphs generated by `geng` from nauty 2.9.1. For each graph, floating-point Jacobi iterations propose rounded integer vectors for lower and upper Rayleigh quotient witnesses. Only exact integer comparisons can reject a graph. The walk rejects 233,895 graphs by a nonpositive Rayleigh quotient and an additional 40,771 by an exact ratio witness. If the positive lower and upper proposed Rayleigh quotients are $a/b$ and $c/d$, respectively, rejection by ratio requires both $8bc-21ad>0$ and $(8bc-21ad)^2>41(ad)^2$. Thus the computed ratio $bc/(ad)$ exceeds $r$.

The two survivors are graph6 `H??????` and `H?AA@?O`, as recorded in `candidates.txt`. Their determinants are 285,212,672 and 132,710,400. The former is the empty graph, and the latter is the four-edge matching with the sign witness above.

The same exact Rayleigh verifier can instead augment labelled graphs by adding one vertex at a time. A rejected principal submatrix rules out every extension, so no external graph catalogue is needed. This walk leaves only the empty graph and the 945 labelled matchings with four edges. The output in `labelled.txt` records all intermediate counts. See the [nauty and Traces user guide](https://users.cecs.anu.edu.au/~bdm/nauty/nug28.pdf) for the graph generator format.

## Replay

Run \`./replay.sh\` to reproduce the six-vertex proof, the factor classification, and the labelled exact search. Pass a path to \`geng\` as its first argument to rerun the independent unlabelled search.

The Python certificates use the standard library. The C++ checker requires a C++17 compiler with 128-bit integer support.
