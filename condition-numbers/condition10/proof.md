# Minimum spectral condition numbers of sign matrices of orders 6 and 10

For an invertible real sign matrix \(X\in\{-1,1\}^{n\times n}\), set \(G=XX^\mathsf T\) and \(\kappa_2(X)=\sigma_{\max}(X)/\sigma_{\min}(X)\). Then \(\kappa_2(X)^2=\lambda_{\max}(G)/\lambda_{\min}(G)\). A singular matrix has infinite condition number.

| Order \(n\) | Minimum \(\kappa_2(X)\) | Gram eigenvalues at equality |
| --- | --- | --- |
| 6 | \(\sqrt{5/2}\) | 4 with multiplicity 4, 10 with multiplicity 2 |
| 10 | \(3/2\) | 8 with multiplicity 8, 18 with multiplicity 2 |

## Reduction to two signed blocks

Fix \(n\in\{6,10\}\) and suppose the condition number is at most the value in the table. A principal submatrix indexed by two rows with inner product \(c\) has eigenvalues \(n\pm|c|\). By interlacing, \(\kappa_2(X)^2\ge(n+|c|)/(n-|c|)\). The positive definiteness of \(G\) ensures \(n>|c|\). If \(|c|\ge4\), the ratio is at least \(5\) for \(n=6\) and \(7/3\) for \(n=10\), exceeding \(5/2\) and \(9/4\), respectively. Since \(c\) is even, \(|c|\le2\).

For row \(i\), let \(p_i\in\{0,1\}\) be the parity of its number of negative entries. If \(d_{ij}\) denotes the number of coordinates on which rows \(i,j\) differ, then \(d_{ij}\equiv p_i+p_j\pmod2\) and \(g_{ij}=n-2d_{ij}\). Since \(n\equiv2\pmod4\), same-parity off-diagonal entries are \(\pm2\), and different-parity entries are zero. Grouping rows by parity splits \(G\) into two principal blocks, one of size at least \(n/2\).

## Triangle spectra and switching

Within a parity block, call a triangle positive or negative according to the product of the signs of its three off-diagonal entries. Conjugation by a diagonal sign matrix preserves the product and Gram spectrum. On a triangle, it can make the off-diagonal entries uniformly \(+2\) for a positive triangle and uniformly \(-2\) for a negative one. A positive triangle thus has eigenvalues \(n+4,n-2,n-2\), and a negative triangle has eigenvalues \(n+2,n+2,n-4\).

More generally, if all triangles in a block of size \(m\ge3\) have product \(t\in\{-1,1\}\), that block is conjugate to \((n-2t)I_m+2tJ_m\), where \(I_m\) is the identity and \(J_m\) is the all-ones matrix. Fix a pivot \(v\). Give each row \(i\ne v\) diagonal sign \(t\operatorname{sgn}(g_{vi})\), and give \(v\) sign \(+1\). The switched edges incident to \(v\) have sign \(t\). The invariant triangle products then force all other switched edges to have sign \(t\).

## Order 6

A negative triangle implies \(\kappa_2(X)^2\ge8/2=4\), which exceeds the assumed bound. Every triangle in the larger parity block is therefore positive. For its size \(m\ge3\), that block is conjugate to \(4I_m+2J_m\), giving \(\kappa_2(X)^2\ge(4+2m)/4\). This is at least \(5/2\), with equality only for \(m=3\). Both parity blocks then have size 3 and only positive triangles, so the Gram matrix is a direct sum of two copies of \(4I_3+2J_3\) up to signed permutations.

Let \(A=J_3\) and \(B=J_3-2I_3\). The sign matrix \(X_6=\begin{pmatrix}A&B\\-B&A\end{pmatrix}\) has this Gram matrix because \(A,B\) are symmetric, commute, and satisfy \(A^2+B^2=4I_3+2J_3\).

## Order 10

If positive and negative triangles both occur in the larger parity block, their respective largest and smallest eigenvalues give \(\kappa_2(X)^2\ge14/6>9/4\). If all its triangles are negative, any five rows in that block give a Gram submatrix conjugate to \(12I_5-2J_5\), with extreme eigenvalues 12 and 2. This gives \(\kappa_2(X)^2\ge6\). Consequently every triangle in the larger parity block is positive.

For its size \(m\ge5\), this block is conjugate to \(8I_m+2J_m\), giving \(\kappa_2(X)^2\ge(8+2m)/8\ge9/4\), with equality only for \(m=5\). Both parity blocks then have size 5. A negative triangle in the other block would give \(\lambda_{\min}(G)\le6\) while the first block gives \(\lambda_{\max}(G)\ge18\). Thus every triangle is positive. The Gram matrix is a direct sum of two copies of \(8I_5+2J_5\) up to signed permutations.

Let \(A=J_5-2I_5\). Take \(X_{10}=\begin{pmatrix}A&A\\-A&A\end{pmatrix}\). The two diagonal Gram blocks are \(2A^2=8I_5+2J_5\), and the off-diagonal Gram blocks vanish. Its Gram spectrum gives \(\kappa_2(X_{10})=3/2\).

Run `python3 verify.py` to verify the sign witnesses, exact Gram matrices, characteristic polynomials, and interlacing thresholds.
