# Exact minima from paired circulants

For each prime q in [the certificate](witnesses.tsv), the unrestricted minimum at order 2q is

    κ(2q) = sqrt((q + sqrt(q)) / (q − sqrt(q))).

This gives orders 26, 34, 58, 74, 82, 122, 146, 202, 226 and 362. The order-26 candidate appears in the published table, which ends at order 30. The general lower bound at twice an odd integer applies in each case. [General proof](../condition26/general.md) · [Published Table 1](https://arxiv.org/pdf/2511.14653#page=11)

For each prime q the two integers in [the certificate](witnesses.tsv) are the bit masks of the negative entries in the first rows of sign circulants P,Q. The order-2q witness has block rows [P,Q] and [−Qᵀ,Pᵀ]. Since P,Q commute and are normal, its Gram is block diagonal with both blocks equal to PPᵀ+QQᵀ.

Let C be the symmetric circulant with first row the quadratic character of the field of order q, taking value zero at zero. The certificates give PPᵀ+QQᵀ=2(qI+C). Also C1=0 and C²=qI−J. Hence the extreme eigenvalues of each Gram block are 2(q±√q), with both signs occurring because tr(C)=0. This proves attainment. The group algebra allows the analogous construction over the additive plane of order 25, giving κ(50)=√(3/2). [Order 50](../condition50/README.md)

The same argument works over the fields of orders 49 and 81. It gives κ(98)=√(4/3) and κ(162)=√(5/4). Coordinate encodings and the negative support masks are recorded in [the prime-power certificates](power-witnesses.tsv).

Run `python3 -B verify.py` for the prime fields and `python3 -B powers.py --verify` for the two extension fields to verify every lag and the full Paley spectral identity. The optional `prime.py` and `extended.cpp` discovery searches test supports invariant under multiplicative subgroups. Only explicit witnesses feed into the upper bounds.
