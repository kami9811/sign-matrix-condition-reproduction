# Explicit sign matrices beating conjectured condition numbers

[Alexeev, Jasper and Mixon, Appendix A, Table 1](https://arxiv.org/pdf/2511.14653#page=11) lists conjectural minima. Each entry below gives a strictly smaller value than that particular table. Global optimality is proved separately at [order 18](../condition18/README.md). For the six orders here these are rigorous upper bounds.

| Order | Table 1 | New example (rounded) | Description |
| --- | ---: | ---: | --- |
| 21 | 1.732051 | 1.614465 | Convolution on the nonabelian group of order 21 |
| 22 | 1.511425 | 1.479241 | Two circulants of length 10 and a two-row/two-column border |
| 23 | 1.702110 | 1.623465 | Four independent circulants of length 11 and an all-ones border |
| 27 | 1.603484 | 1.581139 | Heisenberg group over the field of three elements |
| 29 | 1.666939 | 1.604568 | Four independent circulants of length 14 and an all-ones border |
| 30 | 1.379101 | 1.354006 | Two circulants of length 15 |

Run `python3 -B verify.py` in this directory. It builds every matrix from its supports, multiplies its integer Gram, computes its characteristic polynomial via traces, and encloses its two extreme eigenvalues using rational definiteness tests. [Exact factors and numerical enclosures](certified.txt). In particular κ=√(5/2) at the 27-row example and κ=√(11/6) at the 30-row example. Files in C++ are discovery searches only; no assertion of global minimality depends on their numerical eigenvalue estimates.

For the group-developed matrices the entries are f(g⁻¹h), where the bits in each of three masks mark the support of −1 in a coset of an abelian normal subgroup. In order 21 the cyclic factor of order three acts on Z/7 by multiplication by two. In order 27 it acts on the additive plane over Z/3 by the shear (x,y)↦(x+y,y). For the cyclic blocks the bits encode negative displacements v−u; the constructions are entirely specified in verify.py.
