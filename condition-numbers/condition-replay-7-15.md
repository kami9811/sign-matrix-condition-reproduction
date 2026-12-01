# Replay checklist for orders 7 through 15

Start in the parent directory containing the three study folders. The table gives the minimum condition number, with singular sign matrices assigned infinity.

| Order | Minimum \(\kappa_2\) | Proof and replay result |
| ---: | ---: | --- |
| 7 | \(\sqrt3\) | Analytic matching reduction. `python3 condition10/verify.py` checks Gram eigenvalues \(4^{[4]},9,12^{[2]}\). |
| 8 | \(1\) | Order-8 Sylvester Hadamard matrix. |
| 9 | \((1+\sqrt{41})/4\) | `python3 condition9/six_vertex_certificate.py` checks 4096 labelled completions of a fixed three-vertex path, with 971 nonpositive and 3125 exact ratio exclusions. The independent graph walk tests 274668 unlabelled graphs and retains two Gram graphs, one with a sign factor. `python3 condition9/enumerate_factorizations.py` finds 8 realizations modulo column permutations and one class under signed row and column permutations. |
| 10 | \(3/2\) | Analytic parity and triangle argument. `python3 condition10/verify.py` checks \(8^{[8]},18^{[2]}\). |
| 11 | \(5/\sqrt8\) | `python3 condition10/verify_order11_reduction.py` checks seven local exclusions. `python3 condition10/check_order11.py` filters 5088 stock graph outputs to 3114, with all 73 possible determinant squares rejected, and checks 40 extra clique unions with one equality. |
| 12 | \(1\) | Paley type-I Hadamard matrix from the quadratic character of \(\mathbb F_{11}\). |
| 13 | \(5/\sqrt{12}\) | Analytic path and cycle argument. `python3 condition10/verify_order13_14.py` checks the projective-plane sign witness. |
| 14 | \(\sqrt{13/6}\) | `python3 condition10/verify_order13_14.py` checks 156 switch-normalized graph orbits, with 155 indefinite and one singular positive semidefinite ratio test. |
| 15 | \(\sqrt{7/3}\) | `bash condition15/run.sh /path/to/nauty2_9_1` checks 141230 graphs in the claw-free list, 137366 in the triangle-free list, and 149 clique unions. The square determinant filters retain 123, 106, and 7, respectively. Exact Rayleigh rejection leaves one clique union, \(K_3\sqcup3K_4\). |

The exponent notation \(\lambda^{[m]}\) gives multiplicity \(m\). The Hadamard cases use \(\kappa_2(X)\ge1\) together with orthogonal sign rows. Orders 1 through 6 were previously reported as verified, and order 16 uses another Sylvester Hadamard matrix. [Alexeev, Jasper and Mixon, Appendix A](https://arxiv.org/abs/2511.14653)
