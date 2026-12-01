# Minimum spectral condition numbers of sign matrices
Yuta Kawakami. Version 1.1.0.

The folders contain explicit attaining matrices, exact certificates, detailed proofs and replay instructions for the article. Start with condition-numbers/VERIFICATION.md for the main order-18 bound, orbit classification, and prime and prime-power constructions. For orders up to 15, use condition-numbers/condition-replay-7-15.md. The optional check_plane_templates.py reproduces the exploratory finite-plane search; the fixed-index obstruction in the article has a direct proof.

Use Python 3 with assertions enabled, a C++17 compiler supporting 128-bit integers, and a configured build of nauty 2.9.1. See condition-numbers/condition15/nauty-source.txt for the pinned source. Original third-party inputs are identified in condition-numbers/VERIFICATION.md.

## Parameterized construction, isolation and the order-30 bound

Run from the archive root using Python 3.10 or later with assertions enabled.
Only the independent full-matrix check below needs NumPy.

    python3 -B condition-numbers/equality-constructions/square_fields.py
    python3 -B condition-numbers/equality-constructions/verify_242.py
    python3 -B condition-numbers/equality-general/check.py
    python3 -B condition-numbers/equality-square-successor/check30.py

The first check tests every additive shift, including orders 578 and 2738 and the unequal-leg example at order 338. The second constructs the full 242 by 242 matrix separately and checks both Grams. The third checks rational constants in the isolation argument and the binary block conditions on two witnesses. The fourth enumerates the graphs used by the order-30 obstruction. The unrestricted results for general m and for primes of the form a²+1 follow from the proofs in the article; these runs verify their finite inputs and examples.
