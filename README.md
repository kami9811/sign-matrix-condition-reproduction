# Minimum spectral condition numbers of sign matrices
Yuta Kawakami. Version 1.0.0.

The folders contain explicit attaining matrices, exact certificates, detailed proofs and replay instructions for the article. Start with condition-numbers/VERIFICATION.md for the main order-18 bound, orbit classification, and prime and prime-power constructions. For orders up to 15, use condition-numbers/condition-replay-7-15.md. The optional check_plane_templates.py reproduces the exploratory finite-plane search; the fixed-index obstruction in the article has a direct proof.

Use Python 3 with assertions enabled, a C++17 compiler supporting 128-bit integers, and a configured build of nauty 2.9.1. See condition-numbers/condition15/nauty-source.txt for the pinned source. Original third-party inputs are identified in condition-numbers/VERIFICATION.md.
