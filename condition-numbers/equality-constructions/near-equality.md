# Optional consequence for a sequence of unbounded orders

Harman and Lewis state the analogue of their Theorem 1 for any positive definite primitive integral quadratic form. Applied to $4u^2+v^2$, it gives infinitely many primes $p=4u^2+v^2$ with $0<v<p^{0.119}$. The use of this form matters because $v$ must be the odd leg, which is automatic for odd $p$. [Harman–Lewis, *Gaussian primes in narrow sectors*, p. 120 after Theorem 2](https://doi.org/10.1112/S0025579300014388)

Put $N=2p^2$. The construction in the companion README has squared condition $(p+v^2)/(p-v^2)$, so

$$
\kappa(N)-1\le O(v^2/p)=O(p^{-0.762})=O(N^{-0.381})
$$

on these orders. This upper bound on a subsequence does not assert the same exponent for all orders. The exact lower-bound equality statement in the companion README applies when $v=1$.
