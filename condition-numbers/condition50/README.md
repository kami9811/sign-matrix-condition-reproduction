# Exact order-50 minimum

The minimum spectral condition number of a real $50\times50$ sign matrix is $\sqrt{3/2}$. The unrestricted lower bound is the $m=25$ case of the [lower bound at twice an odd integer](../condition26/general.md).

For the upper bound use the additive group $G=\mathbb F_5^2$, with the lexicographic order of pairs. For $U\subseteq G$ let $C_U(x,y)=1-2\mathbf1_U(y-x)$. Take

$$
\begin{aligned}
U={}&\{(0,0),(0,1),(1,0),(1,2),(1,4),(2,1),(2,2),(3,2),(3,4),(4,0)\},\\
V={}&\{(0,0),(0,1),(0,3),(0,4),(1,0),(1,2),(2,0),(2,1),(2,2),(3,0)\}.
\end{aligned}
$$

The sign matrix is

$$
X=\begin{pmatrix}
C_U & C_V\\
-C_V^{\mathsf T} & C_U^{\mathsf T}
\end{pmatrix}.
$$

Its half-Gram is the direct sum of two copies of $25I+S$, where $S_{xx}=0$ and $S_{xy}=1$ if the nonzero displacement $y-x$ lies on either coordinate axis or on the line $x_1=x_2$. The other entries are $-1$. The verifier checks $S\mathbf1=0$ and $S^2=25I-J$. Each block therefore has eigenvalues 20 and 30 with multiplicity 12 each, and 25 with multiplicity one.

The two supports were found by matching exact difference counts for 12 displacement representatives modulo sign. Each weight-10 support has autocorrelation $-15+4|U\cap(U+d)|$ at displacement $d$. The desired sum is $2S_{0d}$, so the two difference counts must add to 8 on the three positive directions and 7 on the other three.

Run **python3 check.py** to verify every Gram entry and the explicit sign rows in **witness.txt**.
