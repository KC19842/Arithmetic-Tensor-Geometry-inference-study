# A distributed dimension estimate

This is a mathematical tool for [the price proof](THEOREM.md). Vectors and positive matrices describe a coding argument. No quantum hardware is assumed.

## Lemma

Let $X=(X_1,\ldots,X_\ell)$ be uniform on a finite set $C$ of size $M$. Associate a real or complex unit vector $b_x$ with each letter and write $P=M^{-1}\sum_x b_xb_x^*$. For every $\eta>0$ and sufficiently large block length $N$ there are separate tag functions $f_i(X_i^N)$ with alphabet sizes $K_i$ such that
$$
\sum_i\log_2 K_i\le N(\log_2 M-S(P)+\eta)
$$
and the columns
$$
b_{x(1)}\otimes\cdots\otimes b_{x(N)}
\otimes\bigotimes_i e_{f_i(X_i^N)}, \qquad x^N\in C^N
$$
have rank at least $(1-o(1))M^N$. Here $S$ is entropy of eigenvalues in bits. The number of coordinates and alphabets stay fixed while $N$ grows.

## From a coding theorem to the rank

For coordinate $i$ give the decoder the vector system $B$ together with the preceding true coordinates in an orthogonal classical register. The [direct part of Devetak and Winter's coding theorem](https://arxiv.org/pdf/quant-ph/0209029#page=3) gives a tag computed from $X_i^N$ alone with rate arbitrarily close above
$$
H(X_i\mid B,X_1,\ldots,X_{i-1}).
$$
Its average error tends to zero. The rate sum telescopes to $H(X\mid B)=\log_2 M-S(P)$ since the conditional states given $x$ are pure. Reserve a positive portion of $\eta$ for each finite encoder and integer rounding.

The receiver can decode sequentially using the actual preceding outputs. For a fixed word $x^N$, let $E_i$ denote the positive measurement effect for the correct result at step $i$, using the correct preceding values. One can take a measurement on the vector register controlled by that classical prefix, by taking the corresponding diagonal block of the original effects. The positive square roots implement a sequential measurement. For a unit input $b$, write $p_i=1-\langle b,E_i b\rangle$. Since $0\le E_i\le I$,
$$
\|(I-\sqrt{E_i})b\|^2\le p_i,\qquad
\|\sqrt{E_\ell}\cdots\sqrt{E_1}b-b\|\le\sum_i\sqrt{p_i}.
$$
The second inequality follows by telescoping and contraction. The probability of the entire correct branch is the squared norm of the product. Its mean failure is at most $2\sum_i\sqrt{\mathbb E p_i}$, which tends to zero. All tags together and this sequential measurement define a single measurement on the column space with outcomes the words.

For any such measurement, if $\Pi$ projects onto the span of the unit columns $c_w$, the total success summed over distinct words is bounded by
$$
\sum_w\operatorname{tr}(E_w c_wc_w^*)\le
\sum_w\operatorname{tr}(E_w\Pi)\le\operatorname{tr}\Pi .
$$
Uniformity makes the left side $(1-o(1))M^N$. The right side is the desired rank. Rank over the complex numbers and the reals agrees on real columns.

## A direct proof of the coding step

Here is a derivation of the only external coding step used above, adapted to finite-dimensional inputs. It also explains why sending one shared bit need not mean computing a particular global binary function at a single terminal.

Consider one finite classical variable $U$ with probabilities $p_u$ and decoder states $\rho_u$, which may be mixed. Write
$$
\rho=\sum_u p_u\rho_u,\quad S=S(\rho),\quad
s=\sum_u p_u S(\rho_u),\quad H=H(U).
$$
We need a tag of rate above $H+s-S$. Pick $a>0$. Keep the words $w$ whose probability is at least $2^{-N(H+a)}$. There are at most $2^{N(H+a)}$ and they have total mass tending to one. Use the spectral projector $P_0$ of $\rho^{\otimes N}$ onto positive eigenvalues at most $2^{-N(S-a)}$. It has probability tending to one in this state. For each retained word take the spectral projector $P_w$ of the product conditional state $\rho_w$ onto eigenvalues at least $2^{-N(s+a)}$. Set $P_w=0$ for other words. Each rank is at most $2^{N(s+a)}$ and the average conditional acceptance tends to one.

All three claims are the weak law of large numbers for a finite distribution. For the last one, draw a letter and then an eigenvalue according to the eigenvalues of its conditional state. The mean of minus the base-two log of this nonzero eigenvalue is $s$, and the product eigenvalue has additive log. Zero-probability eigenvalues are never drawn.

Let $T_w=P_0P_wP_0$. Its average rejection tends to zero. For a unit vector $b$ the rejection is
$$
\|(I-P_0)b\|^2+\|(I-P_w)P_0 b\|^2
\le3\|(I-P_0)b\|^2+2\|(I-P_w)b\|^2.
$$
Average over the conditional states. Hash each word independently and uniformly into $K=\lceil 2^{N(H+s-S+4a)}\rceil$ bins. For a transmitted word the receiver knows the bin. The expected total test weight of the other words in that bin, averaged over the ensemble, is at most
$$
\frac1K \sum_z\operatorname{tr}(\rho^{\otimes N} T_z)
\le K^{-1}2^{N(H+a)}2^{-N(S-a)}2^{N(s+a)}
\le 2^{-Na}.
$$

To turn the tests in a bin into one measurement, stack the maps $\sqrt{T_z}$ into a column operator $V$ with block rows indexed by the words in that bin. Put $B=V^*V$ and $U_0=VB^{-1/2}$ on its support, zero elsewhere. The output block measurements of $U_0$, with an additional failure outcome, form a measurement since $U_0^*U_0\le I$.

For the true word $w$ and unit vector $b$, set
$$
e=1-\langle b,T_w b\rangle+\sum_{z\ne w}\langle b,T_z b\rangle
$$
where the sum is in the bin. Then $\|Vb-e_w\otimes b\|^2\le e$ by $\sqrt{T_w}\ge T_w$. Also
$$
\|(U_0-V)b\|^2\le\langle b,(I-\sqrt B)^2b\rangle
\le e
$$
because $\sqrt B\ge\sqrt{T_w}\ge T_w$. The first order inequality follows, for instance, by integrating the positive matrix functions $X(X+tI)^{-1}=I-t(X+tI)^{-1}$ against $dt/(\pi\sqrt t)$ for $t>0$. Inversion reverses order on positive definite matrices by conjugation and diagonalization. The integral gives $\sqrt X$ by the scalar identity in an eigenbasis.

Thus the correct component of $U_0 b$ differs from $b$ in norm by at most $2\sqrt e$, and failure is at most $4\sqrt e$. The mean tends to zero by the two preceding error bounds and Cauchy-Schwarz. Mixed states follow by averaging any pure-state decomposition. Some deterministic choice of the hash attains at most the mean failure. Letting $a$ be arbitrarily small proves the coding step.

## Scope

The word sets are finite, though far too large to enumerate at the V6 dimensions. The argument establishes rates by existence. It gives no efficient compression algorithm for actual query data. In the price proof the tags are paid for by ordinary geometric wires. Their existence supplies a lower bound on the price of the original tensor.
