# The exact capacity limit of a restricted two-bank model

This is an elementary derivation for a specified family. It relies on no spectral theorem. It places no such lower bound on arbitrary real two-bank factorizations, on arbitrary neural networks or on a program allowed to compare labels directly.

## Setup

Use d = 2ⁿ with 2 ≤ n ≤ 30, H = d/2 and N = H². Split four labels as i = 2I+a, j = 2J+b, k = 2K+c and l = 2L+e. Capital letters range over the H high labels, and a,b,c,e are bits. The low bit b is unrelated to the grid parameter. The target is Y = [i=k][j=l].

Let f and g be any maps from ordered high pairs to at most m and v channel IDs. Use indicator features with the following two lookup gates and score.

    F = [f(I,J) = f(K,L)]
    G = [g(I,L) = g(K,J)]
    E(a,b) = b−a
    z = F E(a,b) E(c,e) + G [a=e][b=c]
    X = −127 z

For example, the first left feature has the single value −127 E(a,b) in channel f(I,J), with zero elsewhere. The first right feature is E(c,e) in f(K,L). The second bank uses −127 [a=e] in g(I,L) and [b=c] in g(K,J). Dot products give exactly X and respect the ij|kl and il|jk pairings. The native factors fit signed bytes. Inputs are discrete, with no dependence of either map on the opposite feature.

X is integral and therefore on the half-unit grid of the [general contract](THEORY.md). Use the centered representative modulo 128, so the allowed correction is 128 z. Below, z always belongs to {−1,0,1} and |Y−z|≤1. This representative minimizes error over all allowed modular lifts. The letter G here denotes a gate, separate from the correction in that contract.

## Counting the errors

Set P = [a=c][b=e] and Q = [a=e][b=c]. Expanding the two-bit alternating product gives E(a,b)E(c,e) = P−Q. Hence z = F P + (G−F) Q.

On the true high blocks I=K and J=L, both gates equal one, so z=P=Y. On every other high block Y=0. Define C₁ and C₂ to be the sets of these other ordered high tuples on which F and G equal one, respectively.

| F | G | Decoded score | Sum of squares over all 16 bit tuples |
|---:|---:|---|---:|
| 0 | 0 | 0 | 0 |
| 1 | 0 | P−Q | 4 |
| 0 | 1 | Q | 4 |
| 1 | 1 | P | 4 |

Each of P and Q is one on four entries and they overlap on two. Thus the global squared error is **4 |C₁ ∪ C₂|**.

A group of s high pairs sharing an f channel creates s(s−1) ordered off-diagonal collisions. For s ≥ 1 this is at least 2(s−1). Summing over channels gives |C₁| ≥ 2(N−m). The second pairing permutes high tuples and yields |C₂| ≥ 2(N−v). Consequently

    ‖Y−z‖²_F ≥ 8 max(0, N−m, N−v).

Because ‖Y‖F = d, a relative Frobenius tolerance 0 ≤ ε < 1 requires **both** widths to be at least

    W = N − floor(ε² d² / 8).

## A construction attaining the bound

Let r = N−W. Number the lower half of the first high label and the entire second label by t = J(H/2) + (I mod (H/2)). Assign channel t to the lower half I < H/2. In the upper half use channel t+N/2, except for the last r slots t ≥ N/2−r. Map those slots to t. Use the same map in both banks with the corresponding arguments. This uses exactly N−r channels per bank.

All collisions require J=L. They occur in both banks together, pairing I with I XOR (H/2). There are exactly 2r ordered off-diagonal high tuples, so the squared error is 8r. This proves sufficiency, allowing unused channels in larger capacities. With one more fold the budget is exceeded. At r=0 the model is exact for every label.

A simplification gives a matched conventional implementation. The two gates agree, so z equals one exactly when

    j = l   and   (i = k   or   ((i XOR k) = H and t ≥ N/2−r)).

The same output is available without sparse key generation or modular arithmetic. This also shows why the number of logical channels has no direct conversion to execution cost.

## A targeted counterexample

At n=21 and ε=1/1024 we have H=1,048,576, N=1,099,511,627,776 and r=524,288. Thus W=1,099,511,103,488 and the folded slots are precisely J=H−1. An unequal pair with j=l=d−2 and k=i XOR H always creates a false match. For example, compare (0, 2097150) with (1048576, 2097150). [Run the example](demo.py).

Of d⁴ input tuples, 8r = 2²² yield false positives, with zero false negatives. Uniform independent fields encounter one with probability 2⁻⁶². A distribution confined to the collision set fails on every input. Both statements concern decoded fields entering the head. Classification errors in handwritten digits can move individual queries out of the set.

## Scope

The proof uses fixed indicator features with a single channel ID per high pair, the specified low-bit factors, and consistent maps on the two sides of each bank. It does not extend to multiple active channels, learned dense embeddings or altered output gates without a new argument. The general ATG test addresses a much larger class of models. No identification of batched inference with a tensor power is made.
