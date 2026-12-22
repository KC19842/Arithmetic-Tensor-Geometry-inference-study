# Does hiding a correction make the tensor expensive?

**Answer on the proposed examples.** Hiding the seed defeats a deterministic inverse at the affected endpoint. An existing remote sign test still gives an inexpensive proof. The examples show why failure to recover a symbol is weak evidence about the cost of a tensor.

[Local checks](controls.py) · [Inverse ambiguity](results/local_inverse.csv) · [Linear masks](results/byte_masks.csv) · [Perturbations](results/sign_controls.csv) · [Charges](results/control_charges.csv)

## The same counts for every experiment

Use the g256 histogram of group 354 and the [V17 control](../v17/BARRIER.md#a-realizable-count-distribution). There are $N=2^{48}$ equally likely values of the twelve four-bit labels read by both endpoints and $A$. In order, take $C=83{,}774{,}404{,}571{,}465$ clean values, $N-2C$ single values and $C$ double values. Write $c=C/N,\ d=1-2c$. The lower and upper endpoints have masks 1 and 128. A label with mask 65 is read by the lower endpoint and another reader. Mask 130 plays the corresponding role at the upper endpoint. Every label is also at $A$.

For a single place one unit error on the specified wrong word. For a double put one unit on each of two columns, each obtained by changing only the lower endpoint copy by XOR offsets 1 or 2. The diagonal has no numerical error. The average squared energy per assignment is $d+2c=1$. Rounding $T/Q=Y+E/Q+QJ$ and reducing modulo $Q$ recovers the target entrywise for every integral lift. In this family the class at a given control is fixed. The correction can still be hidden.

## Matched pair

Use a four-bit symbol $u$ on mask 65 and a separate private four-bit symbol $v$ on mask 8. On a single flip the lower copy of $u$ by one of the following offsets.

| Rule | Offset 1 | Offset 2 | Ambiguous observations out of 16 |
|---|---:|---:|---:|
| $1+$ high bit of $u$ | 128 | 128 | 0 |
| $1+$ low bit of $v$ | 128 | 128 | 16 |

In the first case the high bit survives. In the second, either $z\oplus1$ or $z\oplus2$ could have been sent for every observation $z$. The ambiguity holds with all other locally visible symbols fixed. The [checker](controls.py) evaluates 8,192 row and column cells, including large signed lifts.

A direct correction keeps all clean rows and the eligible single rows. At $A$ divide clean rows by $Q$ and use unscaled $T$ for eligible singles, whose only odd entry is their wrong column. The unchanged control at the endpoint says when to undo the flip. For the visible case the inverse exists on every single. For the hidden case restrict to even $v$ and undo offset 1. This retains $c+d/2=1/2$ of all assignments. A full cover costs one width. Ordering the control first in the [label cover](../v16/RELAY.md#1-a-covering-charge-by-label) gives the private bit its own lower charge. A sign reading the two low bits of the repeated symbol also rejects both offsets and hence both double errors in either version.

## Thirty-two corrections

Use five private bits on mask 8 to choose one endpoint and one XOR offset from 1 to 16. At that endpoint use a byte made from two labels of mask 65 or 130. The histogram contains ten and fourteen labels respectively. Change only that endpoint's copy. The other copy does not occur at the opposite endpoint.

For each of the 65,536 observed pairs of bytes there are 32 equally likely original pairs with different seeds. The enumeration checks all 2,097,152 preimages. Even a joint deterministic inverse seeing just those endpoint words and other unchanged endpoint symbols can recover at most a fraction $1/32$ of the single originals. One fixed inverse attains the fraction. This bound concerns decoding the odd error column with those observations. It does not restrict a joint linear tensor construction.

Use instead the [V16 agreement test](../v16/PROOFS.md#4-test-agreement-only-among-remote-readers). For each of the two bytes and its paired copy, compute the parity of bits 0, 1 and 4. The product of the four associated signs is $s$. Multiply by $(1+s)/2$. Every correct word has $s=1$, since the paired bytes agree. One changed copy gives $s=-1$ for nine of the sixteen offsets. Both double errors are killed. Among linear masks on the five relevant bits, 9 is maximal. On offsets 1 through 15 a nonzero restriction to the low four bits rejects eight, and bit 4 can reject 16.

The participating sites are at heights $-7,-5,5,7$ in sixteenths. Put $\rho=(7/8)/\Delta$ and $\beta=\sqrt{257}/(\sqrt{305}+7)$. Use the projected tensor on clean rows, nine sixteenths of singles and every double. Divide by $Q$. Every numerical error has been killed exactly on these rows and every pure lift stays even. The only extra sign selector is on the remote sites. The private cover tilts the control masses by $1,(9/16)^\beta,1$ before restoring the allowed seeds. It costs at most

$$
 \rho-\log_2\left(2c+d(9/16)^\beta\right).
$$

| Proof applied to the 32-action family | Loss coefficient at most |
|---|---:|
| Clean alone | 1.748426 |
| Fixed inverse with ordinary cover | 1.688382 |
| Fixed inverse with private cover | 1.558954 |
| Full two-term filter | 1.509690 |
| V17 unrestricted bound | 1.509690 |
| New ungraded subset bound | 1.500951 |
| New grid theorem | 1.499816 |
| Existing sign with ordinary cover | 0.853434 |
| Existing sign with private cover | 0.768431 |

These are sufficient charges. The last two rely on the prescribed off-target words. The ordinary comparison already beats the cost target on this example, so a more elaborate correction selector would need separate justification. An all-clean control has zero loss by the basic congruence argument.

## Where the sign fails

Changing an ignored control copy in addition to the chosen byte leaves the sign unchanged. Changing both copies of a byte by the same offset defeats it, as does changing both endpoints by that offset on the two different bytes. All these variants keep off-target unit entries. The [perturbation table](results/sign_controls.csv) checks both control conditions for every pair of low five-bit values and every offset. In particular there are zero rejections for either paired change. The general proof allows such failures, diagonal errors and within-control class variation.

The examples, including the original V17 one, establish no lower bound on the cost of the best possible correction. The actual optimizing error in group 354 is unknown.
