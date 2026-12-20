# Two mixed-error examples in the group 354 box

The examples use the actual `g256` label supports and preserve the other coordinates exactly. They distinguish a failed certificate from a low-price representation. Both examples have integral $E,J$, zero numerical diagonal error, squared energy exactly $M$ and nearest-integer then modulo-$Q$ decoding at every cell. They are **constructed mathematical examples**. Histograms give the available labels, not a measured error realization.

The source reads all labels. Number the eight consumers from bottom to top, using heights in sixteenths. A label of mask 129 is read at the two extremes $-7,7$, mask 65 at $-7,5$, and mask 130 at $-5,7$. The histogram supplies respectively 12, 10 and 14 such 16-symbol labels. Mask 8 supplies private labels at $-1$. We concatenate six labels of a given two-reader mask into a high letter of 16 bits and a low letter of eight bits. Eight private labels supply a 32-bit auxiliary index. All of this is a local reindexing. Each construction specifies whole families of rows, so the factor from unused coordinates cancels from every density.

## Predictable classes and local correction

[Generator and tests](mixed16.py) · [Class counts](results/mixed_classes.csv) · [Test results](results/mixed_tests.csv)

Use mask 129. Of $N=65\,536$ high letters, take 21,845 clean, 21,846 one-error and 21,845 two-error sectors. Match 9,830 one-error sectors injectively to clean sectors, retaining all other coordinates. For clean partner $b$ and one-error partner $y$ set

$$
 T_b=Qe_b+Q^2e_y,\qquad T_y=e_b+Qe_y .
$$

These are rows of $T=QZ$ on the full remote word alphabet. Thus $T_b=QT_y$ and the clean-row lift is essential. Of the remaining one-error sectors, 1,704 flip the least significant bit of the low letter at one specified end. The site is a function of the high letter and the high letter is unchanged. Another 10,312 use one nonzero low-letter XOR offset selected by the private index. In two-error sectors use two distinct nonzero offsets at the same site. Balance the affected ends as evenly as possible. Add the unit residuals to $Qe_y$ and leave unspecified entries zero.

The global count rule, actual consistent-row pivot count, and the worst-case single remote-sign test below all charge more than $3/2$ widths. The simple two-term rule on one extreme plus $A$ counts only clean rows and one-error rows changing that extreme. The illustrated three-term rule uses two products differing only there and at $A$, plus one unrestricted product. Expanding powers by the positions of the unrestricted term gives the charge $\log_2(1+2^r)$ with $r=\|A-B\|/\Delta$. Even granting every two-error row touching that extreme, its count is insufficient. These are specific rules. Other choices of coefficients or schedules are possible.

**A positive result on the same rows.** Keep the clean sectors and the 1,704 deterministic sectors. Divide the clean rows by $Q$. On the deterministic rows leave $T$ intact. Its odd entry is precisely the erroneous cell. At each endpoint use its own high letter to undo the prescribed flip in the appropriate sectors. This is a local permutation. Correct rows are now the only odd entries. Equation (1) of [the proof](PROOFS.md) gives a loss of at most $\log_2(65536/23549)<1.477$ widths **for every lift** with this residual. The relay construction also applies since either extreme predicts clean versus one-error sectors from the correct high letter.

## No single reader predicts the class

[Generator and tests](hidden16.py) · [All 15 nonempty subsets of the four affected readers](results/hidden_subsets.csv) · [Bounds for the tested methods](results/hidden_tests.csv)

Use high and low letters $(X,u)$ of mask 65 and $(Y,v)$ of mask 130. Let the sector be $s=X\mathbin{\mathrm{xor}}Y$. No individual remote reader sees both high letters. Each local word is independent of $s$ under uniform assignments. Use consecutive sector intervals of sizes $n_0=21\,299$, $n_1=22\,938$, $n_2=21\,299$. Put $c=n_0/N$ and $d=n_1/N$.

Pair the first 9,176 single-error sectors with the first 9,176 clean sectors as above. Exchange $i$ and $i+n_0$ by XOR with $i\mathbin{\mathrm{xor}}(i+n_0)$ on $X$ for even $i$ or $Y$ for odd $i$, at both remote copies. This is an involution on the matched assignments. For all other one- or two-error sectors change a single remote low letter with the same offset convention as before, rotating over the four readers. The high letters and the private index do not change in these cells.

The next figures are **lower bounds on the loss charged by particular tests**. They are not lower bounds on actual savings. For clarity the figures are rounded downward.

| Test | Loss in full widths, at least | Reason |
|---|---:|---|
| Clean label cover | 1.5319 | Both high letters cost the same fraction of a width |
| Two-product full label cover | 1.5357 | Add one full selector bit |
| Three or more full products | 1.5849 | Selector alone |
| Consistent-row pivots | 1.6215 | Paired rows are proportional |
| One-reader formula (8) | 1.5145 | The high-letter XOR is hidden from each individual reader |
| Local activation count | 1.5127 | Exhaust all affected subsets |
| One remote sign followed by clean rows | 1.5381 | The private index varies independently of the signs |

**Label cover.** Under any distribution supported on the retained sector set of fraction $p$, the joint entropy of $(X,Y)$ is at most $\log_2(pN^2)$. The sum of its conditional deficits in (5), even interleaved with other labels, is at least $\log_2(1/p)$ since further conditioning only reduces entropy. Each affected high-letter label has relative width $b=W(\{A,-7,5\})/\Delta=W(\{A,-5,7\})/\Delta$. Use $p=c$ or $c+d$.

**One reader.** For any bit function of any one remote word, let $z$ be the probability of predicting clean. The captured masses are $cz$ and $d(1-z)$, also for randomized functions. Combining the two one-error classes in (8) only decreases its first term by the log-sum inequality. With type fraction $r$ of clean rows, the resulting term is

$$
 r\log_2(1/c)+(1-r)\log_2(1/d)+D_{\rm KL}((r,1-r)\Vert(z,1-z)).
$$

It already exceeds $3/2$ since $\max(c,d)<2^{-3/2}$. The label charges are nonnegative.

**Localized activation.** For a subset $U$ of the four affected readers, let $t$ be the fraction of all rows having one error visible in $U$ and let $r=W(U\cup\{A\})/\Delta$. Use the two-term polynomial filter just on $U$ for those rows and the identity on clean rows. On words with exact fraction $x$ active, the weighted product appears on at most $nx$ positions. Counting binary subsets gives a rate $h(x)$ up to $1/2$ and one thereafter. Including the first-hit cover, this particular rule charges

$$
 - (1-x)\log_2 c-x\log_2 t-h(x)+r\,h(\min(x,1/2)).
$$

For $x\le1/2$ upper-bound the negative of this charge by a tangent to $(1-r)h$ plus the two linear terms. For $x\ge1/2$ the loss is at least $r-\log_2(c+t)$. The code checks both bounds outward. Adding readers with no changes cannot increase the visible count or lower the width. The empty subset reduces to the clean count.

**Sign tests for both constructions.** Consider any product of local signs on remotes that is one on every correct tuple. Fix all other letters except the private index and the altered low letter. Varying the private index alone forces its site's sign to be constant on that fiber. If one endpoint of a duplicated low letter is absent, a change on that letter cannot be detected. Otherwise the two readers induce the same two-coloring of the 256 symbols up to a constant sign. This argument allows arbitrary functions on each site's entire word.

For a uniform correct low letter and one uniform distinct alternative, the largest probability of opposite colors is $128/255$. For two uniform distinct alternatives both opposite, it is $64/255$. Indeed if a color class has size $a$ among $l=256$, the probabilities are $2a(l-a)/(l(l-1))$ and $a(l-a)/(l(l-1))$. The private index modulo the corresponding list length differs from uniform in total variation by at most the list length divided by $2^{32}$. Add this allowance, grant all deterministic shifts when present, and pay at least the span of all visible endpoint pairs. A consistent wrong word always passes the sign. The bounds apply to selecting clean rows after this one sign projection.

**The second example still satisfies the desired inequality for its specified lift.** Project away both members of every matched pair at $A$. The remaining fraction is $m=1-2(9176)/65536$, with zero lift and unit off-target errors. The squared Frobenius cosine with the full target is exactly

$$
 \gamma^2=\frac{m^2}{m+(1-9176/65536)/Q^2}.
$$

The [ATG correlation theorem](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2381-L2418) bounds the loss by $\log_2(1/\gamma^2)<0.474$ widths. Here every label is shared by at least two points and every alphabet has size 16. The row projection is local. Arbitrarily changing the remaining lift can destroy this cosine. The example isolates an obstruction to the listed tests and supplies no low-price upper bound.

The two generators enumerate the high sectors with a representative choice of the remaining coordinates, check pair identities and decoding, and use the displayed symmetry counts for other choices. Neither enumerates the full $2^{96784}$ row box.
