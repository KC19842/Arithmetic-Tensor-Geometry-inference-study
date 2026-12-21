# A failure of the filter and a successful local correction

**The same admissible example separates two proof methods.** A fixed set of readers, subset expansion and separate translation covers charge at least 1.512774 widths. A local correction proves a loss of at most 1.217617 widths on those same numerical rows for every integral lift. This is a counterexample to the sufficiency of the first method. It gives no counterexample to the price conjecture.

[Generator](obstruction.py) · [All 255 nonempty reader sets](results/obstruction.csv) · [Independent calculation](independent.py)

## Admissible construction

Use the actual group 354 `g256` label counts. Twelve 16-symbol labels of mask 129 are available. Four supply a 16-bit control letter $W_0$ read at $A,R_{-7},R_7$. Every bit of this letter has the full width $\Delta$. Use separate low bits on mask 65, read remotely at $-7,5$, and mask 130, read remotely at $-5,7$. Do not change the control letter.

| Values of the control letter | Numerical error pattern |
|---|---|
| First 21,299 | Clean |
| Next 9,176 | One error. Alternate flipping both copies of the first low bit and both copies of the second |
| Next 13,762 | One error. Flip just one remote copy, rotating through $-7,-5,5,7$ |
| Last 21,299 | Two distinct errors. Flip only $-7$ in one column and only $7$ in the other |

Each off-target numerical residual is one. The diagonal numerical residual is zero. The energy per row averages $(22938+2\cdot21299)/65536=1$, and decoding succeeds for every integral lift. The examples are mathematical constructions on the specified alphabet. They make no claim about observed residuals.

## Class of arguments ruled out

Fix any nonempty $U$ of the eight readers. At each site take any local projection of its word, then use an injective code of the tuple of projected words. Clean rows cost no activation. A row with errors may be activated by one binomial if the projected bad tuples all agree and differ from the correct tuple. Retain any family of active-position sets. Pay one selector for their subset expansion on $\{A\}\cup U$ and separate selectors for shifts or permutations of original labels. The argument allows several successive label covers. It also allows dropping arbitrary eligible rows.

A double row can never qualify in this class. If one flip is invisible its projection is the target. If both flips are visible, they occur in disjoint coordinates of the projected tuple and give different bad tuples. A single error can qualify only when at least one altered site belongs to $U$. These restrictions allow an upper bound on the number of usable sectors that is independent of any other coordinates. A constant-size collision of different tuples in a deliberately noninjective joint code, a different correction, or a more efficient representation of the selector itself would require another argument.

## A lower bound on the charge, including nonconstant types

Put $c=21299/65536$. Write $t$ for the fraction of control values with one error touching $U$ and $r=W(\{A\}\cup U)/\Delta$. For a family $\mathcal K$ of allowed active position sets in $n$ copies, the fraction of control strings which can occur is at most
$$
 p=\sum_{K\in\mathcal K}c^{n-|K|}t^{|K|}.
$$
The selector for subset expansion has $L\ge|\mathcal K|$ entries because it contains every $K$ itself. Permutations of other labels leave the control string unchanged. Covering all control strings therefore needs at least $1/p$ choices of the combined permutations acting on the control bits. Each such selector has full width. Multiplying their cardinalities is already an optimistic count. Splitting the cover into successive steps cannot lower this requirement for this class of transformations.

Choose $0<z<1$ and a lower certificate $\lambda$ such that
$$
 c\le2^{-\lambda}(1-z)^{1-r},\qquad
 t\le2^{-\lambda}z^{1-r}.
$$
For $0<r<1$, set $q_K=(1-z)^{n-|K|}z^{|K|}$. Concavity or Hölder's inequality gives
$$
 p\le 2^{-n\lambda}\sum_{K\in\mathcal K}q_K^{1-r}
 \le 2^{-n\lambda}|\mathcal K|^r
 \le 2^{-n\lambda}L^r.
$$
For $r=1$ use the termwise bound with $\lambda=-\log_2\max(c,t)$. For $t=0$ only clean positions are possible, giving $-\log_2 c$. Consequently
$$
 r\log_2 L+\log_2(1/p)\ge n\lambda .
$$
This lower bound on what the rule pays holds at every power and grants free polynomial evaluation. It allows correlated placements of the active positions.

For each $U$, [the program](obstruction.py) proposes a rational tilt $z$ and proves both logarithmic inequalities using lower bounds on $r$ and outward bounds on the logarithms. All 255 nonempty choices pass with $\lambda\ge1.512774266978304$. The smallest recorded certificate occurs at $U=\{R_{-7},R_{-5}\}$. The empty choice retains at most the clean fraction. The [independent check](independent.py) reconstructs the hulls, the counts and the two inequalities with decimal arithmetic. The same argument covers a product of separate blocks that use different fixed $U$ when the costs are added block by block.

## Why this is not a price counterexample

Both outer sites know $W_0$. Keep the clean rows and the single-flip rows at $-7$ or $7$. Divide clean rows by $Q$ at $A$. On the selected single-flip rows leave $T$ intact, so only the erroneous unit column is odd. At the specified extreme undo the flip, conditioned locally on $W_0$. This permutation on the entire basis preserves even entries for any lift. The correct cell is now the unique odd cell in each retained row.

The retained count is $21299+3441+3440=28180$. Apply the [first-hit cover](../v16/AUDIT.md#common-reader-proof) and [integral congruence theorem](PROOF.md#what-comes-from-atg). This gives a loss at most $\log_2(65536/28180)\Delta<1.217617\Delta$. The correction uses the information at the outer readers in a way that the fixed projection and translation argument does not price.
