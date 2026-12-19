# Can a joint code beat one conventional split?

The answer is **no in two different settings**. Both use 26 fractional bits, modulus $Q=2^{26}$, the V13 global error budget and exact elementwise decoding. Both optimize ordinary spectral price. [Communication and decoding costs](../operations/README.md) are a separate question.

| Setting | What can change | Minimum price |
|---|---|---|
| [One bit on ABC, another on AB](UNRESTRICTED.md) | Any admissible tensor, including arbitrary modular lifts | $\min(W(ABC),2\lvert AB\rvert)$ |
| [Any hypergraph of dyadic labels](MONOMIAL.md) | New shared bits, arbitrary local alphabet permutations and nonzero local scalings | Original price minus the largest gain from splitting one bit |

The first result includes arbitrary sums and cancellations for the given shape. The second permits arbitrarily many labels, overlapping consumers, cycles and nonlinear relabelings, but requires a product support up to local permutations and factorizable weights. In that class the exact threshold for a positive saving, when possible, is a magnitude cap of $Q$. The proofs also give [a rank-one cut obstruction and bounds for a single bit at many sites](UNRESTRICTED.md). General unrestricted optimality for 16-symbol labels remains open.

## A four-word example

Take bits $u,v$. The four target words have local coordinates $((u,v),(u,v),u)$ at $A,B,C$. For one pair the block

$$
\begin{pmatrix}1&1/Q\\ Q&1\end{pmatrix}
$$

has rank one and decodes to the identity by rounding and reduction. Pair $v$ between $A$ and $B$ to leave a single shared bit on the triangle. Alternatively separate $C$ from the two copies of $u$ at $A,B$ to leave two bits on the segment. Either split spends two squared grid units out of four. In an equilateral unit triangle the respective prices are $1.5$ and $2$. With $A=(0,0),B=(1,0),C=(0,2)$ they are $(3+\sqrt5)/2$ and $2$. The optimal split changes with geometry. Joint representations cannot improve either minimum.

## Replay and certificates

From the repository root with Python 3.10 or newer, run the first command to rebuild and byte-compare all tables. The second writes a separate copy to a new directory.

```sh
python -B unrestricted/joint/run.py
python -B unrestricted/joint/run.py --out new-joint-results
```

* [overlap.py](overlap.py) exhausts the **617,153** integral residuals of squared norm at most four in 32 cells. A two-pivot Schur complement and an independent minor test give the same 16 survivors for the simultaneous rank-two case. The [elimination counts](results/elimination.csv) are grouped by squared norm. In [survivors.csv](results/survivors.csv), suffixes 0 and 1 give the two slices. Each residual has the indicated sign at the indicated cell. [run.py](run.py) verifies an explicit lift with transposed modular cells, checking all 32 entries, three integer flattening ranks and the alternate split. The determinant pencil in the proof handles **every** compatible lift. The residual enumeration alone does not exclude a better code.
* [supports.py](supports.py) tests [12,283 incidence pairs](results/supports.csv) with equal local dimensions. Each old hypergraph has the stated number of bits and the new one has one more. Each row exhausts multisets of nonempty supports on labeled sites, excluding isolated sites. The columns record successive failures of the projection range, monotonicity and split conditions. For the remaining pairs every qualifying split dominates the proposed saving on every cut. Passing these necessary tests alone gives no construction.
* [permutations.csv](results/permutations.csv) tests 70,900 actual local relabelings on the three smallest panels, counting 1,144 inclusions with multiplicity. Site $i$ is bit $i$ of each decimal support mask, starting at zero. A separate [eight-symbol check](results/nonlinear.csv) fixes two sites and exhausts all $8!$ permutations at the third. Sixteen preserve inclusion and eight of those fail the affine identity over binary vectors. These checks concern support inclusion only.

[Summary](results/summary.json) · [V14 study](../README.md)
