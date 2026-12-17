# Mathematical audit of ATG for repeated inference

**Finding.** The project contains an exact formula for the price of shared labels, two specialized mathematical exclusion tests, and an experimental rule for ordering neural contractions. Only the last of these can change the order in a neural forward pass. On the four-mode model, a conventional rule based on intermediate sizes gives the same optimum. The arithmetic test has no justified decision to make on these neural logits.

The primary source is the December 11 edition of OpenAI's [*Arithmetic tensor geometry*](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md). The links below point to the corresponding LaTeX statements. This audit checks correspondence to those statements. It does not independently verify the preprint's proofs. All mathematical exclusions are conditional on the cited results and their input contracts. The numerical implementations use floating-point margins. They provide no interval certificates.

## 1. What the manuscript measures

**Euclidean geometry.** Put vector spaces at a finite set of auxiliary sites in the plane. A shared label of size $d$ on sites $I$ has diagonal tensor $D_I(d)=\sum_{j=1}^d\bigotimes_{s\in I} e_j$. A pair of sites makes a wire. Its dimension counts possible index values. It does not specify how many bytes a GPU transfers.

For independent labels, define

$$
Y=\bigotimes_{a} D_{I_a}(d_a),\qquad
w(Y)=\sum_a \Delta(I_a)\log_2 d_a.
$$

Here $\Delta$ is half the convex hull perimeter, taking a segment's length or zero for a point. The underlying spectral points multiply under tensor products, add on appropriate direct sums and cannot increase under separate linear maps at each site. A logarithm converts the product rule into price additivity. The planar formula predates the arithmetic extension. See [Euclidean tensor geometry, Theorem 1.1 and the planar specialization](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L9-L85) and [ATG §1, definitions and attribution](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L148-L181).

**Arithmetic extension.** ATG additionally studies $Y=Z+L+G$ where the grid, norm error and divisibility error must all describe the *same* tensor calculation. In the binary case $Z$ has entries in $2^{-b}\mathbb Z$, $G$ in $2^q\mathbb Z$, and $L$ is measured by its relative Frobenius norm. The two errors are different objects. A large wraparound correction can be exactly divisible. An ordinary small residual need not be divisible. [Theorem 1.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L202-L260) states a planar bound. [Theorem 5.8](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1182-L1199) supplies the modular spectral plane needed for the sharper [Theorem 8.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L1877-L1910).

Finite binary floats are dyadic, so some common denominator can exist for a finite array. This fact alone supplies neither a useful ratio of denominator bits to congruence bits nor a model of the raw scores before rounding. The GPU pipelines do not guarantee a final modular lift or a factorization of their rounded logits into the required banks.

**Local and global arithmetic.** The manuscript's [field trace construction](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L314-L364) relates approximations at different embeddings and finite places of a number field to one divisible tensor. That argument controls denominators, conjugates and polynomial families with uniform spectral bounds. Neither the synthetic binary tests nor neural inference construct such a family or perform that transfer. The tests specialize the finite inequality directly.

### Why repetitions are not tensor powers

For a fixed product of shared labels, $w(Y^{\otimes r})=r w(Y)$ at the same placement. Each entry of $Y^{\otimes r}$ is a **product** of entries selected using $r$ independent index tuples. The asymptotic [Corollary 1.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L261-L283) additionally requires vanishing relative norm error, $b_r/q_r\to 0$, and a subexponential number of restricted wire products for its largest-summand claim.

Even for a purely linear map $W$ on $p$ features, stacking $r$ independent calls gives the block map $I_r\otimes W$ with input dimension $rp$. The tensor power $W^{\otimes r}$ instead acts on a space of dimension $p^r$ and multiplies matrix entries. Replaying one identical request can use a single stored output. Neither replay nor statistical independence constructs the tensor-power target. The four-mode network has a Kronecker product of four **different** mode maps within one linear block. It also has nonlinear operations downstream. Nothing ties a request count to the multiplicity in the corollary. Repetition is a workload variable throughout this study.

## 2. Implementation inventory

Locations are relative to the study folder. The copied atg_gpu library contains the original inference and matrix-chain routines. The study's certificate.py preserves the earlier exploratory retrieval routines. Section 4 here supplies the derivation referenced as ATG.md in that file. Module names in the tables identify the actual decision points.

### Geometry and planning

| Component and classification | Source and implementation | Inputs, outputs and decision | Assumptions and finding |
|---|---|---|---|
| Shared-label price · direct Euclidean application | ATG §1 above. [geometry.py](geometry.py), half_perimeter, wire_cost, product_cost | Sites, positive integer alphabet sizes and a power give a scalar price. Supplies exact synthetic expectations and primitive terms for the plan score. | The shared-label formula applies to the declared diagonal factors and their independent products. The code evaluates this special case, never a general spectral functional on arbitrary data. |
| Legacy chain score · derived heuristic | Pairwise wire formula. [atg_gpu/optimizer.py](atg_gpu/optimizer.py), plans and Plan.wire_cost | Matrix dimensions, batch and postorder schedule give a sum of step distances times log₂ of temporary element counts. The legacy enumerator computes this even when its use for selection is disabled. | Treats each temporary as a single wire and step number as position. These choices describe a constructed graph. No reduction of the inference problem to a fixed shared-label target has been established. |
| Legacy shortlist and static pick · derived heuristic | No theorem for the 10% window. [atg_gpu/optimizer.py](atg_gpu/optimizer.py), shortlist, geometry_pick and optimize | Feasible plans, budget and geometry flag give a shortlist or fixed order. The shortlist retains the minimum multiply-accumulate (MAC) plan and prioritizes cheap geometry within a MAC window. | Candidate ordering can change only when alternatives exist. Timed selection and tolerance checks are conventional. A comparison against left-to-right ordering alone cannot identify a geometric contribution. |
| Neural mode ordering · derived heuristic | Same wire formula. [modes.py](modes.py), ModeClassifier.forward and [planning.py](planning.py), sizes, wire_score, rank_plans and choose | Four dimensions, four output sizes and batch determine scores for 24 orders. The minimum changes only the linear mode block. The ordinary MLP and CNN have no such choice. | Exact-arithmetic commutation holds because the maps operate on distinct axes without biases or intervening nonlinearities. Floating-point agreement is empirical. The geometric interpretation is unverified. The conventional control has the same optimum under the default placement. |
| Alternative site placement · unproven extension | ATG §1 allows the analyst to move sites. [planning.py](planning.py), wire_score with axes enabled | Assigning each mode its axis number as a coordinate changes wire lengths to the absolute differences of successive axis numbers and can change the selected order. | The geometric calculation is valid on the proposed sites. No independently measured hardware distance justifies that placement. Sensitivity to it is a diagnostic. |
| Runtime or communication prediction · unproven extension | No runtime theorem in the cited statements. See [ATG's normalization and monotonicity](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L219-L239). | A score is a hypothesis about relative performance. No conversion to milliseconds, joules or physical bytes is defined. | Dilating every site multiplies all prices by the dilation while the identical executed program can be retained. A meaningful empirical mapping would need hardware calibration and held-out prediction tests. |

The [placement sensitivity test](placement_check.py) changes the axis-to-coordinate assignment and reads recorded graph times. Its two-direction conventional comparator requires an ordered set of four distinct collinear sites and the observed size bounds. All 24 assignments admit the same choice under the two rules on these dimensions. This post hoc comparison is a diagnostic. The [legacy replay](LEGACY.md) independently substitutes ordinary temporary volume for the original matrix-chain score.

### Finite mathematical screens

| Component and classification | Source and implementation | Inputs, outputs and decision | Assumptions and finding |
|---|---|---|---|
| Rectangle price bound · direct Euclidean specialization | [Feng §14.4, equation 14.5](https://arxiv.org/html/2612.21913v1#S14.SS4), [Euclidean sum rule](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L110-L118). [certificate.py](certificate.py), _gap and [arithmetic.py](arithmetic.py), rectangle | Address bits and two rank caps give an upper bound for each bank's price and a lower bound on the normalized price deficit. This feeds both screens. | Requires exactly the two specified pairings and the shared-label target below. Satisfied by the symbolic retrieval family. These conditions have not been shown for neural logits. |
| Real correlation floor · direct theorem application with a derived error conversion | [ATG Theorem 8.3](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2198-L2213). certificate.real_bound and arithmetic.retrieval_test without grid parameters | The gap gives a lower bound on full-table relative error. A floor above the requested tolerance excludes that candidate family. | Applies to real or complex scores of matching format. The proof relies on ATG but this use has no modular arithmetic in its inputs. No conclusions about argmax accuracy or wall time follow. |
| Fixed-point exclusion · direct arithmetic specialization | ATG Theorems 5.8 and 8.1 above and [Feng Lemma 14.3a](https://arxiv.org/html/2612.21913v1#S14.SS4). certificate.modular_test, arithmetic.two_error and retrieval_test with b and q | A normalized gap, tolerance, fractional bits and congruence bits give a margin and an exclusion flag. | Requires a known grid before lifting, congruence after lifting and zero excess gathering cost for this simplified expression. These contracts are stipulated in synthetic cases. A call to two_error alone cannot verify them. The neural experiments lack them. |
| Neural applicability check · conventional safeguard | Preconditions of §4 below. [planning.py](planning.py), arithmetic_gate and choose | A caller-supplied specification identifies the target, widths, grid and lift. Without it, the output is inapplicable and no candidate changes. | The gate trusts the caller's assertion. No neural model supplies a specification. D and D-R differ only in a separately timed planning check. Their steady-state timings exclude that check. The retrieval family tests a positive exclusion separately. |
| Exact recovery and synthetic ablation · derived specialization | ATG Theorem 8.1. [ablate_arithmetic.py](ablate_arithmetic.py), decide and materialized_check | Switches, widths, error tolerance and grid give an exclusion or abstention. With exact recovery the code sets the effective denominator bits to zero since $Z=Y-G$ must be integral. | Valid for this integral target and divisible lifts. For positive tolerance the nominal grid remains. Wrapped tests need both the gap and arithmetic parameters. The [ablation](ARITHMETIC.md) compares decisions against abstentions and checks a realizable two-label table with exact rationals. |
| Classical baselines and dispatch · conventional, with optional real certificate | [Feng §14.2](https://arxiv.org/html/2612.21913v1#S14.SS2). arithmetic.restricted_rank, certificate.rank_bound, tensor_product_bound and screen | Widths and optional product structure give ordinary flattening-rank floors. The dispatcher may stop at the first exclusion or test the ATG real floor. | Restricted rank applies to unwrapped real tables. Mixed flattening additionally requires each bank to factor across tiles. These are separate from the modular test. A width rejected by an earlier rank check provides no incremental ATG credit. |

**Checks with actual tensors.** [validate_math.py](validate_math.py) constructs powers of a binary three-way diagonal by Kronecker multiplication. Regrouping the local indices gives a diagonal of size $2^r$. It also constructs the [manuscript's equilateral triangle example](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L284-L313). On a unit triangle, a 64-way shared label has price 9. The little Coppersmith–Winograd tensor has the same three flattening ranks of 64, yet its three summands give a price ceiling of $\log_2(63)+1.5\log_2(3)\approx8.355$. Keeping 16 diagonal terms instead gives price 6 and cosine $1/2$, saturating Theorem 8.3. These are direct checks of the price and correlation formulas.

The separate four-label fixed-point example constructs nonzero $L$ and $G$ by rounding and wrapping. It verifies the grid, congruence and norm identities. Saturating the same integers fails the congruence check. This example establishes the error decomposition only. The large-width retrieval exclusions use symbolic bounds, with no claim that such a table was allocated or timed. See [the individual tests and expected values](results/math.json).

### Engineering controls

| Component and classification | Source and implementation | Inputs, outputs and decision | Assumptions and finding |
|---|---|---|---|
| Reassociation and timing · conventional | Matrix associativity and empirical tuning. [atg_gpu/optimizer.py](atg_gpu/optimizer.py), _trees, Plan.run, prepare, measure, choose and CompiledChain | Shapes and sample tensors give a feasible timed execution plan. | The algebra applies to conforming products. Float rounding and runtime depend on order. An observed winner is conditional on calibration. |
| Fixed weights and fusion · conventional | Affine composition and distributivity. [atg_gpu/frozen.py](atg_gpu/frozen.py), freeze and [atg_gpu/fusion.py](atg_gpu/fusion.py), fuse_model | Fixed factors or an evaluation-mode module give cached products or a rewritten graph. | Requires stable weights, valid running statistics and compatible linear branches. No rewrite can move a product across an arbitrary nonlinearity. Neither code path calls the ATG planner. |
| CUDA replay and reuse · conventional | [PyTorch CUDA Graphs](https://docs.pytorch.org/docs/stable/notes/cuda.html#cuda-graphs). [atg_gpu/inference.py](atg_gpu/inference.py), _Replay, Predictor and _prepare | A stable input layout and frozen model yield a replay path with input copy and independent cloned output. | Static, capture-safe execution and serial access are required. Capturing operations does not form tensor powers. |
| Neural controls · conventional | [planning.py](planning.py), rank_plans and [conventional.py](conventional.py), build | A common plan set gives a native, minimum temporary size, minimum MAC or empirically fastest calibrated order. Identical model, order, rewrite and replay choices share the compiled path. | Requires a stable calibration workload. The geometric scores recorded by describe for all arms are annotations. Conventional selectors never consult them. No weight training depends on a selector. |
| Whole-batch memoization · conventional | [reuse.py](reuse.py), Runner in [run_study.py](run_study.py) | A host batch's bytes index a least recently used cache of whole outputs. A hit skips device work and returns a clone. | Requires fixed shape, dtype, model, order and deterministic evaluation per cache. Partial overlap alone cannot hit this cache. |
| Supplementary half-batch reuse · conventional | [reuse_study.py](reuse_study.py), HiddenCache, HalfLogits and run | Exact half-batch bytes identify reusable results. Hidden saves the four mode maps' outputs on the GPU, joins both halves and always runs the classifier tail. Logits saves final scores on the CPU and joins them there. Split and Halves respectively run the same computations with zero cache capacity. | These paths use E's order and assume independent examples, fixed half sizes and stable weights. Replay clones protect stored activations. Comparing Split with Hidden or Halves with Logits isolates caching within a fixed split. A comparison against E also changes execution granularity. |
| Accuracy gates · conventional | Direct numerical comparison. optimizer.errors, inference._reference, inference._prepare and [quality.py](quality.py), evaluate | Candidate scores, references and tolerances give empirical acceptance decisions. The study checks relative error, KL divergence and class agreement. | Legacy chain checks use FP64 references. Neural checks use the original model. Tests on selected batches cannot provide a uniform theorem or a modular decomposition. |

**How to read the supplement.** Each 16-request stream starts empty. With half-batch strides, 15 of 32 halves recur exactly. With disjoint requests none recur. The four diagnostic paths count lookups per half, while whole-batch paths count one per request. The comparison measures exact reuse on the four-mode network. Neither semantic similarity nor ATG determines a cache hit. The supplement records graph capture time separately and omits full setup costs for the four split paths. Its estimates are kept separate from the main experiment.

## 3. Why the matched control can agree exactly

Consider the four mode maps with input sizes $(4,7,4,7)$ and output sizes $(5,9,3,5)$. Write $r_i=o_i/a_i$ for the output/input ratio of axis $i$. If the tensor contains $S$ elements before two consecutive maps $i,j$, the first temporary contains $Sr_i$ or $Sr_j$ elements. Both orders produce exactly $Sr_ir_j$ elements after the pair. All other intermediate sizes coincide.

With consecutive unit-spaced sites and a common batch, minimizing the sum of logarithms of intermediate sizes therefore prefers $i$ before $j$ precisely when $r_i<r_j$. Minimizing the sum of sizes makes **the same comparison**. Adjacent swaps prove that sorting by nondecreasing ratio optimizes both scores. This equality of optima does not require the two scores to rank every nonoptimal permutation identically.

| Rule | Zero-based mode order | Three intermediate sizes per sample | MACs in mode block per sample |
|---|---|---|---:|
| Unit-spaced geometric minimum | 3, 2, 0, 1 | 560, 420, 525 | 12,425 |
| Minimum sum of intermediate sizes | 3, 2, 0, 1 | 560, 420, 525 | 12,425 |
| Minimum MACs | 2, 3, 1, 0 | 588, 420, 540 | 11,772 |
| Axis placement minimum | 3, 2, 1, 0 | 560, 420, 540 | 12,080 |
| Native | 0, 1, 2, 3 | 980, 1,260, 945 | 21,245 |

The MAC count sums the number of output elements at each step times that axis's original size. It excludes the unchanged classifier tail and layout copies. Multiplying the batch by $B$ adds $3\log_2 B$ to this unit-distance score. It changes neither optimum. The axis placement row follows by enumerating all 24 orders at batch one. Its three lengths are one each, the smallest possible. Its lead therefore persists for all integer batches of at least one.

**Consequence for attribution.** D and E compile the same order and use identical cache and backend policies. Their numerical kernels implement the same plan. A latency difference after setup cannot demonstrate unique geometric acceleration. A difference in planning overhead is measurable separately. A different result for another position rule would justify testing that heuristic against equally informed conventional alternatives.

## 4. Checking the two-bank calculation

The application to retrieval comes from [Pengbin Feng, *Arithmetic Tensor Geometry and the Cost of Sharing Information*, §14](https://arxiv.org/html/2612.21913v1#S14). Let $d=2^n$ and target $Y_{ijkl}=[i=k][j=l]$. For every ordered quadruple, require raw scores of the form

$$
X_{ijkl}=\sum_{a=1}^{m} A^a_{ij}B^a_{kl}+\sum_{c=1}^{v} C^c_{il}D^c_{jk}.
$$

The target has Frobenius norm $d$. The objective uses every one of its $d^4$ entries. Allowing the third pairing $(ik)(jl)$ would represent the target with one product and invalidate this restriction. See [Feng §14.1](https://arxiv.org/html/2612.21913v1#S14.SS1).

**Rank control.** For each integer $1\le r\le d$, the restricted flattening argument in [Feng, equation 14.3](https://arxiv.org/html/2612.21913v1#S14.SS2) gives a rank fraction at most $(m+v r^2)/(dr)$ or its version with the two widths interchanged. For the minimum fraction $f$ over both orientations and all $r$, the relative error floor is $\sqrt{\max(0,1-f)}$. The objective is a positive multiple of $m/r+vr$, so checking the integers surrounding $\sqrt{m/v}$ after clamping to the range suffices in the first orientation. This rank argument cannot be carried through an arbitrary modular lift.

**Rectangle.** Use the four corners $(\pm\cos t,\pm\sin t)$ in cyclic order. Opposite equalities have total price $4n$, and $\Delta=2(\cos t+\sin t)$. With $u=\log_2 m/(2n)$ and $z=\log_2 v/(2n)$ inside $u^2+z^2<1$, set $\phi=\arccos u$, $\psi=\arcsin z$, $t=(\phi+\psi)/2$. The two internal-wire constructions in Feng §14.4 yield equal price bounds. The sum costs at most one additional common bit. Write $\mathcal P$ for the supremum of compatible ordinary spectral prices on the plane. A nonnegative lower bound on $(w(Y)-\mathcal P(X))/\Delta$ is

$$
\lambda=\max\{0,\ 4n[1-\cos((\phi-\psi)/2)]/\Delta-1\}.
$$

The zero fallback is valid because gathering all four inputs at the center costs $4n$, sufficient for *any* table of this format. The same fact forces the excess correction costs in Theorem 8.1 to vanish. Outside this construction a reported zero is inconclusive.

**Real scores.** Theorem 8.3 bounds the squared Frobenius cosine by $2^{-\lambda}$. Orthogonal projection onto the line through $X$ gives relative error at least $\sqrt{1-2^{-\lambda}}$. If $X$ vanishes or is orthogonal to the target, the relative error is already at least one. For $m=v=d$, the bound uses $\lambda=\max(0,n[\sqrt2-(1+\sqrt3)/2]-1)$. At 24 bits the floor is about 0.32064 while the restricted rank floor is zero. This is a formula evaluated on widths, without constructing a dense table.

**Modular scores.** Put $Z=X$ on the grid $2^{-b}\mathbb Z$ before adjustment. Require the adjusted table to equal $Z+G$ where every entry of $G$ is a multiple of $2^q$. For relative error $e=\|Y-Z-G\|_F/\|Y\|_F$, compute $\alpha=\log_2(1+3e)$, $\beta=b/(b+q)$ and $\theta=1-\alpha-\beta$. When $\theta>0$, Theorem 8.1 gives

$$
\theta\,[w(Y)-\mathcal P(Z)]\le \alpha K_L+\beta K_G+\Delta h(\theta,\alpha,\beta),
\qquad K_A=\max(0,\mathcal P(A)-w(Y)),\quad K_0=0.
$$

The rectangle has $K_L=K_G=0$. Dividing by $\Delta$ and inserting our lower bound gives the necessary condition checked in the code.

$$
\theta\lambda\le h(\theta,\alpha,\beta),\qquad h(p)=-\sum_i p_i\log_2 p_i.
$$

This tests a tolerance because $h/\theta$ is nondecreasing in $\alpha$ for fixed $\beta$ while $\theta>0$. In the interior, its derivative times $\theta^2$ equals $-(1-\beta)\log_2\alpha-\beta\log_2\beta\ge0$. The ratio is continuous at zero components under $0\log_2 0=0$. A strictly positive violation beyond the numerical guard excludes the tolerance. For $m=v=d=2^{32}$, $b=1$, $q=31$ and $e=0.01$, the excess over the right side is about 0.04906. An inconclusive result is never evidence of feasibility. The computation uses a finite inequality and does not substitute a finite input into an asymptotic limit.

## 5. Unresolved assumptions and falsification tests

1. **Target correspondence.** Specify a shared-label target, local maps and admissible alternatives for the actual neural computation. Show how each kernel schedule represents the same placed tensor. The present size proxy does not supply that construction.
2. **Hardware correspondence.** Fit and test the placement against held-out hardware traffic or latency, controlling for MACs, memory layout, launch overhead and temporary sizes. A score's units are arbitrary until a physical mapping is justified.
3. **Arithmetic correspondence.** Derive the denominator and congruence spaces of the final scores, including every rounding, overflow, rescaling and nonlinearity. Demonstrate an arithmetic-specific change of feasible plans at equal output quality. A gate that declines to apply cannot measure this effect.
4. **Power correspondence.** Construct a family of actual tensor powers with the required error rates and branch growth, or analyze repeated requests as ordinary batches and cache accesses. More trials cannot establish this identity.
5. **Generality.** For a claimed geometric advantage, find a setting where the geometric decision differs from strong controls. Reproduce any advantage on held-out shapes and models. Agreement on the four-mode optimum limits what this comparison can identify. Other placements remain open.
