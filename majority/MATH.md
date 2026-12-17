# How much can a split of binary products save?

These are exploratory derivations. No priority claim is intended. [METHOD.md](METHOD.md) details the finite exact calculation. Throughout, n is odd, d = 2ⁿ, t = (n+1)/2, q ≥ 1 and channels are integer-valued. We seek exact equality after reduction modulo 2ᑫ. No predictive link between a mathematical channel and a hardware operation is assumed.

## From one bit to two banks

For bit values i,j,k,l we have P = A+B, where

    P = [i=k][j=l],     A = (j−i)(l−k),     B = [i=l][j=k].

Multiply this identity over independent bit positions. This is a literal tensor product of local equality tables. It has nothing to do with counting inference requests. The 2ⁿ terms have A on a subset of the positions and B on its complement. Give terms with at least t factors A to the first bank and all other terms to the second. This is the majority split.

The first matrix has rows ij and columns kl. The second has rows il and columns kj. In each ordering P is the 4 × 4 identity on one bit and the favored term D has form eeᵀ with eᵀe = 2. Its other term is I−D. The ordinary bank is the sum of coefficients of degrees ≥ t in the tensor product of I−D+xD over all positions.

### Ordinary matrix rank

In a real eigenbasis of D there is one special direction of eigenvalue 2 and three directions of eigenvalue 0. A basis word with k special directions has eigenvalue equal to the degree ≥ t tail of (1−x)ᵏ at x=2, multiplied by (−1)ᵏ. This vanishes when k<t. For k≥t and t≥2, Taylor's remainder equals a nonzero constant times

    ∫₀² (2−x)^(t−1) (1−x)^(k−t) dx.

Pairing points x and 2−x for x in (0,1) makes this integral positive even when k−t is odd. The n=1 case follows directly. The rank is consequently

    R = Σ_{k=t}ⁿ C(n,k) 3^(n−k).

The integral basis method in [factors.py](factors.py) attains R without numerical approximation. With columns e and one coordinate f satisfying eᵀf=1 on the two active coordinates, the change is unimodular. The two other coordinates are inactive. After the congruence described in [METHOD §4](METHOD.md), a block with a active positions has entries indexed by subsets S,T, with p=a−t,

    M[S,T] = (−1)^(|S|+|T|) 2^|S∩T| [|S∪T|≤p].

Every nonzero row has |S|≤p. Counting these rows across the C(n,a)2^(n−a) copies gives R. Each row is one outer product. Undo the basis transform on both sides to recover explicit factors.

### Cover and elimination

Modulo 2ᑫ a surviving entry also requires |S∩T|≤q−1. Consequently |S|+|T|≤p+q−1. Keep every row of size ≤r as one outer product, then every remaining column of size ≤p+q−2−r as one outer product. A cutoff of −1 means no rows. Minimize this count over r, including the option to keep all rows. This is the cover control. It yields a valid upper bound.

Elimination gives the minimum for the specified residue matrix. [factors.py](factors.py) builds explicit arrays for small cases by subtracting one outer product at a time from these blocks. [fixed_ranks.py](fixed_ranks.py) uses a different change of basis and verifies smaller simultaneous direct sums to compute the exact count through n=21. Each nonzero modular pivot has a matching lower bound by counting the elements killed by doubling in the matrix image. See [METHOD §3](METHOD.md). The calculation does not certify minimality across different choices of the two bank matrices.

### A working formula for large fields

For a specific input, each bit requires A only, B only, neither, or both. The last case has A=−1 and B=1. If neither is available anywhere the value is zero. Otherwise, with u forced A positions and c mixed positions the generating polynomial is xᵘ(1−x)ᶜ. For c>0 and 1≤t−u≤c its degree ≥t tail at x=1 is

    (−1)^(t−u) C(c−1,t−u−1).

All other mixed tails vanish. For c=0 the first bank simply tests u≥t. This evaluates a single score in the majority construction without forming the arrays. The timing tables label it majority_formula. It does not measure dense execution at 21 bits.

## Limits on other allocations of the same terms

Allow any integer coefficient c_S for the first bank on the term with A positions S and coefficient 1−c_S for the second bank. The matrices are allowed any integer factorizations of the prescribed residues. The following bounds apply to that family alone. The coefficients can depend on S. Reduction modulo two suffices for lower bounds.

### Arbitrary term allocation

In an active set U of a positions, the parity matrix on row and column masks X,Y has value zero if they overlap. Otherwise it equals c_{U∖(X∪Y)} mod 2 for the first bank. This follows from the same congruence, since the favored term is forced outside X∪Y. In the second bank use coefficients 1−c_{complement S} with S denoting the favored B positions.

If an odd favored set S of size k lies inside U, restrict rows to all X ⊆ U∖S and columns to (U∖S)∖X′ for all X′ ⊆ U∖S. A nonzero requires X ⊆ X′, and all diagonal entries equal one. Ordering by subset size gives a triangular submatrix of rank 2^(a−k).

Choose a uniformly random permutation and let S_j be its j-position prefix. Take k to be the first prefix with odd first coefficient, using n+1 if none. For the first bank take U=S_a for a≥k. For the second take U=complement S_{n−a} for a≥n−k+1, which contains the favored complement of S_{k−1}. Empty ranges contribute zero. Both choices give uniform a-subsets before conditioning. Average the rank bounds over permutations, multiplying by C(n,a)2^(n−a) for the block copies. No independence between k and U is needed.

With T(k)=Σ_{a≥k} C(n,a) and F(k)=2^(n−k)T(k), F(n+1)=0, the total width satisfies

    m+v ≥ E[F(k)+F(n−k+1)] ≥ 2^(2n−t).

Indeed the two T values sum to 2ⁿ by symmetry. The larger one carries the larger of the weights 2^(n−t)2^±|k−t|. Their weighted sum is smallest at k=t. At n=21 the result is **at least 2,147,483,648 total channels** even for non-symmetric term assignments. [Exhaustive checks](results/allocations.csv) cover all parity assignments at n=1 and 3, and all layer-symmetric parity assignments at n=5.

### Symmetric term allocation and scaling

Suppose the coefficient depends only on |S|. At least one bank owns an entire odd layer of s=t or s=t−1 favored positions, by looking at the first bank's t layer and its complement. Fix a≥t and r=floor((a−t)/2). Choose e=a−s−2r column-only positions. There are at most two. On the other a−e positions use r-subsets for rows and columns, adjoining all e fixed positions to each column. The submatrix modulo two is precisely disjointness of r-subsets, because every disjoint pair leaves s favored positions.

Put b=a−e. Here 4r≤b by a≤2t−1. The disjointness matrix over the two-element field is the sum over 0≤j≤r of Z_j Z_jᵀ, with Z_j[X,J]=[J⊆X] on j-subsets. This counts all subsets of the intersection modulo two. The term j=r is the identity. The other terms cost at most Σ_{j<r} C(b,j) in rank, at most half of C(b,r) by successive ratios ≤1/3. Also C(b,r)≥C(a,r)/2, since at most two positions were removed with b≥4r. Thus one bank has at least C(a,r)/4 rank in every such block.

Define W(n,t)=Σ_{k≥n+t} C(2n,k). Expanding (x+2+x⁻¹)ⁿ shows it equals the sum over a≥t of C(n,a)2^(n−a) Σ_{j≤r} C(a,j). The inner sum is at most 3 C(a,r)/2. Consequently some bank has width ≥ W(n,t)/6. Majority itself has the stronger W(n,t)/3 bound for both banks since no fixed column-only positions are required when bounding a square with 2r≤a−t. For this last claim the remaining favored layer may be t+1, which majority also includes.

The cover bounds each majority bank above by 2 W(n,t−q+1). For fixed q this changes the binomial tail by at most a constant factor as n grows. Bounding the tail by a geometric series and applying Stirling's formula gives the order of the larger width for the best symmetric allocation,

    Θ_q((16/(3√3))ⁿ / √n) = Θ_q(d^1.62256… / √log d).

This is a statement about asymptotic order within the symmetric family. Constants can improve. In [the post-protocol sweep](results/perturbations.csv), put weights 0, z, 1−z, 1 on A counts below t−1, equal to t−1, equal to t and above t. The complementary bank has the same rule in its own ordering. This equals z times the t−1 tail plus (1−2z) times the t tail plus z times the t+1 tail. At modulus four, z=2 improves on strict majority.

## Boundary of the claim

All allocation lower bounds concern integer factors realizing the two chosen bank residues. They need not hold for real factors whose sum alone is constrained, for nonzero numerical error or for other decompositions of the target. The earlier [arithmetic tensor geometry inequality](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/blob/d0428410e146eaabc6dd124a58ade5364b7a722d/calibration/THEORY.md) has a different scope. The derivations here use elementary modular and multilinear algebra. They do not attribute a performance effect to ATG.
