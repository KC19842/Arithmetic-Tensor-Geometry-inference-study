# Exact widths for the fixed threshold split

This calculation concerns **one specified score matrix per bank** and integer factors modulo 2^q for 1 ≤ q ≤ 7. It does not optimize over other splits, real factorizations with cancellation between banks, or approximations. No tensor geometry theorem enters this part. The calculation concerns mathematical channel counts only. It does not predict the cost of producing the features or executing a query.

Run `python -B fixed_ranks.py` with Python and NumPy in this folder. Keep assertions enabled. The program checks the direct sum identities it uses and compares the result against an independent expression on small matrices. No GPU or network access is required.

## 1. Reduce one bank to active coordinates

Write P = A+B on one bit, with

    P[i,j,k,l] = [i=k][j=l]
    A[i,j,k,l] = (j−i)(l−k)
    B[i,j,k,l] = [i=l][j=k].

The n-bit target expands as the tensor product of n copies of P. Assign a term to the first bank if it has at least t copies of A. All other terms have at least n−t+1 copies of B and are assigned to the second bank. With odd n and t=(n+1)/2 the two thresholds coincide.

In the first flattening ij | kl, P is the identity and A is eeᵀ with e = (0,1,−1,0)ᵀ. In the second flattening il | kj, P is again the identity and B is eeᵀ with e = (1,0,0,1)ᵀ. In either case the favored term D is eeᵀ, the other is I−D, and the threshold bank is the sum of coefficients in degrees ≥t of the tensor product of I−D+xD over all bits.

Two local coordinates are inactive, each contributing scalar 1 in I−D+xD. Group by the positions of the m active bits and by the chosen inactive labels. This gives C(n,m) 2^(n−m) copies of the same active block. Blocks with m<t vanish. Here C denotes a binomial coefficient.

On the two active coordinates choose a standard unit f such that eᵀf=1. In the unimodular basis [f,e], the similarity transform of I−D+xD is

    [  1     0   ]
    [ x−1   2x−1 ].

Use subsets of the m positions to indicate where the second basis vector e occurs. A column subset C contributes to a row subset R only when C⊆R. For c=|C| and r=|R|, that contribution is the sum of the coefficients of degree ≥t in

    (x−1)^(r−c) (2x−1)^c.

Call this scalar γ(t,r,c). Consequently the block from layer c to layer r is γ(t,r,c) times the inclusion matrix, with columns indexed by c-subsets and rows by r-subsets. Only the inclusion matrices need to be decomposed. The scalar can be supplied afterward.

## 2. Simultaneous direct sums at each layer

[boolean.py](boolean.py) works over the ring of residues modulo 128. A block contains a space at each grade and an array of maps M(i,j) **from** grade i **to** grade j. The full subset representation uses inclusion for i<j, reverse inclusion for i>j and identity for i=j. Reverse maps aid the search. We do not require reverse maps to remain transposes after changing coordinates.

Start with one coordinate at grade zero. Appending a bit splits each new grade i into the old grades i and i−1 according as the subset omits or contains the new bit. With out-of-range spaces taken as zero, the new map has diagonal blocks M(i,j), M(i−1,j−1). For i<j its lower-left block is M(i,j−1), while for i>j its upper-right block is M(i−1,j). Every other off-diagonal block is zero. This follows by testing whether inclusion allows the new bit to change. The operation respects direct sums and commutes with shifting grade indices by a constant.

Use this operation on an already small block T. The function `hom` searches for families of rectangular matrices Uᵢ satisfying T(i,j) Uᵢ = Uⱼ P(i,j), with P a previously constructed smaller block padded with zero grades. It also searches in the opposite direction. The search uses linear equations and invertible minors modulo two. It can miss valid solutions and has no bearing on the proof of a split. Only explicit identities justify a reduction.

For each accepted split, `split` checks at every grade that the matrices

    [ Uᵢ  Lᵢ ]     and     [ Vᵢ ]
                           [ Rᵢ ]

are two-sided inverses modulo 128. It also checks for **every** grade pair, including the auxiliary reverse maps,

    T(i,j) = Uⱼ P(i,j) Vᵢ + Lⱼ C(i,j) Rᵢ,

where C(i,j) = Rⱼ T(i,j) Lᵢ is the smaller complement. These identities certify an exact direct sum independently of how the candidate maps were found. Reducing the same identities modulo 2^q gives valid splits for all smaller q. Failing to find any further splits leaves a larger block, with no approximation.

Let T₀ be the starting block and Tₙ the complement after appending one bit to Tₙ₋₁ and extracting smaller blocks. The list `products[j]` counts the summands Tₖ of Tⱼ after appending a bit. Each is padded by (j+1−k)/2 grades on each side. To decompose all m-bit subsets, replace each copy of Tⱼ in the preceding decomposition by this list with multiplicities. Shifts add, leaving offset (m−k)/2 for Tₖ. The implementation checks every layer dimension against C(m,i). The largest final summand through m=21 has just 64 coordinates across all grades.

[fixed_ranks.py](fixed_ranks.py) scales each inclusion map by γ at the **original** grades, accounting for these offsets. The simultaneous direct sums therefore apply exactly to the threshold bank. All numerical matrix operations are integer operations. Entries in the modular maps are bounded by 127. At the tested sizes the intermediate products fit signed 64-bit integers. Large multiplicities and scalar coefficient sums use Python integers.

## 3. Minimum width of any fixed modular matrix

Let R be the integers modulo 2^q. The minimum number of rank-one outer products over R that sum to a fixed matrix is the number of nonzero diagonal pivots obtained by the following reduction.

Select a nonzero entry of smallest 2-adic valuation in the current matrix. Swap it into the first position and multiply its row by an odd unit to make it 2^v. Each remaining entry in its column is divisible by 2^v. Subtract the appropriate integer multiple of the first row to clear each entry. Likewise clear the first row by column operations. These operations are invertible over R. The code computes only the remaining lower block after each pivot. No even element is inverted.

The diagonal form immediately supplies one outer product per nonzero pivot. For a matching lower bound, let M be the image of the fixed matrix. Each nonzero diagonal ideal 2^v R contributes exactly two elements killed by doubling. Thus k nonzero pivots give |M[2]|=2^k, where M[2] is the subgroup killed by doubling. If the matrix factors through r channels as BC, then M lies in N = image(B). Hence

    2^k = |M[2]| ≤ |N[2]| = |N/2N| ≤ 2^r.

The equality counts the kernel and cokernel of doubling on a finite group. The last inequality follows because the r columns of B generate N, so their residue classes span N/2N over the two-element field. This proves minimality and additivity across direct sums. A pivot of valuation v survives reduction precisely when v<q. One run modulo 128 thus gives exact counts for all q in 1 through 7.

Choosing integer representatives of the individual modular factors gives an ordinary integer score table that differs from the target by entrywise multiples of 2^q. If the raw target uses a common odd scalar such as −127, that scalar is a unit and does not change any of these widths.

## 4. Independent small-block comparison

For the same active coordinates, take the congruence transform with basis [e,f] instead of the preceding similarity transform. D becomes diag(1,0) and I−D becomes the matrix with rows (0,−1) and (−1,2). If S,T mark positions of f, only the term with favored slots outside S∪T contributes. The resulting entry is

    (−1)^(|S|+|T|) 2^|S∩T| [ |S∪T| ≤ m−t ].

Remove signs by multiplying rows and columns by ±1. Omit the zero rows and columns with more than m−t positions. This gives the independent matrix built by `direct_congruence`. The test covers every 1≤t≤m≤21 where the remaining dimension is at most 512, for a total of 87 checks. The two constructions must agree on the complete pivot valuation histogram modulo 128. They share the final pivot routine.

For the n=21 majority split the resulting per-bank minima at q=1 through 7 are 2,495,375,828, 4,382,632,974, 10,997,887,436, 15,609,416,777, 22,218,276,687, 25,121,935,819 and 26,500,051,729. These are exact for the prescribed bank residues. They give feasible upper bounds for the larger problem in which only the sum of the banks is prescribed.
