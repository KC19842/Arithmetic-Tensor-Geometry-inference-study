# A determinant test when the widths sum to d

Assume the [fixed-point contract](THEORY.md) and d ≥ 2. When m+v=d and m≠v, exact recovery is impossible even if the raw bank factors are arbitrary real matrices. Moreover every feasible table in this regime satisfies

    4^b ε² d² ≥ d−1.

This is an ordinary polynomial argument. It adds a test at unequal boundary widths. At d=8, m=5, v=3, b=0 and ε=1/8, the original rank cap is one and the new test excludes the design because 1<7. The original panels have only equal widths at m+v=d, so the new test contributes no exclusions on those panels.

## Proof

Write X_ik for the d×d slice with row j and column l. Assume there are two labels 0,1 such that L vanishes on all four corresponding slices. Each X_ik for these labels is integral and reduces modulo two to [i=k]I. Contract i by (1,s) and k by (1,t) to get the polynomial matrix

    H(s,t) = X_00 + s X_10 + t X_01 + st X_11.

Its determinant F has odd constant term and reduces to (1+st)^d. The two-bank model gives

    H(s,t) = [A(s) D(t)] [B(t) C(s)]ᵀ

with m columns in A,B and v in C,D. Both concatenations are square. Normalize the determinants of these two matrices to constant term one, obtaining f and g. Then fg=F/F(0,0) and their bidegrees are bounded by (m,v) and (v,m).

Here is why reduction of these factors is legitimate even with arbitrary real weights. Substitute s=z, t=z^(d+1), keeping distinct all coefficients of bidegree at most (d,d). Reverse each univariate polynomial by multiplying its evaluation at 1/z by z to its degree. The reversals of f,g are monic factors of a monic polynomial over R=ℤ localized at the odd integers. All their roots are integral over R. Adjoining these finitely many roots gives a finite R-module S (reduce powers by the monic relations) containing every original coefficient of f,g. Since 1/2 is not integral over R, 2S is proper. Reduce S modulo a maximal ideal containing 2S to a characteristic-two field.

In that field, the reduced f,g have product (1+st)^d. The polynomial 1+st is irreducible since it has degree one in s and its two coefficients are relatively prime in the polynomial ring in t. Each factor is therefore a power of 1+st and has equal degree in the two variables. Both exponents are at most min(m,v). Their sum d cannot exceed 2 min(m,v), forcing m=v.

For unequal widths each pair of labels must therefore encounter a nonzero residual. Let h count labels with an error in their diagonal slice. Among the other d−h labels each pair needs an off-diagonal error, giving at least h+choose(d−h,2) ≥ d−1 distinct errors in total. Every nonzero residual has magnitude at least 2^(−b). Squaring and summing proves the bound.

No equal-width exclusion follows. For example d=2, m=v=1 is feasible already over the integers by the identity δik δjl = δij δkl − Eil Ejk where E is the 2×2 alternating matrix with E01=1 and E10=−1.
