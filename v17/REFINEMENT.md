# How much does tuning the original filter buy?

[Original proof](SECTORS.md) · [Lower certificates](results/original_rule.csv) · [Two-error calculations](refine.py) · [Stronger remote parity proof](PARITY.md)

## A nearly sharp answer for a particular rule

Fix the V16 hidden residual. Use a fixed nonempty reader set $U$, retain only clean and visible one-error rows, expand by subsets on $\{A\}\cup U$, and pay separately for synchronized permutations of the original labels to restore the full target. This describes the calculation in the brief, allowing arbitrary active-position families and even successive covers. It excludes reusing an index between the expansion and the cover, new encodings recovering double rows, arbitrary changes of basis and other correction methods.

Over this class the best charge, in full widths per copy, is bracketed by
$$
 1.461279855866982\ \le\ \inf \text{charge}\ \le\ 1.461279855867042.
$$
**This is not a lower bound on the tensor's actual loss.** It explains why the stronger constructions change which rows survive.

For fixed $U$, let $a=W(\{A\}\cup U)/\Delta$ and $b=W(\{A,R_{-7},R_5\})/\Delta$. The other high letter has the same width. Denote the fractions of clean and visible single sectors by $c,t$. At power $n$, write $\mathcal I$ for the allowed active-position sets, and $\mathcal D$ for the union of all their subsets. The expansion pays for at least $L=|\mathcal D|$ entries. The fraction $p$ of sector strings reached before restoration is at most
$$
 \sum_{I\in\mathcal I}c^{n-|I|}t^{|I|}.
$$
The same bound holds for the fraction of eligible high-letter pairs because XOR is uniform. Other labels cannot change the sector. Permutations on either high letter cost at least $b$ per bit. The price charged for these operations is therefore at least $a\log_2 L+b\log_2(1/p)$.

* If $t=0$, only clean positions are usable. If $0<t\le c$ and $a\ge b$, use $p\le Lc^n$. Both yield $-b\log_2 c$ per copy.
* If $t\ge c$, replace $\mathcal I$ in the sum by $\mathcal D$. This set is closed under taking subsets. Its probability with independent inclusion probability $t/(c+t)\ge1/2$ is at most its uniform probability $L/2^n$, by coupling each coordinate with the same uniform draw. Thus $p\le(c+t)^n L/2^n$, giving at least $\min(a,b)-b\log_2(c+t)$ per copy.
* Otherwise choose a rational $0<z<1$. The [Hölder argument](LIMITS.md#a-lower-bound-on-the-charge-including-nonconstant-types) applied with ratio $a/b$ proves a lower charge per copy of
$$
 \min\{(b-a)\log_2(1-z)-b\log_2 c,\quad
        (b-a)\log_2 z-b\log_2 t\}.
$$

The implementation uses downward width enclosures in the positive charge before these bounds are applied. It checks all 255 nonempty reader sets. The best pair is $-7,-5$. At the rational active fraction $2132066320103/10^{13}$ its [type upper bound](SECTORS.md#limit-and-scope) differs from the certified lower bound by at most $6\cdot10^{-14}$. The empty set only retains the clean fraction.

## Two different errors can have one projected value

Keep $U=\{R_{-7},R_{-5}\}$ but coarsen each low byte to its two least significant bits. At either site use
$$
 f(h,u)=1+2((u\bmod4)\mathbin{\mathrm{xor}}(h\bmod2)).
$$
The product of these two site values is the new integer filter. Classify sectors as follows.

| Class | Sectors | Eligible seeds out of $2^{32}$ |
|---|---:|---:|
| Clean | 21,299 | All |
| Paired high change | 9,176 | All |
| Single low change at $U$ | 6,882 | 3,233,857,729 |
| Double low change at $U$ | 10,650 | 802,098,612 |

The remaining sectors are discarded. For a single change its XOR offset must be nonzero modulo four. For a double, both distinct offsets must have the same nonzero residue modulo four. Then the two wrong columns have **the same altered factor** on the one changed site and differ from the target there. The integer binomial from [the shorter proof](SECTORS.md#shorter-integer-proof) kills both simultaneously. The valuation of the difference is at most two. The proof continues to allow arbitrary dense integral lifts.

Use the two translation lists of [the parity proof](PARITY.md#1-two-covers-and-one-remote-test), now with four high-sector classes and the seed eligibility in the table. There are still only three seed requirements, since both the clean and paired classes accept all seeds. Replace $p_H$ by the four-class multinomial mass and use $\eta=1$. A subset selector on $\{A\}\cup U$ serves all three active classes.

For counts $(3384,817,503,296)$, the activation, high-shift and seed-shift bit ceilings are $(4534,3335,940)$. The bound is **1.4255818**. Using all 96,784 bits in the second union bound gives **1.4271562**. The [finite table](results/two_error.csv) includes powers from 400 to 10,000.

For a rational frequency vector $q$ and the four unnormalized sector probabilities $p$, the limiting charge is
$$
 a h(1-q_C)+b\sum_j q_j\log_2(q_j/p_j)
 +g\left(q_I\log_2(1/u_1)+q_{D2}\log_2(1/u_2)\right),
$$
where $g$ is the seed support ratio and $u_1,u_2$ the displayed seed fractions. Among the [eight tested choices of residue size and schedule](results/residue_schedules.csv), four residues give the smallest verified upper bound, **1.416816431481467**. An independent checker computes exact seed counts, including the incomplete last cycle. The [remote parity construction](PARITY.md) improves further by moving the projection entirely to the four remote sites and excluding the paired high changes.
