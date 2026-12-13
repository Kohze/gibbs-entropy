# Polynomial relations among marginal entropies of finite Gibbs fields

Robin Gounder and Samuel Schmidt · 13 December 2026 · Research preprint

Robin Gounder is affiliated with Vaionex Corporation. Samuel Schmidt is affiliated with Vaionex Corporation and Cornell University. Correspondence goes to robin@vaionex.com.

[Manuscript](output/pdf/gibbs_entropy.pdf) · [LaTeX source](gibbs_entropy.tex) · [Review and dependency audit](review.md) · [Exact samples](observations.csv)

## Question

Take the configurations 00, 10, 01 and 11 with energies 0, √2, √3 and √2 + √3 + √5. At inverse temperature t use probabilities proportional to exp(−tE). Record the Shannon entropies of spin 1, spin 2 and the pair in natural logarithm units. Multiply a finite sample of positive real inverse temperatures by a common scale s.

Which polynomial equations with algebraic coefficients hold for every s > 0? Functional rank means the transcendence degree of the resulting functions over the algebraic numbers. Numerical rank refers to the values at one scale. Every functional equation holds at each scale. Excluding additional numerical relations at a prescribed algebraic scale for algebraic samples requires the real Schanuel hypothesis S in this manuscript.

## Reading the results

| Result | Location |
|---|---|
| An explicit model for an arbitrary graph, including the worst-case multi-temperature rank under S | Theorems 1 and 2, Sections 1–6 |
| Rank for every finite sample, including the biquadratic family in Section 7 | Theorem 12 |
| The first functional relation occurs at 16 inverse temperatures. There are exactly two arrangements up to common scaling | Theorem 13 |
| For N temperatures the minimum functional rank is 2N + (9/2)^(1/3) N^(2/3) + O(N^(1/3)). Multiplicative simplices minimize rank at every tetrahedral size, with a deletion rule for nearby smaller sizes. Every minimizer is within O(N^(5/6)) points of a scaled simplex | Theorem 15 |
| Each extremal arrangement has one irreducible generating equation. It uses exactly 38 of the 48 observed coordinates | Proposition 16 |
| On the specified families, 22 conditional entropies determine the Gibbs probabilities by rational functions outside finitely many common scales. Under S this holds at every algebraic scale for algebraic samples | Theorem 17 and Corollary 18 |
| Minimum total degrees at least 164,670 for A and 114,254 for B. Growth bounds for each individual conditional coordinate | Theorem 19 |
| 22 is the first sample size admitting unbounded minimum degree, even as the samples converge to distinct limiting temperatures | Theorem 21 |
| A field membership test with exactly four exceptions, and degree orders in terms of conjugates and a lattice index | Theorems 22 and 23 |
| All possible sources of unbounded degree at 22 parameters, with rational recovery for both cost splits | Theorem 24 |
| At fixed sample size and degree, the loci of extra identities are finite unions of linear subspaces in the parameter domain | Proposition 25 |
| Number of distinct nonzero ideals up to relabelling at 22 temperatures with minimum degree at most X is of order X⁴. The two excess splits have different growth rates | Theorem 26 |
| Degree of projection in each direction and the obstruction to rational recovery | Theorem 27 |
| Sharp measurement counts, critical scales, stability under small rational changes of ratio | Theorems 28–29, Lemma 30 and Corollary 31 |
| Global inversion on the scalar Gibbs curve, endpoint conditioning and sharp support for fixed projections | Appendix A, results 32–35 |
| Certified root counts, folds and support exclusions | Appendix B |
| Independent checks on rectangles | Appendix C |

The high-degree equations have not been expanded. The rational inverse is an existence result. Appendix A concerns local sensitivity to perturbations in the parametrized model. It gives no reconstruction algorithm for arbitrary noisy observations.

At N = (m+1)(m+2)(m+3)/6 - h with 0 ≤ h ≤ floor(m/3), set Δ = (m+2)(m+3)/2 − 2. The exact minimum functional rank is 2N + Δ + min(4,N−Δ). For example, 20 temperatures can give rank 57, and no set of 20 distinct temperatures gives smaller functional rank. The proof uses integer layer sizes and transition excesses. The supplemental check in simplex.py independently tests the bound through m = 30.

For the counting theorem, two fixed, labelled, normalized blocks with a nonzero ideal determine their relative scale from that ideal. Globally, the excess split (4,1) contributes order X⁴ and the split (3,2) contributes order X² log X. In any fixed positive interval bounded away from zero and infinity, these become X³ and X². The same counts apply to samples of these types modulo scaling and relabelling. The total sample count can be infinite even at bounded degree because extra observations may be free.

## Scaling the two rectangles

For family A take a 2 by 2 square and a 1 by 3 strip. For B take a 3 by 1 strip and a 2 by 2 square. See the definitions of Tₘ,ₙ in Section 7 and of the two scaled families in Section 9 for the exact inverse temperatures. Multiply the first set by Q and the second by P, with P ≥ Q ≥ 1 and gcd(P,Q) = 1. Dividing the entire set by Q gives the same functional ideal after relabeling.

| (P,Q) | Parameters | Functional rank | A degree lower bound | B degree lower bound |
|---|---:|---:|---:|---:|
| (1,1) | 16 | 47 | 164,670 | 114,254 |
| (2,1) | 22 | 65 | 545,868 | 676,256 |
| (3,2) | 22 | 65 | 5,251,248 | 5,099,724 |
| (11,10) | 22 | 65 | 1,930,460,400 | 1,448,793,500 |

In A the bound is 108264 Q²P² + 56406 Q³P. In B it is 59444 Q²P² + 54810 QP³. Section 10 gives upper bounds of the same orders up to constants. Along P = 2Q + 1 the relative scale tends to 2, and the degree grows on the order of Q⁴.

For a general positive ratio λ the two-rectangle sample has a relation precisely when λ belongs to Q(√10,√15), except for the four values uⁱvʲ/w where i is 0 or 1 and j is −1 or 0. At these exceptions the sample has only 15 distinct temperatures. A shared companion layer can also change the rank. Theorem 24 classifies the final graph after leaf removal.

## Reading the inverse results

Along the physical curve only the common scale changes. One specified conditional entropy is strictly decreasing. In the full rational model the 17 vertex values and four logarithmic torus coordinates can vary independently. At unit ratio, omitting any fixed one of the 22 selected outputs creates ambiguity on every neighborhood of certain physical inputs in that larger space. The full differential still has rank 21 there.

| Allowed measurements | Local at a chosen input | One fixed design, local at every physical input | Rational identities |
|---|---:|---:|---:|
| Individual conditional entries | 19 | 22 | 22 |
| Linear combinations | 17 | 19 | 20 |

The three questions use the same 22 central conditional entries. The fixed design allows the local inverse branch to vary. The rational identities concern functions on a common scale interval. No numerical lower bound with arbitrary single-point constants is intended. The local results continue for sufficiently small rational perturbations as in Corollary 31, without a numerical radius.

In **brackets.txt** each line contains the family, a decimal center and zero-based row indices. Each center defines a closed interval of radius 10⁻⁴⁴. Rows run lower rectangle first, then upper. Within each rectangle take horizontal edges first, vertical edges second, and order starts lexicographically by (i,j). A listed index means that the determinant after that deletion has opposite signs at the interval ends. The certified counts prove there is exactly one critical scale per interval and none outside these intervals. Some deletions share the same scale.

| Family | Distinct scales | Simple zeros across all 22 cofactors | Smallest support for rank 21 everywhere | Preserving the order of conditioning | Uniform positive angle |
|---|---:|---:|---:|---:|---:|
| A | 46 | 69 | 2 | 3 | 3 |
| B | 63 | 91 | 3 | 3 | 4 |

The last three columns count nonzero coefficients in one discarded direction before removing the two block constants. They are separate from the number of measurements. The full Jacobian has rank 21 at every positive scale for both samples at unit ratio. A fold occurs for every listed deletion at its indicated scale. Under S these scales are transcendental.

## Reading the data

In **observations.csv** the four columns beginning with “at” are rational coefficients c₀, c₆, c₁₀ and c₁₅. The exact inverse temperature is

    t = (c₀ + c₆√6 + c₁₀√10 + c₁₅√15) / √2.

Import the fractions as text. Each group A or B contains 16 distinct t values at common scale 1. The last three fields are 0 or 1. A 1 marks a marginal coordinate that appears in the defining polynomial for that group. A horizontal row represents H(1|2) = H(1,2) − H(2), so it marks the second singleton. A vertical row marks the first. All joint entropies appear. The 32 rows give exact model inputs and support, without rounded estimates of transcendental quantities.

## Reproduction

The reference environment used Python 3.11.5 with python-flint 0.9.0. Use an environment with assertions enabled. From the extracted directory run

```sh
python -m pip install -r requirements.txt
python -B reproduce.py
python -B check_deletions.py
python -B build.py
```

The reproduction driver compares the recorded outputs, including all 176 cofactor entries up to an overall sign per certificate. It requires no TeX installation. For a second compact-interval proof using a different grid, a different expression for the Jacobian and direct 21 by 21 determinants, use `python -B reproduce.py --deep` in place of the ordinary run. This takes several additional minutes. Run the build separately with XeLaTeX. The interval library is used for the numerical certificates only.

| Programs | Expected output and scope |
|---|---|
| certify.py and verify.py | certificate.txt and verification.txt. The second program reconstructs the rectangle matrices via covariance in a different basis. It checks all 24 minors by fraction-free elimination and the 12 residues in the appendix. |
| degree.py | degree.txt. Exact rational arithmetic, minimum weights, strict inequalities and signed minors of a five-row matrix. The two lattice witnesses per rectangle have determinants of absolute value 243 and 80. |
| check_degree.py | degree_check.txt. Reads the eight certificate rows from the TeX source. Uses another basis, a negative-cycle test for difference inequalities and fraction-free full determinants for all 22 possible deletions at eight scale pairs. |
| check_deletions.py | check_deletions.txt. Lower bounds from the relaxed path program and explicit graph excesses for 176 sizes through m = 30. All axis deletion subsets are checked through m = 10, with selected subsets thereafter. |
| simplex.py | simplex.txt. A dynamic program checks the first 31 simplex sizes using the layer inequality, independently of the affine estimate in Section 8.2. |
| samples.py | sample_checks.txt. Checks modular ranks of rectangles, both overlap samples and seven separated scale pairs per family. Tests active conditional-row deletions individually. With --csv it prints observations.csv. |
| exterior.py and check_exterior.py | exterior.txt and check_exterior.txt. Two checks of the exterior powers in Section 12. |
| overlaps.py | overlaps.txt. Both families at all 146 relative shifts per family where gap labels meet. |
| grids.py and placements.py | grids.txt and placements.txt. Core enumeration, every deletion for 25 component shapes and 5,904 placements with 22 distinct temperatures and a shared gap label. |
| hot.py and cold.py | hot.txt and cold.txt. Exact high-temperature ranks and low-temperature determinant cost comparisons for Appendix A. |
| critical_figure.py | Recreates the embedded LaTeX plot of all certified brackets. Its rounded positions do not enter the proof. |
| crossings.py | crossings.txt. Uses brackets.txt and integer interval arithmetic to verify rank throughout each bracket and determinant signs at the endpoints. The driver also checks the count table against the TeX source. |
| directions.py and check_directions.py | directions.txt and check_directions.txt. Verify 40 integer witnesses in directions.csv for the four spanning trees of Theorem 27. |
| kernel_planes.py | kernel_planes.txt. Exterior rank witnesses and disjoint ratio tests for the two strip ends. |
| hot_tail.py and cold_tail.py | hot_tail.txt and cold_tail.txt. Endpoint enclosures for all 44 minors and all five fixed directions in mixes.py. |
| regularity.py | regularity.txt. Arb enclosures on 132 cells per family with rigorous function and derivative residuals. |
| folds.py | folds.txt. Second derivative tests at all 160 individual cofactor zeros. |
| check_mixes.py | check_mixes.txt. Common zeros, triangle and tetrahedron exclusions, changed-ratio and failed-direction controls. |
| projection_costs.py | projection_costs.txt. Independent cost minima for the augmented determinants in Proposition 35, using the exact labels and comparisons from cold.py. |
| audit_compact.py | audit_compact.txt. Optional second implementation at 1,152 bits on 165 cells per family. Shares Arb and the exact labels from cold.py. |
| build.py | Runs three XeLaTeX passes and checks final warnings. The PDF goes in output/pdf. The reference build used MiKTeX with Times New Roman, fontspec, newtxmath, geometry, amsmath, amsthm, booktabs, microtype, xcolor and hyperref. |

SHA256SUMS.txt lists every delivered file except the manifest itself. Build metadata may change the PDF bytes. The local tmp folder is excluded from distribution.

The manuscript names Robin Gounder and Samuel Schmidt and discloses AI assistance at the end of Section 16. The verification programs check finite claims. The mathematical arguments still need independent expert review. No external submission is part of this package.
