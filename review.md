# Dependency audit and referee guide

13 December 2026

## What the release changes

The [December 12 release](https://github.com/openai/math/blob/main/history.md#december-12-2026) includes [Schanuel's conjecture, Theorem 1.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026/build/main.tex#L149-L155). The manuscript uses only its real restriction. The reference is pinned to commit 0a7d702ba75db81ba09de7600adeefcd637588c1. The conjecture and the idea of using it for exponential towers are older. See [Chow](https://arxiv.org/abs/math/9805045).

[Andrew Sutherland's independent check log](https://math.mit.edu/~drew/schanuel/) for this commit reported that the Schanuel challenge passed its checks. The snapshot marked 12 December at 22:01 UTC still listed one whole-closure replay as running. These are checks on the external Lean development. We did not independently replay it or audit the entire upstream proof. This paper is an informal mathematical argument with executable checks of the data in Sections 10 and 12–15 and the appendices.

### Remove the release input

1. The connected-component upper bound and the obstruction from binary sites survive unchanged. The latter counts a multiplicative box of inverse temperatures and tracks the field cost of all coefficients.
2. The factorization and differential proofs survive. They establish the ideal of identities along the one-parameter family of observations. Thus the results over the algebraic numbers hold at all but countably many common scales in the sense of Theorem 2.
3. The first loss occurs in Lemma 4. Lindemann–Weierstrass separates exponentials of algebraic numbers and implies rational linear independence of selected logarithms modulo real algebraics. It supplies no step here promoting those logarithms to algebraic independence over the field of algebraic exponentials. The proposed promotion uses S.
4. Every algebraic scale could be in the countable exceptional set. At a single binary site with field √2, taking inverse temperature 1/√2 gives log(1 + exp(−1)) + 1/(1+e). The arithmetic theorem implies algebraic independence of e and log(1+e) already in this case.
5. The release matters to the proof of the exact-value result. Historical impossibility cannot be inferred. The same implication could have been formulated conditionally before December, and another proof may exist.

## Findings for this author version

### Exact minima after deletion

Theorem 15 now covers N = binom(m+3,3) − h for 0 ≤ 3h ≤ m. To audit the proof, substitute 6N = L³ − L − 6h with L = m + 2 into the affine bound. The term −12h is essential. For r < L, the residual lower bound is r(3(t−1/2)²+5/4) + 2(t−1)²(t+2)+3 with t = L−r. Positivity and evenness imply the integer bound. Layer zero is a forest after deletion. Layer one keeps both horizontal paths, with at least two vertical edges joining them. Hence its positive excess drops by exactly h. There is no assertion that the permitted h range is optimal.

The finite control in check_deletions.py reuses the relaxed dynamic program and reconstructs the sample graphs directly. At m = 3 it distinguishes the certified cases N = 19, 20 from N = 18, where the relaxed path bound no longer certifies the same value of delta. This control does not determine the true minimum at 18.

Section 6 gives an example where a real temperature yields an additional polynomial equation. Numerical specialization at a prescribed algebraic scale still uses S. A human reviewer should check both the passage to the finite coefficient field in Lemma 4 and the simultaneous independence assertion in the proof of the rational map criterion.

### Rank, degrees and counting

- Sections 7–8 allow positive field and interaction values with independent square classes of the two squared interaction ratios, in the stated order. The extension covers the rank and first dependence. The later degree constants, arithmetic examples and interval computations use the fixed radical energy. The leading corner limit can vanish at the control P = 3, Q = 2. A proof using only the limiting determinant would miss this case.
- Theorem 15 compares the rank with a vertex boundary in three dimensions. Retain the parameters whose two edges both occur in components of positive excess. The loss of discarded parameters is at most twice the rank correction. The quantitative argument slices in four symmetric coordinates, including empty input slices that receive boundary points. A full simplex gives equality in the telescoping tail bound on its occupied slices. Two widely separated equal simplices incur a boundary factor tending to 2^(1/3).
- Section 8.2 sharpens the asymptotic minimum at every tetrahedral cardinality. Internal transitions of zero excess are merged in a relaxed sequence. The two exterior edges contribute four additional units. In the affine estimate, y > j implies y ≥ j+1 because the labels are integers. The relaxation to real excesses would fail already at sizes 5 and 5, where the relaxed excess (9−√21)/2 exceeds the true upper bound of 2. The dynamic program in simplex.py uses the integer product inequality directly and checks the formula through m = 30. The universal claim rests on the proof.
- Theorem 24 distinguishes the finite set of ideals coming from one block of excess at least five from the unbounded two-block families. For the (4,1) split the larger block can have more than one component. The strip argument in Section 13 avoids assuming that deleting a middle vertex of a two-cell rectangle leaves a cycle.
- Theorem 26 counts nonzero ideals, up to relabelling. The key identification requires the same normalized labelled blocks. The dimension argument first identifies their column spaces. A full sublattice from the larger block aligns the two characters up to torsion. In the smaller block a partition prime in a ratio of exchanged minors recovers the relative scale. The statement would fail for the zero ideal. No injectivity across different block shapes is required.
- The height count uses a denominator ideal in a possibly nonmaximal order. Its index divides the norm of every nonzero element in the ideal. This controls thin boxes and repetitions of a ratio among fraction pairs. A second derivation via coprime ideals and logarithmic units produced the same orders. Constants in a restricted interval can depend on that interval.
- Theorem 27 concerns a discarded line. The tied maximum must remain the unique maximal pair after rescaling. Set the tie to zero by subtracting a common constant from all vertex weights. Independent integer checks reconstruct four spanning trees and their minor lower bounds. The projected field becomes the full function field after adjoining the probabilities. The argument gives a lower bound for every nonconstant direction without expanding the implicit equation.

### Recovery and verification

- Theorem 28 asks for identification on an open set in 21 independent parameters. On the physical path with only the common scale unknown, a single conditional entropy suffices. A fixed local design allows different local branches. It does not assert global injectivity. The rational question uses one identity over the entire model. Allowing arbitrary coefficients chosen after seeing a single value would change that question.
- Lemma 30 applies constant rank on an open subset and continues the resulting vertex-matrix identities analytically. The exterior rank is 180 out of 190 after quotienting both translations. The remaining ten dimensions are accounted for by four corner pairs and two end triples. The disjoint ratio tests prevent one end plane from absorbing the kernel at all its critical scales. Loss of local identification follows from a sign change even without assuming that a decoder is differentiable.
- A zero of a single cofactor alone would give no fold certificate. The full rank, simple sign changes and second derivative contractions are separate tests. The 46 and 63 brackets were initially found numerically. The proof uses exact endpoints, interval bounds and a global count. At a fold some pairs of nearby inputs agree in the retained coordinates and differ in probabilities. This need not mean that the exact central value has two preimages nearby.
- The second compact calculation reconstructs the unscaled Jacobian from the two masses and their derivatives. It uses direct determinants, differently placed interpolation nodes including both endpoints, a different subdivision and precision, and a separate recurrence for the derivatives. It shares the Arb library, analytic approach and exact labels used elsewhere. Agreement does not check the library itself. The primary argument does not depend on the second calculation.
- The support obstruction in A at ratio 6/5 concerns rank for projections along two-row directions. No value of the continuity radius in Corollary 31 is claimed. In Appendix A the support of a vector is counted before removing block constants. The sharp rates in Proposition 35 concern fixed vectors and tangent perturbations. The constants can depend on the vector. One B triple is enough for the positive result.
- A negative control guards against inadequate sampling. In A the candidate 200(−e₀ + 51e₂) − e₁₃ had no apparent zero on a grid spaced by 0.01. The interval calculation rejected it. The checker verifies opposite signs at 0.515 and 0.517, then another change by 0.519. Corollary 34 uses 500 in place of 200. Its verification includes both endpoints and the intervening compact range.
- The conditioning proof requires the subleading directions of the exact derivative. A leading approximation alone can miss the second low-temperature branch in B. For the augmented determinants in Proposition 35 a separate enumeration with a matching recursion, ordered by deleted rows, agreed on all twelve individual minima and their multiplicities.

## Where an independent referee## Where an independent referee can test the result

The internal passes used AI agents with shared limitations. Separate reviews focused on factorization, use of the arithmetic premise, singular corner limits, graph counting, generic invertibility, formal lifting and code. A statement-only attempt recovered the inverse proof by considering the support of a common left-kernel vector. The manuscript uses that shorter argument. Further AI agreement is weak evidence compared with a new human review.

| Potential failure | Test and resolution |
|---|---|
| A graph or symmetric energy forces extra relations | The three-vertex path has six connected coordinates. Equal site fields can already identify two entropies. The explicit model uses globally distinct prime labels. Equation (1.1) assumes the pairwise law. |
| A factor splits in the larger lattice | Lemma 6 uses repeated power substitutions and primitivity. Lemma 7 uses two pure state radicals to distinguish scales and boundary conditions. |
| An injection is asserted after adding logarithms | Lemma 5 treats functions with a differential pole argument. Numerical values need Lemma 4 and S. |
| A single cycle suggests a dependence | Propagation on every simple cycle is nontrivial. Only excess beyond the vertex count produces a left kernel. |
| Limiting corner vectors become parallel | Lemma 11 handles two columns and a left column of height one separately. Check the first nonzero correction, including negative j and j = 0. |
| A rank-one coefficient can be lost when rows change | The corner expansion in Section 7 applies to the remaining stress space. Successive elimination makes the selected monomial coefficient triangular on an adapted basis. |
| Ten edges and excess two can occur in a nonrectangular shape | A 3 by 3 vertex array missing one corner has five edges each way. Section 8 requires four edges in one direction in both classification arguments. |
| Generic finiteness can leave several inverse branches | In Theorem 17 a common stress exists by dimension. Take corners in its support. Four shared algebraically independent ratios force the primed torus coordinates algebraic over the original ones. Column lines then follow by deleting a vertex, and cycle products leave a torsion ambiguity. Comparing individual odds kills this ambiguity on the lattice generated by the actual exponents. |
| Enlarging the exponent lattice can invalidate birationality | The two coprime determinants certify the lattice in Section 10. Coprimality of P and Q preserves it under relative scaling. Auxiliary lattices used only to compute a rank need no such conclusion. |
| Leading binomial multiplicity is overcounted | Lemma 20 uses all translates of the kernel of the full monomial map. The original rational inverse separates the lifted inputs. The lowest equation retains a root of at least that multiplicity. Normalizing the integer kernel too early loses this information. |
| A degree bound for a group need not hold for its individual variables | All 22 deleted-row indices occur with a nonzero signed minor among the four certificates for each family. |
| Relative scaling can merge components | The only rational positive elements of the multiplicative group are powers of 3/2. For the ratios greater than one in this group the two central layers are at least three steps apart. The samples at ratios 3/2 and 9/4 are regression cases. |

## Computational scope

The eight certificate rows are checked by two separate exact implementations. The first reduces to five rows and four columns. The second reads the LaTeX table and computes 22 full integer determinants per certificate per scale pair. It checks eight pairs, giving 1,408 deleted-row determinants, and tests both scale laws. The reproduction driver compares the two implementations entry by entry at the unscaled samples, allowing the common sign of each cofactor vector.

Appendix C includes 24 nonzero minor checks. These and the modular rank tests verify finite algebraic calculations. The proofs of the universal rank formula, the birational inverse and the asymptotics do not follow from these finite tests.

## Further review

Priority checks for a specialist are the arithmetic and differential steps in Lemmas 4–7, the exceptional limits in Lemma 11, the degree arguments of Theorem 17 and Lemma 20, and the change of exponent lattice in Theorem 26. An interval-analysis referee can audit the analytic remainder and both endpoint arguments in Appendix B separately. The shared assumptions of the numerical scripts remain part of the trust boundary.

Robin Gounder and Samuel Schmidt appear on the title page. AI assistance is acknowledged in Section 16. The internal reviews are computational and AI-assisted. They do not establish authorship approval, peer review or priority. The manuscript has not been submitted as part of this work.

## Literature boundary## Literature boundary

The search included graphical entropy regions, information diagrams and Markov random fields, algebraic relations among Shannon entropies, transcendence of entropy under Schanuel, Gibbs varieties, exponential-polynomial factorization and biased graphs.

- [Yeung and collaborators](https://arxiv.org/abs/1608.03697) and [Lang and collaborators](https://arxiv.org/abs/2407.02134) treat the information-theoretic graph constraints.
- [Pavlov, Sturmfels and Telen](https://arxiv.org/abs/2211.15490) study Gibbs manifolds and the algebraic closure of exponential matrix families.
- [Ax](https://annals.math.princeton.edu/1971/93-2/p03) gives differential transcendence background. [Labeyrie](https://www.numdam.org/item/AFST_1982_5_4_3-4_281_0/) treats Ritt factorization.
- [Zaslavsky](https://www.sciencedirect.com/science/article/pii/0095895691900055) treats the underlying weighted-graph matroid phenomenon.
- [Rado](https://doi.org/10.1093/qmath/os-13.1.83) supplies the independence background for the quota argument.
- [Sturmfels and Tevelev](https://arxiv.org/abs/0704.3471) give the tropical elimination background for degree and multiplicity.
- [Rose, Sturmfels and Telen](https://arxiv.org/abs/2306.13015) discuss tropical implicitization and Newton polytopes.

- [Favre and Wulcan](https://arxiv.org/abs/1011.2854) and [Lin](https://arxiv.org/abs/1010.6285) give context for the role of exterior powers in degree growth of monomial self-maps. Theorem 23 studies implicit equations with varying exponent lattices.

- [Barber, Erde, Keevash and Roberts](https://arxiv.org/abs/2007.14457) give a vertex stability theorem for general lattice generating sets. Section 8 supplies a direct estimate in the three-dimensional simplex case, including relative errors of order N^(−1/3).
- [Breiding, Gesmundo, Michałek and Vannieuwenhoven](https://arxiv.org/abs/2108.13208) treat identifiability and conditioning in algebraic compressed sensing. Here the probability vector is the target and the local design must work along the physical curve.
- [Widmer](https://arxiv.org/abs/1204.0927) studies counting points of bounded height in projective space. Section 13 derives the required estimates for the particular partial products of conjugates.
- [Johansson](https://arxiv.org/abs/1611.02831) describes Arb, the ball arithmetic used in the verification.

The search also covered inverse Ising reconstruction and Schanuel-based independence of entropies. The targeted search did not locate the same simultaneous entropy rank law, the 16-temperature classification, the particular rational recovery result, or the degree thresholds, including in conditional form. This limited search cannot establish priority. The most useful next step is expert review across information theory and transcendence theory.
