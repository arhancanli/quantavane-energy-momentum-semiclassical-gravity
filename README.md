# Energy and momentum of isolated systems in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 3.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In general relativity an isolated system has a total energy E and a total momentum P. If its matter obeys the dominant energy condition, then E ≥ |P| (in units in which the speed of light is 1), and E = |P| only in flat space. In words: as a whole, no system moves at the speed of light or faster, and nobody who moves past it finds a negative total energy. This is part of the positive energy theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. Quantum fields do not obey the condition. Two other papers ([moving systems](https://github.com/arhancanli/quantavane-positive-mass-moving-systems), [systems of any size](https://github.com/arhancanli/quantavane-positive-mass-any-size)) treat the energy of systems that contain quantum fields. This one treats energy and momentum together.

## The main result
Write X = G(E + |P|), a length. Under the assumptions below

  **E − |P| ≥ (c/G) X²/R\* > 0.**

R\* is a radius outside of which one sees the gravitational field of the total energy, of the size X/r, and nothing else of the same order. So the own gravity of a system keeps it below the speed of light, by an amount that has a lower bound. For a ball of light this order of magnitude is right.

**New in version 3.0:** the proof uses auxiliary fields that Witten introduced (spinor fields that solve a certain equation). For strong gravity in a system that is much larger than its finest structure their existence was assumed in versions 1.0 and 2.0. It is now proved, if the first derivatives of the metric are bounded as in the cases 2 and 4 below.

## What is assumed
ℓ_P is the Planck length, and L is the smallest length on which the metric varies. Θ = 1 + |log μL| + |c₃| + |c₄| contains the logarithm and the two free renormalisation constants, and n is the number of quantum fields.

- **The solution and one good chart exist.** This is a real assumption: apart from examples, no solutions are constructed. In the chart the metric is comparable to the flat metric, and each derivative costs at most a factor 1/L near the system and 1/r far away. Space is ℝ³, without inner boundary and without a singularity in the region. Gravity may be strong. No symmetry is assumed.
- **A region of space-time.** The system is used only for a time of the order in which light crosses the length L near the system, and for a time of order r at distance r.
- **Matter:** n free, massless, minimally coupled scalar fields in any Hadamard states, and any classical matter that obeys the dominant energy condition, or none. The cosmological constant is zero.
- **The far field.** Outside of R\* the field has the size that belongs to the total energy. There is no radiation out there: waves that have been sent out belong to the system, and R\* has to enclose them.
- **Fine structure.** L has to be large compared with the Planck length, in a sense that depends on the ripples inside (see the cases below).

## The constants are not known
The constants C and c are shown to exist. They are **not computed**, and this limits what can be said about real systems.

- If all unknown constants are set to 1 and L is the size of an atomic nucleon, then the numbers of a proton, of a ball of water and of the Sun satisfy at least one of the two conditions of the main theorem. This compares orders of magnitude. **It does not show that a real proton, a real ball of water or the real Sun satisfies them.**
- For strong gravity the constants contain the exponential of a multiple of a number Λ_D that measures the first derivatives of the metric. For two simple models of a neutron star Λ_D is 18 and 35. With all constants set to 1 there would be a margin of 37 powers of ten; one factor exp(5 Λ_D) is larger than this. **So it is not known whether a real neutron star satisfies the conditions.**
- The constants also become worse for a body whose field is strongly contracted by fast motion.

## The cases
1. **One scale, weak or strong gravity.** L ≥ C (nΘ)^½ ℓ_P is enough.
2. **A body of any size R_b, weak or strong gravity.** The first derivatives of the metric have the size that belongs to the body as a whole; the density may still vary strongly on the length L. It is enough that L ≥ C (nΘ)^¼ (ℓ_P R_b)^½, or that L ≥ C (nΘ R_b/X)^½ ℓ_P, which is the same as E + |P| ≥ C n Θ ħ R_b/L². For strong gravity R_b/X is of order one.
3. **Gravitational waves or clumps as the main content,** fields of relative strength ε ≤ 1, any size: L ≥ C (nΘ)^½ ℓ_P/ε². For one scale a second theorem needs only L ≥ C (nΘ/ε)^½ ℓ_P and no condition on the far field.
4. **Strong gravity, any size and any shape:** L ≥ C (nΘ)^½ ℓ_P, if the first derivatives of the metric are at most of the order 1/R_b and the integral of their square is at most of the order R_b.
5. **Without quantum fields** the inequality holds for initial data that obey the dominant energy condition. It is a quantitative version of the theorem that E = |P| is possible only for flat space.

**Where it fails.** Conditions of this kind are needed. For certain values of the renormalisation constants there are solutions with L of the order (nΘ)^½ ℓ_P, or with larger L and ripples, that have 0 < E < |P|. That E ≥ |P| fails there was known from the paper on systems of any size, with negative E.

The bounds with an error remain in the paper: E ≥ |P| − C n Θ ħ/L for one scale, its versions for two scales, and now E ≥ |P| − C (nΘ)^½ (ℓ_P/L) R/G for strong gravity and any size R, if the first derivatives of the metric are bounded as in case 4. They need no condition on the far field.

## How the proof works
Witten's identity writes E − |P| as an integral of squares plus the energy of the matter along a light-like vector field that belongs to a spinor. The quantum part can be slightly negative. Something has to pay for it, and this is the gradient energy of the spinor.

*The gradient energy is not zero.* If it were zero, the field would solve a Laplace equation in the planes orthogonal to P. In two dimensions the potential of a source is a logarithm, and it does not fall off like 1/r. So with a field that falls off like 1/r the gradient energy is at least a constant times (G(E + |P|))²/R\*. This uses only the field far outside, whatever is inside.

*The spinor exists (new).* If it did not, there would be a spinor field that solves the homogeneous equation and vanishes at infinity. Its gradient energy is at least of the order of the size R of the system. The negative energy of the quantum fields would have to balance this. At single points it could be large enough. But what counts is an integral over all of space with a smooth weight, and conservation of energy and momentum turns the weight into its gradient: a constant weight costs nothing. The error is of the order ħR/L² and not ħR³/L⁴. Compared with R/G this is (ℓ_P/L)², whatever the size R is.

## What was known
- **Classical theorems:** Richard Schoen and Shing-Tung Yau, Edward Witten, James Nester. That Witten's equation has a solution under the energy condition was proved by **Thomas Parker** and **Clifford Taubes** (Commun. Math. Phys. 84 (1982) 223) and by **Oscar Reula** (J. Math. Phys. 23 (1982) 810). Without an energy condition the equation can have non-zero solutions that vanish at infinity. This follows from metrics on the three-sphere found by **Nigel Hitchin** (Adv. Math. 14 (1974) 1).
- **No light-like total momentum:** **Robert Beig** and **Piotr Chruściel** ([gr-qc/9510015](https://arxiv.org/abs/gr-qc/9510015)). Their Theorem 3.4 contains the mechanism of the first step above, for classical data. **Abhay Ashtekar** and **Gary Horowitz** (Phys. Lett. A 89 (1982) 181) and **P. F. Yip** (Commun. Math. Phys. 108 (1987) 653) had excluded a light-like total momentum before, under stronger conditions. Chruściel and **Daniel Maerten** ([gr-qc/0512042](https://arxiv.org/abs/gr-qc/0512042)), **Lan-Hsuan Huang** and **Dan Lee** ([2302.06040](https://arxiv.org/abs/2302.06040)), **Sven Hirsch** and **Yiyue Zhang** ([2403.15984](https://arxiv.org/abs/2403.15984)) on the case E = |P|.
- **Positive energy with averaged conditions:** **Eduardo Hafemann**, **Eleni-Alexandra Kontou** and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)). They prove E ≥ |P| under averaged energy conditions and apply this to a quantum field. The scheme by which the spinor field is obtained for strong gravity (index zero, and an averaged inequality that excludes solutions of the homogeneous equation) is theirs. The inequality used here is a different one. Neither result contains the other.
- **Quantum inequalities:** **Lawrence Ford** and **Thomas Roman** ([gr-qc/9410043](https://arxiv.org/abs/gr-qc/9410043)), **Christopher Fewster** ([gr-qc/9910060](https://arxiv.org/abs/gr-qc/9910060)), Fewster and Roman ([gr-qc/0209036](https://arxiv.org/abs/gr-qc/0209036)) for light-like directions.

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- No existence of solutions or of good coordinates for real systems, and no value for the constants.
- Nothing about systems that are very large and very light at once, about very weak gravitational waves, about a galaxy that contains neutron stars, or about systems with radiation outside of every reasonable R\*.
- No example with negative energy density inside, strong gravity and a size much larger than L. The example in the paper for strong gravity and large size shows only that the assumptions can be satisfied.
- No theorem for massive scalar fields, Dirac or Maxwell fields or non-minimal coupling. A remark in the paper says what would change. For Dirac fields the result does not carry over word for word.
- Nothing about black holes that exist for a long time, the region near a singularity, or stability.

## Changes since version 2.0
- The existence of Witten's spinor fields, with bounds that do not depend on the size of the system, is proved for strong gravity (Theorem 7(c), Sections 9.3 to 9.5, Appendix A). Version 2.0 assumed it.
- Theorem 1(b) no longer asks that the two spinor fields are linearly independent at every point. Its condition is the same if the quantity 𝒢 is at most of the order X, and it asks for more otherwise. The old form is kept as a variant.
- Corollary 2(b) and (c) hold for all field strengths ε ≤ 1 and not only for weak fields, 2(d) and 8(c) assume nothing about spinors; instead they ask for bounds of the first derivatives of the metric also inside.
- The statements about protons, a ball of water, the Sun and neutron stars are worded more carefully, as above.
- Credits to Reula and to Hitchin were missing.
- One new program, `strong_fields.py`.

All theorems and corollaries keep their numbers. Version 1.0 proved E ≥ |P| under an extra condition on the gradient energy of one spinor; version 2.0 replaced it by the condition on the far field.

## Programs
The proofs are by hand. The programs test formulas, not estimates. Each contains controls, which it has to reject.

- `programs/strong_fields.py` (numpy): the conservation law behind the new proof, the currents, the Einstein tensor of the example for strong gravity in exact fractions, and the number Λ_D for two models of a neutron star. A few seconds.
- `programs/null_spinor.py` (numpy): the identities behind the lemma on the far field, exactly to first order; the complete chain of its proof for the field of a moving body; the number for a ball of light in two independent ways; the table of sizes. One to four minutes.
- `programs/check_formulas.py` (numpy): seven formulas of the paper; the one for a moving body in exact fractions.
- `programs/witten_identity.py` (numpy): Witten's identity at a point, for random metrics with extrinsic curvature and random spinors.

Python 3.9 or newer.

    cd programs
    ./run_and_check.sh python3 strong_fields.py
    ./run_and_check.sh python3 null_spinor.py
    ./run_and_check.sh python3 check_formulas.py
    ./run_and_check.sh python3 witten_identity.py

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
