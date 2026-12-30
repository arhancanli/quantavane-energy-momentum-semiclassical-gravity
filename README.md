# Energy and momentum of isolated systems in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In general relativity an isolated system has a total energy E and a total momentum P. If its matter obeys the dominant energy condition, then E ≥ |P| (in units in which the speed of light is 1). In words: as a whole, no system behaves as if it moved faster than light, and nobody who moves past it finds a negative total energy. This is part of the positive energy theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. Quantum fields do not obey the condition. The [previous paper](https://github.com/arhancanli/quantavane-positive-mass-moving-systems) gave lower bounds for the energy of systems that change in time and contain quantum fields. This one treats energy and momentum together.

## What is assumed
ℓ_P is the Planck length, and L is the smallest length on which the metric varies.

- **A region of space-time.** The system is used only for a time of the order in which light crosses the length L near the system, and for a time of order r at distance r.
- **One good chart.** In this region there are coordinates in which the metric is comparable to the flat metric and in which each derivative costs at most a factor 1/L near the system and 1/r far away. Space is ℝ³, and there is no horizon in the region. Gravity may be strong. No symmetry is assumed. There is no condition on maximal slices or harmonic coordinates.
- **Matter:** n free, massless, minimally coupled scalar fields in any Hadamard states (of finite energy, for the case of equality), and any classical matter that obeys the dominant energy condition, or none.
- The cosmological constant is zero.
- The **existence** of the solution and of the chart is assumed.
- **Witten's spinor field** has to exist on the slices used. This is proved for systems of one scale L with strong gravity and for weak fields. For strong fields in a system much larger than its finest structure it is assumed.
- The **constants C are not computed**. They depend on the bounds for the metric, and not on the states.

## The results
Θ = 1 + |log μL| + |c₃| + |c₄| contains the logarithm and the two free renormalisation constants. 𝓡 is an integral of the squared deviation of the metric from the flat one, and 𝓦 is the gradient energy of one spinor field. Both are defined in the paper.

1. **One scale, strong gravity.** If L ≥ C (nΘ)^½ ℓ_P, then E ≥ |P| − C n Θ ħ/L. The error does not depend on the states. A sharper form of it, given in the paper, is quadratic in the deviation of the metric from flat space.
2. **Causal energy and momentum.** If in addition 𝓦 ≥ C n Θ ℓ_P² 𝓡, then E ≥ |P|, and E = |P| only for flat space without quanta.
3. **Weak fields with fine structure.** For a system of size R_b with structure of size L and fields of relative strength ε the error is C n Θ ε² (R_b/L)³ ħ/L. For strong fields the same holds without ε² if the spinor field exists with uniform bounds.
4. **The energy condition at a point.** A solution of this kind obeys the energy condition at every point up to a relative error of the order (nΘ)^⅓ (ℓ_P/L)^⅔. This is used to prove that the spinor field exists.
5. **An example** with 0 < |P| < E in which the total energy density is negative in a cavity. The metric is chosen, and the classical matter is read off from the equation. That E > |P| in it can also be seen directly.

The condition in 2 is a real restriction. By an estimate of sizes, which is not a proof, packets of very energetic quanta do not satisfy it. Whether E ≥ |P| holds without it is open.

## How the proof works
Witten's identity writes E − |P| as an integral of squares plus the energy of the matter along a light-like vector field, which belongs to the spinor. The boundary term of the identity is a form on space-time, so it may be evaluated on slices that run to infinity as cones, and averaged over them. On these slices the averaging time grows with the distance, and this makes the total quantum error finite. The energy of a scalar field along a light-like vector field is a sum of squares. Christopher Fewster's argument for quantum inequalities applies to such squares. It removes wrong frequencies by a projection. Here the projection is chosen such that it annihilates the waves of flat space, so flat space gives no error and the error is quadratic.

Quanta that move exactly in the direction of P contribute nothing to E − |P|. In a direct estimate this leads to a logarithmic divergence. With the projection these small energies enter only in bounded quotients.

## What was known
- **Classical theorems:** Richard Schoen and Shing-Tung Yau, Edward Witten, **James Nester**, **Thomas Parker** and **Clifford Taubes**. **Robert Beig** and **Piotr Chruściel** ([gr-qc/9510015](https://arxiv.org/abs/gr-qc/9510015)) on systems whose total momentum would be light-like.
- **Positive energy with averaged conditions:** **Eduardo Hafemann**, **Eleni-Alexandra Kontou** and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)). They prove E ≥ |P| under averaged energy conditions and apply this to a quantum field. The condition in result 2 has the form of theirs, and the way in which the spinor field is obtained in result 4 is theirs.
- **Quantum inequalities:** **Lawrence Ford** and **Thomas Roman** ([gr-qc/9410043](https://arxiv.org/abs/gr-qc/9410043)), **Christopher Fewster** ([gr-qc/9910060](https://arxiv.org/abs/gr-qc/9910060)), Fewster and Roman ([gr-qc/0209036](https://arxiv.org/abs/gr-qc/0209036)) for light-like directions, Ford, **Adam Helfer** and Roman ([gr-qc/0208045](https://arxiv.org/abs/gr-qc/0208045)) for one instant of time.
- **Averaged energy along light rays with back reaction:** **Éanna Flanagan** and **Robert Wald** ([gr-qc/9602052](https://arxiv.org/abs/gr-qc/9602052)).
- **Another formula for energy and momentum:** **Sven Hirsch**, **Demetre Kazaras** and **Marcus Khuri** ([2002.01534](https://arxiv.org/abs/2002.01534)).

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- E ≥ |P| without the condition in result 2.
- Nothing about massive scalar fields, Dirac or Maxwell fields or non-minimal coupling.
- No existence of solutions or of good coordinates for real systems.
- Nothing about black holes, the region near a singularity or stability.
- No value for the constants.

## Programs
The proofs are by hand. The programs test formulas, not estimates. Each contains controls, which it has to reject.

- `programs/check_formulas.py` (numpy): seven formulas of the paper; the one for a moving body in exact fractions.
- `programs/witten_identity.py` (numpy): Witten's identity at a point, for random metrics with extrinsic curvature and random spinors.

Python 3.9 or newer. Both take a few seconds.

    cd programs
    ./run_and_check.sh python3 check_formulas.py
    ./run_and_check.sh python3 witten_identity.py

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
