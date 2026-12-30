# Energy and momentum of isolated systems in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 2.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In general relativity an isolated system has a total energy E and a total momentum P. If its matter obeys the dominant energy condition, then E ≥ |P| (in units in which the speed of light is 1), and E = |P| only in flat space. In words: as a whole, no system moves at the speed of light or faster, and nobody who moves past it finds a negative total energy. This is part of the positive energy theorem of Richard Schoen and Shing-Tung Yau and of Edward Witten. Quantum fields do not obey the condition. Two other papers ([moving systems](https://github.com/arhancanli/quantavane-positive-mass-moving-systems), [systems of any size](https://github.com/arhancanli/quantavane-positive-mass-any-size)) treat the energy of systems that contain quantum fields. This one treats energy and momentum together.

## The main result
Write X = G(E + |P|), a length. Under the assumptions below

  **E − |P| ≥ (c/G) X²/R\* > 0.**

R\* is a radius outside of which one sees the gravitational field of the total energy, of the size X/r, and nothing else of the same order. So the own gravity of a system keeps it below the speed of light, by an amount that has a lower bound. For a ball of light this order of magnitude is right.

## What is assumed
ℓ_P is the Planck length, and L is the smallest length on which the metric varies. Θ = 1 + |log μL| + |c₃| + |c₄| contains the logarithm and the two free renormalisation constants, and n is the number of quantum fields.

- **A region of space-time.** The system is used only for a time of the order in which light crosses the length L near the system, and for a time of order r at distance r.
- **One good chart.** In this region there are coordinates in which the metric is comparable to the flat metric and in which each derivative costs at most a factor 1/L near the system and 1/r far away. Space is ℝ³, without inner boundary and without a singularity in the region. Gravity may be strong. No symmetry is assumed.
- **Matter:** n free, massless, minimally coupled scalar fields in any Hadamard states, and any classical matter that obeys the dominant energy condition, or none. The cosmological constant is zero.
- **The far field.** Outside of R\* the field has the size that belongs to the total energy. There is no radiation out there: waves that have been sent out belong to the system, and R\* has to enclose them.
- **Fine structure.** L has to be large compared with the Planck length, in a sense that depends on the ripples inside. The paper gives two alternative conditions. If L is the size of an atomic nucleon and all unknown constants are set to 1, one of them covers light systems such as a proton, and the other one large systems such as the Sun.
- The **existence** of the solution and of the chart is assumed.
- **Witten's spinor fields** for the directions P and −P have to exist with uniform bounds. This is proved for systems of one scale L, also with strong gravity, and for weak fields of any size. **For strong fields in a system much larger than its finest structure, for example a neutron star, it is assumed, and this is a real restriction.**
- The **constants are not computed**. They become worse for a body whose field is strongly contracted by fast motion.

## The cases
1. **One scale, weak or strong gravity.** L ≥ C (nΘ)^½ ℓ_P is enough.
2. **Weak fields, any size R_b.** It is enough that L ≥ C (nΘ)^¼ (ℓ_P R_b)^½, or that E + |P| ≥ C n Θ ħ R_b/L². For 10 km and L = 10⁻¹⁵ m the second condition asks for about a tenth of a milligram, up to the constant C.
3. **Gravitational waves as the main content,** weak fields of relative strength ε, any size: L ≥ C (nΘ)^½ ℓ_P/ε². For one scale a second theorem needs only L ≥ C (nΘ/ε)^½ ℓ_P and no condition on the far field.
4. **Strong gravity, any size:** L ≥ C (nΘ)^½ ℓ_P, if the spinor fields exist.
5. **Without quantum fields** the inequality holds for initial data that obey the dominant energy condition. It is a quantitative version of the theorem that E = |P| is possible only for flat space.

**Where it fails.** Conditions of this kind are needed. For certain values of the renormalisation constants there are solutions with L of the order (nΘ)^½ ℓ_P, or with larger L and ripples, that have 0 < E < |P|. That E ≥ |P| fails there was known from the paper on systems of any size, with negative E. New is that the energy can be positive.

The bounds of version 1.0 remain in the paper: E ≥ |P| − C n Θ ħ/L for one scale, and its versions for weak fields and for systems of two scales. They need no condition on the far field.

## How the proof works
Witten's identity writes E − |P| as an integral of squares plus the energy of the matter along a light-like vector field that belongs to a spinor. The quantum part can be slightly negative. Something has to pay for it, and this is the gradient energy of the spinor. It vanishes for plane-fronted gravitational waves that move in the direction of P, and therefore version 1.0 needed an extra condition.

The new step is geometric. If the gradient energy were zero, the field would solve a Laplace equation in the planes orthogonal to P. In two dimensions the potential of a source is a logarithm, and it does not fall off like 1/r. So a system with total energy E and a field that falls off like 1/r cannot be such a wave, and the gradient energy is at least a constant times (G(E + |P|))²/R\*. This uses only the field far outside, whatever is inside.

## What was known
- **Classical theorems:** Richard Schoen and Shing-Tung Yau, Edward Witten, James Nester, **Thomas Parker** and **Clifford Taubes**.
- **No light-like total momentum:** **Robert Beig** and **Piotr Chruściel** ([gr-qc/9510015](https://arxiv.org/abs/gr-qc/9510015)). Their Theorem 3.4 contains the mechanism described above, for classical data. The new lemma is a quantitative version of it. **Abhay Ashtekar** and **Gary Horowitz** (Phys. Lett. A 89 (1982) 181) and **P. F. Yip** (Commun. Math. Phys. 108 (1987) 653) had excluded a light-like total momentum before, under stronger conditions. Chruściel and **Daniel Maerten** ([gr-qc/0512042](https://arxiv.org/abs/gr-qc/0512042)), **Lan-Hsuan Huang** and **Dan Lee** ([2302.06040](https://arxiv.org/abs/2302.06040)), **Sven Hirsch** and **Yiyue Zhang** ([2403.15984](https://arxiv.org/abs/2403.15984)) on the case E = |P|.
- **Positive energy with averaged conditions:** **Eduardo Hafemann**, **Eleni-Alexandra Kontou** and **Joshua Procter** ([2612.03733](https://arxiv.org/abs/2612.03733)). They prove E ≥ |P| under averaged energy conditions and apply this to a quantum field. The way in which the spinor field is obtained for strong gravity is theirs. Neither result contains the other.
- **Quantum inequalities:** **Lawrence Ford** and **Thomas Roman** ([gr-qc/9410043](https://arxiv.org/abs/gr-qc/9410043)), **Christopher Fewster** ([gr-qc/9910060](https://arxiv.org/abs/gr-qc/9910060)), Fewster and Roman ([gr-qc/0209036](https://arxiv.org/abs/gr-qc/0209036)) for light-like directions.

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- Nothing about systems that are very large and very light at once, about very weak gravitational waves, or about systems with radiation outside of every reasonable R\*.
- No theorem for massive scalar fields, Dirac or Maxwell fields or non-minimal coupling. A remark in the paper says what would change. For Dirac fields the result does not carry over word for word.
- No existence of solutions or of good coordinates for real systems.
- Nothing about black holes that exist for a long time, the region near a singularity, or stability.
- No value for the constants.

## Changes since version 1.0
Version 1.0 proved E ≥ |P| under the extra condition that the gradient energy of one spinor dominates the quantum error, and called the statement without this condition open. Version 2.0 replaces the condition by one on the far field, gives a positive lower bound for E − |P|, treats gravitational waves, and shows where the statement fails. Theorems 1, 2, 4 and Corollary 3 of version 1.0 are now Theorems 6, 7, 9 and Corollary 8. Two remarks of version 1.0 were not precise and have been replaced: the one on horizons and the one on fast packets of quanta.

## Programs
The proofs are by hand. The programs test formulas, not estimates. Each contains controls, which it has to reject.

- `programs/null_spinor.py` (numpy): the identities behind the new lemma, exactly to first order; the complete chain of its proof for the field of a moving body; the number for a ball of light in two independent ways; the table of sizes. One to four minutes.
- `programs/check_formulas.py` (numpy): seven formulas of the paper; the one for a moving body in exact fractions.
- `programs/witten_identity.py` (numpy): Witten's identity at a point, for random metrics with extrinsic curvature and random spinors.

Python 3.9 or newer.

    cd programs
    ./run_and_check.sh python3 null_spinor.py
    ./run_and_check.sh python3 check_formulas.py
    ./run_and_check.sh python3 witten_identity.py

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
