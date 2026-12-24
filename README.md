# Sharp quantum energy inequalities for free massless fields: stationary worldlines and Lorentzian sampling

**Arhan Canli** (Quantavane). Preprint, version 1.1, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## What was known before
Quantum energy inequalities are due to L. H. Ford, T. A. Roman, C. J. Fewster, S. P. Eveson and others; for the electromagnetic field to Ford and Roman, M. J. Pfenning, and Fewster and Pfenning. For the massless **scalar** field in four dimensions sharp values were found recently in preprints by others:
- **X. Wang** (Zenodo, three versions of 22, 23 and 29 September 2026, [doi:10.5281/zenodo.22885179](https://doi.org/10.5281/zenodo.22885179)): the sharp long-time lower bound ρ\* along every stationary worldline. These worldlines were classified by J. R. Letaw; the inequalities along them are due to C. J. Fewster, J. Thompson and D. Lomax Ford ([arXiv:2301.01698](https://arxiv.org/abs/2301.01698), [arXiv:2610.14927](https://arxiv.org/abs/2610.14927)).
- **T. Lin** (Hexagon 2612.04635, December 2026): invariant states on the Rindler wedge for loxodromic worldlines; in substance, that the Fulling-Rindler vacuum is not the lowest.
- **Y. Maeda** (Zenodo, 27 to 29 November 2026, [doi:10.5281/zenodo.24641892](https://doi.org/10.5281/zenodo.24641892)): the sharp constant with Lorentzian sampling at rest.

The proofs of version 1.0 were written on 23 December 2026 without knowledge of these preprints. We found them in a second search on the same day and removed from our claims what they contain. The proofs that are new in version 1.1 were written with knowledge of them. Whether the earlier bounds are attained was asked by Fewster and Thompson, and whether ρ\* is attained by Wang (first version, Section 14); that a zero of an eigenvalue of the commutator matrix is the obstruction is Wang's idea, used there for uniform rotation and the scalar field. We have read their statements and have not checked their proofs.

## What this paper adds
1. **Electromagnetic field, stationary worldlines.** The lower bound ρ\* for long averages in closed form, sharp for the Hadamard states on the causal hull of the worldline and also for those on all of Minkowski space (Theorem 11, new in 1.1). It is strictly above the bound of Fewster and Lomax Ford if acceleration and torsion are both non-zero.
2. **States, both fields.** One explicit formula, for all stationary worldlines, for invariant Hadamard states on the causal hull of the worldline whose energy density along it is constant and equal to any given number above ρ\*. If the torsion is not zero, no invariant Hadamard state on the causal hull has the density ρ\* itself (Theorem 12, new in 1.1).
3. **Lorentzian sampling.** The sharp constants, for all Hadamard states whose average converges absolutely (Theorem 10, new in 1.1; for the scalar field in four dimensions this is due to Maeda), for the electromagnetic field (Maeda's constant times the factor two that Fewster, Ford and Roman expected), for the scalar field in three dimensions, and for the doubly smeared null energy of Fliss, Freivogel and Kontou in four dimensions: 0.0134278/(16π²τ₊τ₋³) for Lorentzians of widths τ± in x± = (t ± z)/√2.

An appendix writes out, for all worldlines with a horizon, that the Fulling-Rindler vacuum is not the lowest.

| κ, τ, υ | electromagnetic field: earlier bound | ρ\* | Fulling-Rindler vacuum |
|---|---|---|---|
| 1, 1/4, 0 | -35 | -34.96175(1) | -27.7576 |
| 1, 1/2, 0 | -41 | -40.43253(1) | -15.0820 |
| 1, 1/2, 1/2 | -41 | -40.02775(3) | -19.3447 |
| 1, 1, 1 | -65 | -55.8738(3) | -11.2894 |
| 1, 1, 0 | -65 | -58.3058(1) | no horizon |
| 1, 2, 0 | -161 | -110.6752(9) | no horizon |

Units: 1/(720 π²), with ħ = c = 1; κ is the acceleration, τ the torsion, υ the hypertorsion. The digits in brackets are a bound for the discretisation error; rounding errors are not enclosed.

## Limits
- Free massless fields only. A separate note is about conformal field theories with a moduli space of vacua: *Averaged energy in conformal field theories with a moduli space of vacua: a conditional theorem*, repository [quantavane-moduli-energy-bound](https://github.com/arhancanli/quantavane-moduli-energy-bound).
- If the worldline has a horizon, the states of part 2 live on the Rindler wedge. For both fields it is then open whether Hadamard states on all of Minkowski space can have a *constant* energy density close to ρ\*; what is shown (for the scalar field by Wang) is that their long averages can come close to it.
- Theorem 12 is about invariant states. It is open whether a Hadamard state that is not invariant can have the constant density ρ\* when the torsion is not zero.
- Part 3 is about one sampling function, the Lorentzian.

## Programs
Python 3.9 or newer with numpy, scipy and python-flint. Each needs a few seconds at most and ends with one line `RESULT ALL CHECKS PASSED`. Details are in `programs/README.txt`. No program tests Theorem 11 or the case of two variables in Theorem 10.

| Program | What it does |
|---|---|
| `symbol_exact.py` | the commutator matrices of both fields and the polynomial terms, exactly |
| `density_table.py` | the table of the paper with error bounds, and tests with known answers |
| `check_construction.py` | floating point tests of the construction of the states and of the appendix |
| `constants.py` | the constants for Lorentzian sampling |
| `modes_exact.py` | certified lower bounds for these constants |
| `double_null.py` | the constant for the doubly smeared null energy |
| `certificates.py` | floating point test of the operators in the proof of Theorem 10 (new in 1.1) |
| `attainment_em.py` | floating point test of the step behind Theorem 12 for the electromagnetic field (new in 1.1) |

The proofs use a program in one place only: the comparison of polynomials in `symbol_exact.py`, which can also be done by hand.

## Versions
- 1.1 (24 December 2026): new are Theorem 10 (the Lorentzian constants hold for all Hadamard states with absolutely convergent average), Theorem 11 (states on all of Minkowski space come close to ρ\* on average, also for the electromagnetic field and worldlines with a horizon), Theorem 12 (with torsion no invariant Hadamard state attains ρ\*), Lemmas 9 and 13, and two programs. Abstract, introduction and limits were changed accordingly. The quotations of Wang and of Fewster and Thompson on attainment were added. Theorems and lemmas 1 to 8 and all numerical values are unchanged.
- 1.0 (24 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
