# PC-90194 · Entropy minimizers for bosonic attenuation

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Problem #1999](https://github.com/OpenRSI-Foundation/physics-commons/issues/1999) · [Equality proof](proof.pdf) · [Source and references](submission/proof.md) · [Diagnostics](check_output.txt) · [Log](log.md) · [Selected UTC research excerpts](trace/actions.jsonl)

**Known value (background).** The OpenAI manuscript [The entropy photon-number inequality, Corollary 1.2](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf) includes the vacuum environment, finite-energy input and arbitrary internal entanglement. This is an earlier result. See also [Shunia](https://hexagonmath.org/2611.00882v1) and [Li](https://arxiv.org/abs/2612.28990v1).

**Refinement submitted for review.** Assuming only the inequality in Corollary 1.2 (1.3) from the September manuscript, we characterize all equality states at positive prescribed entropy among finite-energy competitors, including for identical thermal attenuators: exactly the thermal products of the matching entropy and their Weyl displacements. We also deduce qualitative stability on energy-bounded sets. See Section 8 for limitations.

The [revision request](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788#issuecomment-7835573302) concerns the scope, strict comparison and order of limits. Section 1 identifies the dependency and verifies the channel assumptions. Section 2 and the appendix construct the extra weight by positive sums and parallel sums, then retain a strict term on one side of the spectrum, including at vacuum. Sections 3–6 treat the finite-block perturbation of the reference logarithm, both ports and the replacement error. Section 7 first works with one reference and a diagonal choice of penalties, then varies the reference in a separate limit. We make no claim of priority for the minimum.

### Ancillary checks

Python 3.12.3, mpmath 1.3.0, NumPy 2.5.5 and SciPy 1.18.1. Run here with assertions enabled.

```sh
python3 -B submission/check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/matrices.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/maps.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/revision.py
```

* [Scalar](submission/check.py): 105-digit quadratic comparisons including v = 0, ±1, nearby and extreme values. Checks the sign and normalization by deliberately changing them.
* [Matrices](submission/matrices.py): direct dissipator and eigenbasis comparison with the exact top-level commutator correction; randomized finite-energy examples for channel covariance and the raw and mixed-output defects. The independent two-mode calculation uses the mixture with weights 0.7 and 0.3 of (|02⟩ + i|20⟩)/√2 and |11⟩. After loss, the probabilities of keeping zero, one, or two photons are binomial. With one photon retained, the marginal is maximally mixed on that sector; with both, the spectrum is unchanged up to the sector weight. This checks the Kraus calculation without a tail approximation.
* [Maps](submission/maps.py): linear matrix tests with the three premises enforced by singular values, followed by the large-frequency obstruction to extending the strict improvement to both signs.
* [Revision](submission/revision.py): exponentiate the two-port rotation on padded number sectors. Keep the environment generator and its balance defect before passing to an infinite thermal bath. Omit each of these corrections and the mixture centering term as negative controls. For the outer selection limit use a vacuum weight of 1/3 and weight 2/3 on a vector with coefficients proportional to iⁿ/n^(3/2) for n ≥ 1. It has finite mean but infinite fourth moment. Compute the tail mass and energy by Hurwitz zeta, and diagonalize the noncommuting inside block at reference mean 20. This tests the cross-entropy estimate alone. The test state need not be an optimizer. The wrong mixing weight exp(−m³) gives a growing outside cost from its logarithm alone.

These are numerical diagnostics and do not establish infinite-dimensional statements. There is no official checker. No entropy from a numerical truncation is used as an exact variational bound.

Build with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature search, proof, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External publications retain their terms.
