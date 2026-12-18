# PC-90194 · Entropy minimizers for bosonic attenuation

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Problem #1999](https://github.com/OpenRSI-Foundation/physics-commons/issues/1999) · [Ten-page proof](proof.pdf) · [Source and references](submission/proof.md) · [Diagnostics](check_output.txt) · [Log](log.md) · [Selected UTC research excerpts](trace/actions.jsonl)

**Literature answer.** Yes. The OpenAI manuscript [The entropy photon-number inequality, Corollary 1.2](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf) includes the vacuum environment, finite-energy input and arbitrary internal entanglement. This is an earlier result. See also [Shunia](https://hexagonmath.org/2611.00882v1) and [Li](https://arxiv.org/abs/2612.28990v1).

**Refinement submitted for review.** Using the earlier inequality and interpolation machinery, we characterize all equality states at positive prescribed entropy among finite-energy competitors, including for identical thermal attenuators: exactly the thermal products of the matching entropy and their Weyl displacements. We also deduce qualitative stability on energy-bounded sets. See Section 8 for limitations.

### Ancillary checks

Python 3.12.3, mpmath 1.3.0, NumPy 2.5.5 and SciPy 1.18.1. Run here with assertions enabled.

```sh
python3 -B submission/check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/matrices.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/maps.py
```

* [Scalar](submission/check.py): 105-digit quadratic comparisons including v = 0, ±1, nearby and extreme values. Checks the sign and normalization by deliberately changing them.
* [Matrices](submission/matrices.py): direct dissipator and eigenbasis comparison with the exact top-level commutator correction; randomized finite-energy examples for channel covariance and the raw and mixed-output defects. The independent two-mode calculation uses the mixture with weights 0.7 and 0.3 of (|02⟩ + i|20⟩)/√2 and |11⟩. After loss, the probabilities of keeping zero, one, or two photons are binomial. With one photon retained, the marginal is maximally mixed on that sector; with both, the spectrum is unchanged up to the sector weight. This checks the Kraus calculation without a tail approximation.
* [Maps](submission/maps.py): linear matrix tests with the three premises enforced by singular values, followed by the large-frequency obstruction to extending the strict improvement to both signs.

These are numerical diagnostics and do not establish infinite-dimensional statements. There is no official checker. No entropy from a numerical truncation is used as an exact variational bound.

Build with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature search, proof, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External publications retain their terms.
