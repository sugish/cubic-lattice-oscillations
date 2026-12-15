# Two-sided oscillations in Stirling's formula for number field factorials

Hiroki Sugishita · 15 December 2026 · Research preprint

[Read the paper](manuscript.pdf) · [LaTeX](manuscript.tex) · [Analytic checks](audit/ANALYTIC-REVIEW.md) · [Reproduce both tables](audit/REPRODUCE.md)

For a fixed number field of degree $d>1$, how far above and below its Stirling approximation must the logarithmic norm of the factorial ideal go? Over the rationals the factorial weight cancels every nontrivial zero contribution. In higher degree a sum over Dedekind zeta zeros recovers the factorial itself, subtracting one copy of the leading term.

| Pages | Result | Scope |
|---|---|---|
| 1–2 | Theorems 1.1 and 1.2 | Both signed amplitudes are at least $(d-1)/2$ on the scale $\sqrt n\log\log\log n$ after the real-zero correction (1.1). The ordered pairs and their separation require (1.2). |
| 3–4 | Proposition 2.1 | The two factorial terms in the first moment are real. This retains a power saving for its imaginary part. |
| 5–7 | Two alternatives for the poles | An uncancelled nonreal pole to the right of the critical line gives larger oscillations. In the other case the same translation produces both signs. |
| 7–8 | Proposition 5.1 | The correction for the lattice selecting degree-one primes has order $n^{1/\ell}$, where $\ell$ is the least prime divisor of the degree of the normal closure. |
| 9 | Corollaries 5.2 and 5.3 | The two original cubic fields and all four fields in [Lamoureux's tables](https://digitalcommons.lib.uconn.edu/dissertations/412/) need no real-zero correction. |
| 10 | Section 6 | Table 1 checks 9,580 lattice errors. Table 2 checks the full factorial at 28 sample points. Neither table enters the proof of infinite oscillation. |

The [1 December two-field preprint](../factorial-oscillations.pdf) has [DOI 10.5281/zenodo.24746133](https://doi.org/10.5281/zenodo.24746133). To cite the general results, use the title and date above and a permalink to this version of the manuscript. The two-field DOI identifies the earlier paper only.

From this directory, rebuild with `tectonic manuscript.tex`. The [verification guide](audit/REPRODUCE.md) gives the three standalone computations. From the repository root, `python -B verify.py --extended` runs them along with the original checks using `python-flint==0.9.0`.

The proofs are mathematical arguments. The [review note](audit/ANALYTIC-REVIEW.md) records internal cross-checks and the manuscript describes the role of OpenAI Codex on page 3. External review remains open.
