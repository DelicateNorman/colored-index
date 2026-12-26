# Does one magnetic node mean one downhill direction?

[Proof and question](proof.pdf) · [Text](proof.md) · [Technical extracts](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers, 50% each including supervision and computing resources. Research materials for review, 26 December 2026.

We ask about the **fixed-area mass Hessian for real magnetic amplitudes** in logarithmic SU(2) Einstein–Yang–Mills. The constrained mass varies through solutions of the radial Hamiltonian constraint, not through static solutions only. See Sections 1–3 for the conventions. Sections 4–5 give a zero-count test; Sections 6–10 prove existence, index one and nondegeneracy in a large-radius family. Sections 11–12 count negative directions for a separate phase form. A decision for all allowed magnetic backgrounds remains open to us.

![Limiting field and constant-test sign](profile.png)

## Reproduce

From this directory with Python 3.12 and assertions enabled:

```sh
python -m pip install sympy==1.14.0
python hessian.py
python limit.py
python -m pip install numpy==2.5.5 scipy==1.18.1 matplotlib==3.11.2
python branch.py
```

- [hessian.py](hessian.py) differentiates the mass integrand, checks the magnetic and phase Hessians, and rejects four sign or omission errors. It extracts the reciprocal of the unperturbed logarithm argument before expanding the quadratic coefficient.
- [limit.py](limit.py) checks the limiting ODE and computes a rational upper sum. Eight intervals are insufficient for the stated margin. At 16 the upper bound is about −0.58678. Two deliberately inadequate inputs are rejected. The test is admissible by the endpoint approximation on page 5.
- [branch.py](branch.py) uses collocation on truncated intervals and checks the first two signs in finite element discretizations for b=1, with four values of inverse squared radius, two endpoint cutoffs and three meshes. A separate centered difference of the mass obtained by integrating the nonlinear constraint tests the variation formula. Expected: first matrix eigenvalue negative, second positive, six comparisons with discrepancies below 2e-6. The plot is regenerated. These are finite numerical diagnostics without interval validation. No sampled signs certify the global index.
- Use Pandoc and TeX Live to regenerate the note:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Scope and status checks

The [original static model](https://doi.org/10.1140/epjc/s10052-026-16495-1) was checked via the [preprint](https://arxiv.org/abs/2608.07150) and journal metadata. The [observables study](https://arxiv.org/abs/2612.36016) leaves dynamical stability open. Its current PDF matched v1. We compared the ordinary-theory [review](https://arxiv.org/abs/hep-th/9810070) and [odd-mode count](https://arxiv.org/abs/hep-th/9502045), tracking the coordinate reversal, lapse normalization and the distinction between a magnetic change and a phase variation. The limiting rational profile is attributed in the review to [Boutaleb-Joutei, Chakrabarti and Comtet](https://doi.org/10.1103/PhysRevD.20.1884). The fixed-area index question in this particular nonlinear model is our own.

We screened arXiv, DataCite, Crossref, OpenAlex and the Physics Commons problem and solution indexes using the paper identifiers and terms such as logarithmic nonlinear Yang–Mills, colored/coloured black hole, magnetic sector, negative modes, sphaleronic, radial stability and nodal theorem. The snapshot included 85 and 11,043 problem entries and 4,897 contribution solution records, with overlaps. We checked an 8,265-entry issue archive through #8466 and overlapping recent GitHub windows through #9149. Some title and citation searches were unavailable or rate-limited. This is not an exhaustive priority claim.

[Trace](trace.jsonl) contains 16 selected public research checks with UTC times. PDF text extraction can lose superscripts and merge columns. See the linked sources for exact formulas. Software included OpenAI Codex (gpt-6.3-astra xhigh), Python, SymPy, NumPy, SciPy, Matplotlib, Ruff, Pandoc, TeX Live, Poppler, ImageMagick, curl, Git and GitHub CLI.

Text and data: CC BY 4.0. Code: Apache-2.0. Referenced material retains its own terms.
