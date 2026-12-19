# Exact transparency with two plane waves in a homogeneous dielectric

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) · 19 December 2026 · equal contributions (50% each), including supervision and computing resources.

[Paper, 15 pages](proof.pdf) · [TeX source](proof.tex) · [Independent checks](validation.md) · [Exclusion checker](exclude.py) · [Recorded output](check_output.txt) · [Work log](log.md) · [132 technical excerpts](trace/actions.jsonl)

**Open problem.** At vacuum wave number 1, illuminate a smooth strictly convex body of revolution with a standing electric wave proportional to cos z. The medium is homogeneous, isotropic, nonmagnetic and lossless. The body is symmetric about the central antinode z=0, and its closure lies strictly between the adjacent node planes. What is the infimum of relative refractive indices n>1 permitting zero scattered field everywhere in the exterior? The condition is [one weighted Fourier identity on the full sphere](literature.tex).

![A node cell and the leading displacement on the exact local branch](wave.png)

**Results offered for review.**

1. For scalar relative permittivity n²>1, one travelling wave always scatters. Two waves can be exactly transparent only with opposite directions, equal amplitudes and a common polarization. See [Maxwell reduction](reduction.tex) and [two-wave test](pair.tex).
2. The feasible indices contain a ray: every sufficiently large n works. We [evolve the boundary](motion.tex) from a sphere while freezing its weighted moments. A [degree estimate](convergence.tex) offsets the loss of one derivative and gives [a convergent family](shape.tex). We do not give an explicit starting index for the ray.
3. Every feasible n exceeds 3.000001. The [axial test](axial.tex) and two [tilted moments](moments.tex) force a [contradiction near 3](gap.tex). This does not determine the sharp infimum, which is at least 3.000001.
4. A separate one-wave result covers homogeneous anisotropic media with real symmetric positive definite permittivity and permeability. The only exceptions leave both incident polarization vectors unchanged. See the [polynomial lemma](quartic.tex), [division](division.tex), [continuation](analytic.tex) and [Maxwell proof](maxwell.tex).

## Reproduction

All theorems are analytic. These diagnostics use Python 3.12.3, SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0. Run in this directory and compare [check_output.txt](check_output.txt). Keep assertions enabled.

~~~sh
python3 -B jets.py
python3 -B angular.py
python3 -B bounds.py
python3 -B maxwell.py
python3 -B exclude.py thin.json
python3 -B controls.py
~~~

For figure regeneration use Matplotlib 3.11.2; the PDF is already included. Typesetting uses TeX Live with newtx and Helvetica.

~~~sh
python3 -B figure.py
latexmk -pdf proof.tex
~~~

## Testing a box of possible profiles

Use [thin.json](thin.json) as a template. Use strings of rational numbers, including for all endpoints. The index and maximum cylindrical radius each take a pair of bounds. Each cell gives four numbers: left and right bounds on s=(r/R)², then lower and upper bounds on the top height H(s) throughout that cell, up to null sets. The cells must partition [0,1]. Heights must be nonnegative with upper bound strictly below π/2. The index must be strictly above 1 and the radius strictly positive. Narrow boxes too close to those limits can be rejected by the fixed precision.

The checker uses Arb balls at 160 bits for three necessary integrals, equations (6) and (8) of the paper. A definite sign in any position means **EXCLUDED** for every profile in the box. A question mark means that enclosure contains zero. **INCONCLUSIVE** is never evidence of exact transparency. The user must prove that the intended profiles lie in the supplied enclosure. This tool cannot verify an existence theorem or optimize over all admissible shapes.

The sample encloses, for instance, the smooth strictly convex body with cylindrical radius r satisfying r²⁰⁰⁰ + (z/0.86)²⁰⁰⁰ < 1 at n=4. The axial enclosure alone is inconclusive. Both tilted tests exclude it. This says nothing universal about n=4.

The full references are on p. 15. Searches and checks used OpenAI Codex (gpt-6.3-astra xhigh), arXiv, curl, GitHub CLI, jq, Python, TeX Live and Poppler. Codex assisted with derivation, checks, software, figure and drafting. The technical record contains selected dated excerpts of tool inputs and outputs, including intermediate tests, not a full session transcript. Paths and execution wrappers are normalized; long outputs and third-party text may be omitted. Original text and data CC BY 4.0; original code Apache-2.0. External works retain their own terms.
