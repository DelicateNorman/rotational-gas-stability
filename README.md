# An active Brownian gas with angular diffusion only

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computational resources. 19 December 2026 UTC.

[17-page proof for review](proof.pdf) · [source](proof.md) · [search and checks](log.md) · [35 selected research tool events](trace.jsonl)

At the homogeneous density 1/3, do small smooth perturbations equilibrate on the enhanced time scale for a **fixed** initial radius, uniformly as rotational diffusivity tends to zero? The note gives a sufficient radius proportional to the fourth root of diffusivity. It removes the autonomous spatial mean and uses the specific speed one minus local density.

![Angular collocation diagnostics for the linearized problem at three feedback strengths](mixing.png)

## Reproduction

Tested with CPython 3.12.3, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1.

```sh
python -B verify.py
OPENBLAS_NUM_THREADS=1 python -B audit.py
```

- [Exact identity tests](check_output.txt): interior columns for the similarity; the full finite commutator including both walls; diffusion terms; and symmetrizing the Jacobian of a quadrature flux with independent direction factors. Invalid variants are rejected. The general proof is analytic.
- [Independent checks](audit_output.txt): a manufactured nonlinear state on three periodic grids, followed by collocation of the original linearized equation at unit streaming frequency. The spectral gap is minus the maximum real eigenvalue part. The evolution and density norms use time equal to the reciprocal square root of the angular diffusivity. Norms are for the original variable in normalized angular measure; grid shift is the largest difference between resolutions 256 and 384. The values are floating-point diagnostics.
- Review §§3–5 for the linear rate and its limitation, §6 for the observation multiplier, §§7–12 for high derivatives and time weights, §§13–15 for construction and continuation. These tests neither certify the limiting evolution nor determine the largest stability radius.

To rebuild the diagram and PDF use Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
