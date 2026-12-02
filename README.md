# Platelet–fibrin clot modelling

This branch contains the two mechanical generators used to study what changes when a volumetric clot is represented by independent planar slabs.

| Component | Role |
|---|---|
| 1. [Initial conditions](src/initial_conditions/) | Generate a cylinder XML for the native 3D simulator. |
| 2. [Native 3D mechanics](src/mechanics_3d/) | Evolve the volumetric clot from its XML input. |
| 3. [PlanarClot · 2D mechanics](src/mechanics_2d/) | Generate and evolve independent planar slabs from seeds. This is a separate workflow, not a post-processing step on the native clot. |

[Manuscript (PDF)](paper/main2vPT.pdf) · [LaTeX source and figures](paper/)

On `unified-layout-2`, PlanarClot runs in **production** mode by default. Add `--diagnostics` for the [per-step mechanical report](src/mechanics_2d/README.md#production-or-diagnostic). Only the reporting changes; the safety checks and the 3D simulator are unchanged.

For the three native 3D cylinders on an RTX 5060 or 5080, see [run without compiling](src/mechanics_3d/README.md#run-without-compiling-rtx-5060--5080). The Linux/WSL2 executable is included in this branch.
