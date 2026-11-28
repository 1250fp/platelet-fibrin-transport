# Platelet–fibrin clot modelling

This branch contains the two mechanical generators used to study what changes when a volumetric clot is represented by independent planar slabs.

| Component | Role |
|---|---|
| 1. [Initial conditions](src/initial_conditions/) | Generate a cylinder XML for the native 3D simulator. |
| 2. [Native 3D mechanics](src/mechanics_3d/) | Evolve the volumetric clot from its XML input. |
| 3. [PlanarClot · 2D mechanics](src/mechanics_2d/) | Generate and evolve independent planar slabs from seeds. This is a separate workflow, not a post-processing step on the native clot. |

[Manuscript (PDF)](paper/main2vPT.pdf) · [LaTeX source and figures](paper/)
