# fibrin-clot-sim-cuda

3D CUDA simulator of platelet-driven contraction of fibrin clots: a fibrin network (worm-like-chain fibres with torsion, dynamic cross-linking) plus platelets whose filopodia pull on fibres and other platelets.

This is a **modified version** of the model by Christian Michael, Francesco Pancaldi and co-authors (code copyright (c) 2022 Zhiliang Xu, MIT License, see `LICENSE`). Original code: Code Ocean capsule 2690247. If you use it, cite the original paper:

> C. Michael, F. Pancaldi, S. Britton, O. V. Kim, A. D. Peshkova, K. Vo, Z. Xu, R. I. Litvinov, J. W. Weisel, M. Alber. *Combined computational modeling and experimental study of the biomechanical mechanisms of platelet-driven contraction of fibrin clots.* Communications Biology 6, 869 (2023). https://doi.org/10.1038/s42003-023-05240-z

Modifications by Paolo Teppa.

## Changes from the original

The integrator and random-number code are retained. The modifications below include a change to the platelet–platelet contact law for new runs.

1. **Force-bound fix** (`src/functor_misc.h`, lines 34 and 71): `maxNodeCount(maxNodeCount)` changed to `maxNodeCount(_maxNodeCount)`. The original initialised the bound from itself, an uninitialized value, in the functors that add torsion, platelet arm-node, platelet field-node and volume-exclusion forces to the nodes. **This can change results** relative to the original.
2. **Params export fix** (`src/src_fibrin/functor_calc_strain_params.h`): edge strain `(L-L0)/L0` and alignment `|dz/L|` are looked up in the correct neighbour slot. Invalid entries are written as NaN. In the original these output columns were mostly garbage. Output only, no effect on the dynamics.
3. **Paper protocol**: 1800 simulated seconds, with a fixed 0.001 s time step; one XML per fresh run.
4. **Faster output** (`src/Storage.cu`): one bulk device-to-host copy per snapshot, and `'\n'` instead of `std::endl`. Written values and formatting are unchanged.
5. **Thrust compatibility** (`src/SystemStructures.h`): `thrust::get<0>(x)` and an added include, needed by CUDA 12's Thrust.
6. **Build**: a single `CMakeLists.txt` that builds Release (`-O3`), C++14, CUDA 12, without fast-math. The original was a CUDA 10 debug build (`-g -G`).
7. **Platelet–platelet contact**: new builds use the published radial force `F(r) = 12 ε/r [(σ/r)^12 − (σ/r)^6]` inside `0 < r < 2 R_p`, and zero at and beyond the cutoff (Michael et al., Supplementary Note 1.1, Eq. 8). Here σ is the force zero, `2 R_p × adhesion_fraction / 2^(1/6)`. The deposited expression used integer division in `powf(2,1/6)`, giving **2.034 µm** instead of **1.81209 µm** at the default radius (1.13 µm) and fraction (0.90). The effective energy **16 nN·µm** is unchanged: the numerical platelet–fibrin adhesion value (4 nN) enters twice, not the filopodial traction. Cutoff: **2.26 µm**. Old clots were generated with the earlier law; do not relabel them as corrected.

Removed from the original tree: per-folder Makefiles and CMake files, editor swap files, sample XMLs, unused glm headers, and pugixml docs, scripts and prebuilt library. The unreliable upstream reset mode is not exposed; start from a fresh XML.

**Known bug (not fixed):** the Params file header writes `minZ`/`maxZ` from `minX`/`maxX` (`src/Storage.cu` lines 278–279). The State-file header is correct.

## Run without compiling (RTX 5060 / 5080)

Use a fresh checkout or **Download ZIP** of the `unified-layout` branch. From its root, open Ubuntu 24.04 (x86-64 Linux or WSL2) with an NVIDIA driver that supports CUDA 12.9 and a GPU with compute capability 12.0. The solver and its CUDA runtime are [included](prebuilt/linux-x86_64-sm120/); **CMake and nvcc are not needed**. Python 3 is used only to create the ParaView series.

```bash
cd src/mechanics_3d
bash run.sh examples/cylinder_R24_H32_seed1.xml
```

For the other clots, substitute `seed2.xml` or `seed3.xml` for `seed1.xml` in that filename. If a ZIP extractor removed the executable permission, run `chmod +x prebuilt/linux-x86_64-sm120/bend-model` once. The launcher checks the bundled files against their SHA-256 checksums before use. If you compiled a local `build/bend-model`, the launcher uses that instead and prints which executable it selected.

## Optional: build from source (Linux or WSL2, NVIDIA GPU)

You need the CUDA toolkit 12.x (12.8 or newer for RTX 50-series), CMake ≥ 3.24 and g++.

```bash
cmake -S . -B build            # default GPU arch 120 (RTX 50-series)
cmake --build build -j4         # each nvcc job needs ~1-2 GB RAM; plain -j can run out of memory
# other GPUs: cmake -S . -B build -DCMAKE_CUDA_ARCHITECTURES=89   (RTX 40; 86 = RTX 30)
```

This produces `build/bend-model`. Run `ctest --test-dir build --output-on-failure` to check the pair force on your GPU.

## Run one clot

```bash
./run.sh examples/cylinder_R24_H32_seed1.xml
```

Only the XML is needed. The launcher copies it, runs the fixed 30-minute protocol, and indexes the VTK files for ParaView. Output goes to a **new** `runs/<input>_1800s/` folder under the directory you launch from. Existing output is never reused. Change the XML to change the initial clot; the XML generator is a separate step. For this study use the standard parameter set in the three example XMLs.

There is one platelet-pair force in the new executable. For historical comparisons, the [older implementation](https://github.com/1250fp/platelet-fibrin-transport/tree/20e8a7e6fd84b12f12c20a1381438b00a9c047c2/src/mechanics_3d) remains in Git. Do not use the new executable to label old clots as corrected.

## Input

An XML file containing `<settings>` (model parameters), `<nodes>` (fibrin node `x y z`), `<plts>` (platelet centres), `<links>` (node index pairs) and `<fixed>`. The clot shape comes only from the coordinates. The three files in `examples/` are cylinder clots (R = 24 µm, H = 32 µm, seeds 1–3) made with the companion generator `cylinder-xml-generator`, using Michael's "Standard" parameter set.

## Output

The solver writes three folders into the working directory, named after the run settings (`<kind>__domain_..._plt_count_..._filo_count_...`):
- `State__*/State_<t>.sta`: full-state snapshots.
- `Params__*/Param_<t>.sta`: per-snapshot text summaries (time, domain, node, platelet and edge data).
- `Animation__*/`: `.vtk` files for ParaView (`FibrinNetwork_NNNNN.vtk`, `PlateletNNNNN.vtk`, `PlateletConnNNNNN.vtk`).

`tools/make_vtk_series.py` (Python 3, standard library only) writes `.vtk.series` indexes so ParaView shows the real simulated times. The launcher runs it automatically after a successful simulation; to verify existing indexes:

```bash
python3 tools/make_vtk_series.py runs/<run_folder> --expected-final-time 1800
```

## Third-party code

- `src/src_ext_lib/pugixml/`: pugixml 1.9, MIT (c) Arseny Kapoulkine. See its `readme.txt`.
- `src/src_ext_lib/glm/`: GLM 0.9.9.5, MIT (c) G-Truc Creation. See `copying.txt`.
