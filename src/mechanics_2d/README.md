# PlanarClot

PlanarClot simulates platelet-driven fibrin contraction in **independently generated 2D slabs**. It does not slice or project the native 3D clots. The native simulator lives alongside it in [mechanics_3d](../mechanics_3d/).

Generate **one independent stack per command** using the study's slab populations, seed blocks, traction conditions and snapshot schedule. The only change to the intended mechanics relative to the paper cohort is the corrected platelet–platelet contact described below.

On Windows with an NVIDIA GPU, run these commands from `src/mechanics_2d/`. Install the dependencies once:

```powershell
py -m pip install -r requirements.txt
py -m planarclot --m 8 --rep 1 --f0 2.233
```

The example is also the default. `--out PATH` is optional (default: `runs_corrected`). No config file, solver profile, or manually assigned seeds. Use the same command to resume or skip finished slabs. Use a fresh output directory for new code; the program refuses to mix incompatible or historical archives.

### Production or diagnostic?

The usual command runs **production**: it skips the unused Python per-step report. For **diagnostic** mode, add one flag:

```powershell
py -m planarclot --m 8 --rep 1 --f0 2.233 --diagnostics
```

Diagnostic mode builds the full report after every accepted outer step. At each saved frame after the initial one, it prints the maximum cohesive degree, largest node/platelet displacement in a substep, and total internal substeps **since the previous frame**. Its default output folder is `runs_diagnostic`; the console summary is not an extra trajectory field. In Python, direct calls to `integrate_interval_cuda` still return the full `StepDiagnostics` object by default.

Both modes use the same force laws, drag, GPU kernels, adaptive substeps, stopping rules, saved frames and NPZ fields. The cohesive-degree limit used to accept links remains enforced in production. Switching the flag does not replay a completed slab or old checkpoint intervals; use a separate folder for a fresh comparison. Finish checkpoints made by the previous branch with their original version.

Every stack runs for **30 minutes of model time** (68 saved frames per slab). There is no duration setting on the command line.

| Slabs (m) | Thickness | Platelets per slab | Replicas | Traction (nN) |
|---|---|---|---|---|
| 4 | 8 µm | 14 | 1–3 | 2.233 |
| 8 | 4 µm | 9 | 1–6 | 0, 2.233, 4.466 |
| 16 | 2 µm | 6 | 1–3 | 2.233 |

At fixed m and replica, changing traction reuses the same initial geometry and arm counts. Thickness and element counts are derived, not extra choices. [The runner](planarclot/mechanical_runner.py) contains the study design, seed rule and snapshot schedule; [the configuration](planarclot/config.py) lists the physical constants in µm, nN and s.

The production integrator is CUDA: 1 ms outer steps, adaptive substeps, independent Gaussian increments, full force per attached arm, and permanent cohesive links. The regular snapshot interval is set by `output_interval_s` in [the configuration](planarclot/config.py) (30 s for the paper). The initial and final frames, the early study times (1, 2, 5, 10, 15, 20 and 45 s), and the 300 s restart points are retained even if the regular interval changes. [Reading one slab archive](TUTORIAL.md).

**Historical results:** new runs use the published platelet-pair force with zero at 1.81209 µm, energy 16 nN·µm and cutoff 2.26 µm. The original paper's planar runs had a 2.034 µm force zero and energy 4 nN·µm. Do not pool the two or continue an old checkpoint. The [former configurable implementation](https://github.com/1250fp/platelet-fibrin-2d-core/tree/cc0f7c6d4fd003372d59af7e48942dcc36e45c2e) is preserved in Git.

**Migration:** this component is the renamed [standalone generator at its migration commit](https://github.com/1250fp/platelet-fibrin-2d-core/tree/2c7bb112fccc1bb3df33f6095b1d084c14e52d96). The move did not change the mechanics or archive format. Checkpoints verify the source hash: finish pre-move runs with the version that created them, and use a fresh output folder for PlanarClot runs.

Developer checks (CPU reference plus GPU mechanics and restart):

```powershell
$env:TEST_CUDA = '1'
py -m unittest discover -s tests -v
```
