# Native 3D solver · Linux x86-64, CUDA SM 12.0

Use the [launcher](../../README.md) to run one cylinder XML. This is the corrected **new-run** program, not the executable that generated the historical clots. It runs 1,800 seconds of model evolution with a 0.001-second step. With the study parameters, the platelet-pair force crosses zero at 1.81209 µm, its energy scale is 16 nN·µm, and its cutoff is 2.26 µm.

**Source:** [immutable source used for this build](https://github.com/1250fp/platelet-fibrin-transport/tree/080c6020c39d076c705935a4207a78ef138c0349/src/mechanics_3d), Git tree `354b552522bb0bf65a79969524e9f53e65f4f81c`. Built from a clean source export on Ubuntu 24.04 x86-64 with nvcc 12.9.86 and GCC 13.3.0. CMake settings: `CMAKE_BUILD_TYPE=Release`, `CMAKE_CUDA_ARCHITECTURES=120`, `CMAKE_SKIP_RPATH=ON`.

**Runtime:** `libcudart.so.12` is NVIDIA CUDA Runtime 12.9.79 from the [CUDA 12.9.1 redistribution manifest](https://developer.download.nvidia.com/compute/cuda/redist/redistrib_12.9.1.json). It is included for use with this application under the [NVIDIA license](LICENSE-NVIDIA.txt), not the simulator's MIT license. The GPU driver is not included. `SHA256SUMS` covers both binary files.

**Verification:** On an RTX 5060 under WSL2/Ubuntu 24.04, the production platelet-pair force passed its GPU test at eight distances. In a fresh ZIP extraction with no local build, the launcher ran seed 1 using the bundled runtime and wrote the first state and ParaView output. This was a startup test, not a full 30-minute run. The RTX 5080 uses the same GPU target but was not tested here.
