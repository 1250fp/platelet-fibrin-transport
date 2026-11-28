# Running the native 3D clots on the lab PC (seed 1 first)

Use the **native 3D simulator** in [`src/mechanics_3d`](src/mechanics_3d/), not PlanarClot. The three cylinder XMLs (seeds 1, 2, 3) are already in `src/mechanics_3d/examples/`, so nothing needs to be regenerated or copied separately.

Everything below is typed in an **Ubuntu (WSL2)** terminal on the lab PC, not in PowerShell. Run the blocks in order.

## 0. Check the machine (every time)

```bash
nvidia-smi
```
Shows the GPU and what is running on it. The RTX 5080 should be listed. If another process is already using most of the GPU, someone else is running something: wait or ask.

```bash
nvcc --version
cmake --version
```
Show the installed CUDA compiler and CMake. You need **CUDA 12.8 or newer** (the RTX 5080, architecture `120`, is supported from 12.8) and **CMake 3.24 or newer**. If `nvcc` is "not found", the CUDA toolkit for WSL-Ubuntu is missing or not on the PATH (see step 0b).

## 0b. Install the tools (once, only if `nvcc` or `cmake` is "not found")

```bash
sudo apt update && sudo apt install -y git build-essential cmake python3 wget
```
Installs Git, the C++ compiler, CMake and Python. `sudo` runs as administrator (asks for your Linux password); `apt` is Ubuntu's app installer.

If `apt` gets stuck on "Connecting to archive.ubuntu.com", press `Ctrl+C` and try these, then rerun the line above:

```bash
echo 'Acquire::ForceIPv4 "true";' | sudo tee /etc/apt/apt.conf.d/99force-ipv4
```
Makes `apt` use IPv4 only; a hanging IPv6 connection is a common WSL cause.

To compare the default and Chilean mirrors before switching (changes nothing, saves nothing):

```bash
for m in archive.ubuntu.com cl.archive.ubuntu.com; do
  echo "== $m"
  curl -4 -o /dev/null -s -w "connect %{time_connect}s, speed %{speed_download} bytes/s\n" --max-time 30 http://$m/ubuntu/ls-lR.gz
done
```
Downloads the same large index file from each server for up to 30 s and prints the connection time and speed. Higher speed and lower connect time is better. Without `curl`, use `wget -4 -O /dev/null http://$m/ubuntu/ls-lR.gz` and read the speed at the end.

To see which mirror is active:
```bash
grep -rh "^URIs:\|^deb " /etc/apt/sources.list /etc/apt/sources.list.d/ 2>/dev/null
```

```bash
sudo sed -i 's|http://archive.ubuntu.com|http://cl.archive.ubuntu.com|g' /etc/apt/sources.list /etc/apt/sources.list.d/*.sources 2>/dev/null
```
Switches Ubuntu's package server to the Chilean mirror (same packages, closer server).

To go back to the default mirror (and optionally undo the IPv4 setting):
```bash
sudo sed -i 's|http://cl.archive.ubuntu.com|http://archive.ubuntu.com|g' /etc/apt/sources.list /etc/apt/sources.list.d/*.sources 2>/dev/null
sudo apt update
sudo rm /etc/apt/apt.conf.d/99force-ipv4
```
The first line swaps the Chilean server back to the default, the second refreshes the package list, the third removes the IPv4-only setting (skip it if you want to keep IPv4).

```bash
wget https://developer.download.nvidia.com/compute/cuda/repos/wsl-ubuntu/x86_64/cuda-keyring_1.1-1_all.deb
sudo dpkg -i cuda-keyring_1.1-1_all.deb
sudo apt update && sudo apt install -y cuda-toolkit-12-8
```
The first two lines make Ubuntu trust NVIDIA's package source; the third installs the CUDA 12.8 toolkit for WSL (a few GB). It contains `nvcc`, the GPU compiler, and **no** Linux driver: WSL uses the Windows driver, which is correct.

```bash
echo 'export PATH=/usr/local/cuda/bin:$PATH' >> ~/.bashrc && source ~/.bashrc
```
Adds the CUDA folder to the PATH (the list of places Linux looks for commands), now and in every new terminal.

```bash
nvcc --version
cmake --version
```
Check again: `nvcc` should say release 12.8 and CMake 3.24 or newer. If CMake is older (Ubuntu 22.04 ships 3.22):
```bash
sudo apt install -y pipx && pipx install cmake && pipx ensurepath
```
then close and reopen Ubuntu.

## 1. Get the code (once)

```bash
cd ~
```
Go to your Linux home folder, where the code will live.

```bash
git clone --branch unified-layout --single-branch https://github.com/1250fp/platelet-fibrin-transport.git
```
Downloads the main code branch (`unified-layout`) into a new folder `platelet-fibrin-transport`. `--single-branch` skips the other branches. This guide lives only on the `labaway` branch; read it on GitHub, it is not part of the downloaded code.

```bash
cd platelet-fibrin-transport/src/mechanics_3d
```
Enter the 3D simulator folder. All later commands assume you start here.

If the folder already exists from an earlier time, update it instead of cloning again:
```bash
cd ~/platelet-fibrin-transport && git pull && cd src/mechanics_3d
```

## 2. Build and test (once, or after the code changes)

```bash
cmake -S . -B build -DCMAKE_CUDA_ARCHITECTURES=120
```
Configures the build: `-S .` says the source (with `CMakeLists.txt`) is the current folder, `-B build` puts the compiled files in a `build/` subfolder, and `120` compiles for the RTX 50-series GPU. Nothing is compiled yet.

```bash
cmake --build build -j4
```
Compiles the solver into `build/bend-model`. `-j4` compiles four files at once; more can run out of memory. Takes a few minutes.

```bash
ctest --test-dir build --output-on-failure
```
Runs the GPU test of the platelet–platelet force (the corrected `powf(2.0f, 1.0f/6.0f)` contact law). It must say **100% tests passed** before you run a clot. If it fails, stop and send the output.

## 3. Run seed 1

```bash
solver="$PWD"
```
Remembers the simulator folder in a variable called `solver`, so later commands can find `run.sh` and the XMLs from anywhere.

```bash
mkdir -p /mnt/e/clot-reruns && cd /mnt/e/clot-reruns
```
Creates (if needed) and enters the results folder on drive **E:** (`/mnt/e` is how WSL sees `E:\`). Results will appear in `E:\clot-reruns\runs\`. If the PC has no E: drive, use `~/clot-reruns` instead in both places.

```bash
nohup "$solver/run.sh" "$solver/examples/cylinder_R24_H32_seed1.xml" > seed1.out 2>&1 &
```
Starts seed 1 in the background:
- `run.sh` copies the XML into a **new** folder `runs/cylinder_R24_H32_seed1_1800s/`, runs 1800 simulated seconds (30 min of model time) and then writes the ParaView `.vtk.series` index. It refuses to start if that folder already exists, so old results are never overwritten.
- `nohup ... &` keeps the run going if the terminal or SSH connection closes, and gives the prompt back immediately.
- `> seed1.out 2>&1` saves the launcher messages in `seed1.out`.

The solver cannot resume an interrupted clot: keep the PC on and awake until it finishes.

## 4. Check on it

```bash
tail -f /mnt/e/clot-reruns/runs/cylinder_R24_H32_seed1_1800s/execution.log
```
Follows the solver log live. Press `Ctrl+C` to stop watching (the run keeps going).

```bash
nvidia-smi
```
`bend-model` should appear in the process list while it runs.

```bash
cat /mnt/e/clot-reruns/runs/cylinder_R24_H32_seed1_1800s/exit_code.txt
```
Appears when the solver ends. `0` means success; anything else means it failed, see `execution.log`. `seed1.out` should end with the `.vtk.series` indexing messages.

Write down how long seed 1 took before deciding whether to chain seeds 2 and 3 in one session (do not keep the 5080 busy for more than about a day).

## 5. Make the results readable from home

```bash
cp -r /mnt/e/clot-reruns/runs/cylinder_R24_H32_seed1_1800s "/mnt/c/Users/<lab user>/OneDrive - Universidad de Concepción/clot-data/3d_new_pair_force/"
```
Copies the finished run folder into the synced OneDrive `clot-data` folder (replace `<lab user>` with the lab's Windows user name; create `3d_new_pair_force` first if needed). Keep these runs apart from the old 3D clots: they use the corrected platelet–platelet force.

## Later: seeds 2 and 3

Same as step 3, from `/mnt/e/clot-reruns` with `solver` set, changing the number:
```bash
nohup "$solver/run.sh" "$solver/examples/cylinder_R24_H32_seed2.xml" > seed2.out 2>&1 &
```

## Note: missing tools

If the build tools are missing: `sudo apt update && sudo apt install -y git build-essential cmake python3`. Install the CUDA toolkit from NVIDIA's **WSL-Ubuntu** package (not the regular Linux one, and no driver inside Linux; the Windows driver is used), then add `export PATH=/usr/local/cuda/bin:$PATH` to `~/.bashrc`.
