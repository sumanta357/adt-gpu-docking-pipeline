# AutoDock-GPU Docking Pipeline

A Bash pipeline for preparing receptors and ligand structures, calculating AutoGrid maps, running batch docking with AutoDock-GPU, and collecting/ranking poses. It accepts a CSV of compound IDs and SMILES and supports automatic grid setup from a protein–ligand complex or manual grid settings.

> **Platform:** Linux is the target environment. AutoDock-GPU requires a compatible NVIDIA GPU/CUDA setup. The script's current executable paths are machine-specific; configure them on your computer as described below before running.

## Dependencies and installation

Install the following software. The links go to the project's official download or installation documentation. Some scientific tools are distributed as archives or source code rather than as one-click installers; follow their official Linux instructions and keep track of where you install them.

| Dependency | Purpose | Official installation/download |
|---|---|---|
| Bash | Runs the pipeline | Usually included with Linux. [GNU Bash](https://www.gnu.org/software/bash/) |
| Python 3 | Script's helper routines | [Python downloads](https://www.python.org/downloads/) or your Linux distribution's package manager |
| NumPy | Used for redocking RMSD calculations | [NumPy installation guide](https://numpy.org/install/) (the script attempts `python3 -m pip install --user numpy` if missing) |
| Open Babel (`obabel`) | Converts and generates ligand structures | [Open Babel installation guide](https://openbabel.org/docs/Installation/install.html) |
| MGLTools / AutoDockTools | Provides `pythonsh`, `prepare_receptor4.py`, and `prepare_ligand4.py` | [MGLTools downloads](https://ccsb.scripps.edu/mgltools/downloads/) |
| AutoDock4 / AutoGrid4 | Provides the `autogrid4` executable used to build maps | [AutoDock downloads](https://autodock.scripps.edu/download-autodock4/) |
| AutoDock-GPU | Performs GPU docking | [AutoDock-GPU GitHub repository and build instructions](https://github.com/ccsb-scripps/AutoDock-GPU) |
| `realpath`, `timeout` | Path resolution and command time limits | Usually included in GNU/Linux core utilities. [GNU Coreutils](https://www.gnu.org/software/coreutils/) |
| NVIDIA driver and CUDA-compatible runtime | Runs AutoDock-GPU on an NVIDIA GPU | Follow the [NVIDIA CUDA installation guide](https://docs.nvidia.com/cuda/cuda-installation-guide-linux/) and the requirements for your AutoDock-GPU build |

### Ubuntu/Debian system packages

These commands install common system dependencies. They do **not** install MGLTools, AutoGrid4, or AutoDock-GPU; install those from their official links above. Package names and availability can vary by distribution/version.

```bash
sudo apt update
sudo apt install -y bash git python3 python3-pip python3-numpy openbabel coreutils
```

If NumPy was not installed with the system package, install it for your user with:

```bash
python3 -m pip install --user numpy
```

Do not use `sudo pip`. If your Linux distribution prevents user-level pip installs in its system Python, use the distribution package (`python3-numpy`) or a virtual environment as recommended by that distribution.

### Check that commands are available

After installation, open a new terminal and check the commands used by the pipeline:

```bash
command -v bash python3 obabel realpath timeout
python3 --version
obabel -V
python3 -c 'import numpy; print(numpy.__version__)'
```

The `command -v` command should print a path for each required command. `stdbuf` is optional; the script uses it only to stream docking output more smoothly when it is available.

## Install the pipeline

Clone the repository and make the script executable:

```bash
git clone https://github.com/sumanta357/adt-gpu-docking-pipeline.git
cd adt-gpu-docking-pipeline
chmod +x autodock_gpu_pipeline.sh
```

No separate package installation is needed for the pipeline itself. NumPy is the only external Python package imported by the script.

## Configure the software paths in the script

The script currently has example paths tied to its author's machine. You **must replace** them with paths on your own system before running. Open `autodock_gpu_pipeline.sh` in a text editor and edit the **Path Settings** section near the top (currently lines 27–31):

```bash
export MGLT="/path/to/MGLToolsPckgs/AutoDockTools/Utilities24"
export autogrid4="/path/to/autogrid4"
export pthnsh="/path/to/mgltools/bin"
AUTODOCK_GPU="/path/to/AutoDock-GPU/bin/autodock_gpu_256wi"
```

Each value must point to the location expected by the script:

- `MGLT`: the **directory** containing `prepare_receptor4.py` and `prepare_ligand4.py`.
- `pthnsh`: the **directory** containing the MGLTools executable `pythonsh`.
- `autogrid4`: the full path to the AutoGrid4 executable file.
- `AUTODOCK_GPU`: the full path to the AutoDock-GPU executable you built or downloaded. The checked-in value names `autodock_gpu_256wi`; use the actual executable supplied by your build.

### Find the actual paths on your computer

If you know where you extracted or installed a tool, search that directory. For example, replace `/where/you/installed` with the parent directory where you installed it:

```bash
find /where/you/installed -type f \( -name pythonsh -o -name prepare_receptor4.py -o -name prepare_ligand4.py -o -name autogrid4 -o -name 'autodock_gpu*' \) -print
```

If a command is already on `PATH`, ask the shell for its resolved location:

```bash
command -v autogrid4
command -v obabel
```

For example, if the search prints `/opt/mgltools/bin/pythonsh`, set `pthnsh` to `/opt/mgltools/bin` (the containing directory), **not** to the `pythonsh` file. If it prints `/opt/mgltools/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_receptor4.py`, set `MGLT` to `/opt/mgltools/MGLToolsPckgs/AutoDockTools/Utilities24` (the containing directory). For `autogrid4` and AutoDock-GPU, use the full executable file path.

You can confirm the files exist after editing the variables:

```bash
ls -l \
  "/path/to/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_receptor4.py" \
  "/path/to/MGLToolsPckgs/AutoDockTools/Utilities24/prepare_ligand4.py" \
  "/path/to/mgltools/bin/pythonsh" \
  "/path/to/autogrid4" \
  "/path/to/AutoDock-GPU/bin/autodock_gpu_256wi"
```

Replace the example paths above with the values you set. The script checks for these files on startup and reports a missing file if a path is wrong. The executable files must also be runnable by your account. Test AutoDock-GPU and verify its GPU/CUDA compatibility using the instructions for your build before processing a large input.

## Optional: put the pipeline command on `PATH`

You can run the script from its repository directory as `./autodock_gpu_pipeline.sh`; adding it to `PATH` is optional. To create a short command for your current user:

```bash
mkdir -p "$HOME/.local/bin"
ln -sf "$PWD/autodock_gpu_pipeline.sh" "$HOME/.local/bin/adt-gpu-docking"
```

If `$HOME/.local/bin` is not already on your `PATH`, add this line to `~/.bashrc` and open a new terminal (or run `source ~/.bashrc`):

```bash
export PATH="$HOME/.local/bin:$PATH"
```

This only makes the pipeline easier to launch. It does **not** set the MGLTools, AutoGrid4, or AutoDock-GPU paths; edit the script settings as explained above regardless.

## Input CSV

Prepare a comma-separated file with a compound identifier in the first column and a SMILES string in the second. A header is optional; common headers such as `Compound_ID,SMILES` are recognized.

```csv
Compound_ID,SMILES
compound_001,CCO
compound_002,c1ccccc1
```

Keep the first two columns as `Compound_ID,SMILES`. IDs are sanitized for use as directory/file names, duplicate IDs are skipped, and the original CSV is not modified.

## Run

Run from a writable working directory. The pipeline creates maps, logs, intermediate files, and results relative to the **current directory**.

```bash
./autodock_gpu_pipeline.sh
```

If you configured the optional short command, you can instead run:

```bash
adt-gpu-docking
```

The script interactively asks you to:

1. Choose a grid mode:
   - **Automatic:** provide a protein–ligand complex PDB and the ligand residue name. The script extracts the receptor and ligand and calculates the grid from the ligand. It can optionally run a co-crystal redocking check.
   - **Manual:** provide a receptor PDB or PDBQT, grid size (grid points or Ångströms), and grid center (`x,y,z`).
2. Provide the input CSV path.
3. Set `ga_run` (`nrun`), an integer from 20 to 1000.
4. Choose whether to resume if an existing results file is present.

Enter file paths as absolute paths or paths relative to the directory from which you launched the script. Paths containing spaces are supported when entered at the prompts.

## Results

Results are written under `result_csv/` in the current working directory:

- `best_docking_results.csv` — poses and docking results for each successful compound.
- `ranked_best_per_compound.csv` — best pose per compound, sorted by binding energy.
- `run_parameters.txt` — run settings and available version/path information.
- `error.log` and `failed_compounds.txt` — errors and failed compound IDs.

Shared AutoGrid maps are stored in `maps/`. If automatic redocking is selected, validation output is stored in `redocking/`. By default, per-ligand intermediate directories are removed after processing; set `KEEP_INTERMEDIATE_FILES=true` in the script to retain them.

## Configuration notes

Additional settings near the top of `autodock_gpu_pipeline.sh` control grid spacing, ligand protonation pH, number of poses retained, AutoDock-GPU search parameters, GPU device selection, and whether docking output is streamed. Review the comments beside each setting before changing it. For example, set `GPU_DEVNUM` to a device number if you need to select a specific GPU; AutoDock-GPU device numbering in this script is 1-based.

## Troubleshooting

- **Required file not found:** check that the path variables point to the correct files/directories and that the names match the actual installation. Re-run the `find` commands above if needed.
- **Command not installed or not in `PATH`:** install the missing command or add its installation directory to your shell's `PATH`; verify using `command -v <command>`.
- **NumPy install fails:** install the distribution package (for Ubuntu/Debian, `sudo apt install python3-numpy`) or use an appropriate virtual environment. Avoid `sudo pip`.
- **AutoDock-GPU cannot use a GPU:** check the GPU driver, CUDA/runtime compatibility, visibility of the GPU, and AutoDock-GPU build instructions. Set `GPU_DEVNUM` in the script if selecting a device is necessary.
- **AutoGrid or docking errors:** inspect `result_csv/error.log`, `result_csv/run_parameters.txt`, `maps/rec.glg`, and the per-run `autodock_gpu.stdout` output where available.
