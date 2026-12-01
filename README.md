# AutoDock-GPU Docking Pipeline

A Bash pipeline for preparing receptors and ligand structures, calculating AutoGrid maps, running batch docking with AutoDock-GPU, and collecting/ranking poses. It supports an automatically calculated grid from a protein–ligand complex or a manually specified grid box.

> **Status and versioning:** This repository currently contains a single pipeline script and does not declare a separate pipeline release/version or provide a tagged release. The script's configured paths refer to **MGLTools 1.5.7** and **AutoDock-GPU 1.5.3**; verify these against the versions you actually install. The Open Babel version is recorded in `result_csv/run_parameters.txt` when a run starts.

## Requirements

This script targets Linux and requires:

- Bash
- Python 3 and NumPy (the script checks for NumPy and attempts a user-level `pip` install if it is missing)
- Open Babel (`obabel`)
- MGLTools / AutoDockTools, including `pythonsh`, `prepare_receptor4.py`, and `prepare_ligand4.py`
- AutoGrid4 (`autogrid4`)
- AutoDock-GPU, built for a compatible NVIDIA GPU/CUDA environment
- `realpath` and `timeout` (usually provided by standard Linux utilities); `stdbuf` is optional

Install these tools using their official project instructions and your system's package manager where appropriate. Ensure the AutoDock-GPU binary can run on the machine and access the intended GPU before starting a batch run.

## Install the pipeline

Clone the repository and make the script executable:

```bash
git clone https://github.com/sumanta357/adt-gpu-docking-pipeline.git
cd adt-gpu-docking-pipeline
chmod +x autodock_gpu_pipeline.sh
```

No Python package installation is required for the pipeline itself. NumPy is the only Python package imported by the script; it may be installed automatically on first run if it is missing and `pip` can install user packages.

## Configure installation paths

Before running, edit the **Path Settings** near the beginning of `autodock_gpu_pipeline.sh` (currently lines 27–31). The repository's checked-in values are machine-specific and will not work on most systems. Replace them with the paths on your machine:

```bash
export MGLT="/path/to/MGLToolsPckgs/AutoDockTools/Utilities24"
export autogrid4="/path/to/autogrid4"
export pthnsh="/path/to/mgltools/bin"
AUTODOCK_GPU="/path/to/AutoDock-GPU/bin/autodock_gpu_256wi"
```

Use the directory containing `pythonsh` for `pthnsh`, and the directory containing the AutoDockTools utility scripts for `MGLT`. The script expects these files to exist:

- `$MGLT/prepare_receptor4.py`
- `$MGLT/prepare_ligand4.py`
- `$pthnsh/pythonsh`
- `$autogrid4`
- `$AUTODOCK_GPU`

The script checks those locations at startup and stops with an error if a required file is missing. Also ensure `python3`, `obabel`, `realpath`, and `timeout` are available through your shell's `PATH`:

```bash
command -v python3 obabel realpath timeout
```

You can check the selected executables and versions with commands such as `obabel -V`, `python3 --version`, and `"/path/to/AutoDock-GPU/bin/autodock_gpu_256wi" --help`.

### Make the pipeline command available on `PATH` (optional)

The pipeline does not need to be on `PATH` if you run it using its full or relative path. To invoke it by a short command, install or link it into a directory on `PATH`. For example, from the cloned repository:

```bash
mkdir -p "$HOME/.local/bin"
ln -sf "$PWD/autodock_gpu_pipeline.sh" "$HOME/.local/bin/adt-gpu-docking"
```

Add `~/.local/bin` to your `PATH` if it is not already present. For Bash, add this line to `~/.bashrc`, then reload it or open a new terminal:

```bash
export PATH="$HOME/.local/bin:$PATH"
```

This step only makes the pipeline command easier to launch. It does **not** configure the AutoDockTools, AutoGrid4, or AutoDock-GPU paths; those must still be set in the script as described above.

## Input CSV

Prepare a comma-separated file with a compound identifier and a SMILES string for each ligand. A header is optional; the script recognizes common headers such as `Compound_ID,SMILES` or `Compound_ID,SMI`.

```csv
Compound_ID,SMILES
compound_001,CCO
compound_002,c1ccccc1
```

Keep the CSV to two leading columns (`Compound_ID,SMILES`). IDs are sanitized for use as directory/file names, and duplicate IDs are skipped. The script does not modify the source CSV.

## Run

From the repository directory, start the interactive pipeline:

```bash
./autodock_gpu_pipeline.sh
```

If you added the optional `PATH` command above, you can instead run:

```bash
adt-gpu-docking
```

The script prompts you to:

1. Choose a grid mode:
   - **Automatic:** provide a complex PDB file and ligand residue name. The script extracts the receptor and ligand and calculates the grid from the ligand. It can optionally run a co-crystal redocking validation.
   - **Manual:** provide a receptor PDB or PDBQT, grid size (grid points or Ångströms), and grid center (`x,y,z`).
2. Provide the input CSV path.
3. Set `ga_run` (`nrun`), an integer from 20 to 1000.
4. Choose whether to resume if an existing results file is present.

Run from a writable working directory: the pipeline creates its maps, logs, intermediate files, and results relative to the **current directory**. If an input path contains spaces, enter it as a normal path at the prompt.

## Results

Results are written under `result_csv/` in the current working directory:

- `best_docking_results.csv` — poses and docking results for each successful compound
- `ranked_best_per_compound.csv` — best pose per compound, sorted by binding energy
- `run_parameters.txt` — run settings and available version/path information
- `error.log` and `failed_compounds.txt` — errors and failed compound IDs

The shared AutoGrid maps are stored in `maps/`. If automatic redocking is selected, validation output is stored in `redocking/`. By default, per-ligand intermediate directories are removed after successful processing; set `KEEP_INTERMEDIATE_FILES=true` in the script to keep them.

## Configuration notes

Additional settings such as grid spacing, ligand protonation pH, number of poses retained, AutoDock-GPU search parameters, GPU device selection, and whether to stream docking output are configurable near the top of the script under **User-tunable settings**. Review these settings and your receptor/grid choices before running a production docking job.

## Troubleshooting

- **Required file not found:** correct the installation paths in the script and confirm that the named files exist and are executable where applicable.
- **Command not installed or not in PATH:** install the missing command or add its location to your shell `PATH`.
- **AutoDock-GPU cannot use a GPU:** check the binary's build, CUDA/runtime compatibility, GPU visibility, and (if needed) configure `GPU_DEVNUM` in the script.
- **AutoGrid or docking errors:** inspect `result_csv/error.log`, `result_csv/run_parameters.txt`, `maps/rec.glg`, and the per-run `autodock_gpu.stdout` output where available.
