#!/bin/bash
# ============================================================
# AutoDock4 GPU Docking Pipeline (patched)
#
# Changes vs. the original:
#   - Grid box/NPTS logic is the ORIGINAL one (see GRID_SPACING / NPTS_SPACING)
#   - Option 1 reads the complex PDB as plain text (Biopython silently dropped
#     atoms whose names repeat inside a residue, e.g. a ligand with atoms N,N,N,C,C,...)
#   - Maps are computed ONCE (all common ligand types) and reused
#   - Pose extraction reads poses straight from the DLG (DOCKED: blocks)
#   - SMILES are no longer mangled by xargs; CSV parsing is robust
#     (BOM, CRLF, missing trailing newline, extra columns, stdin theft)
#   - Compound IDs are sanitized, duplicates are skipped
#   - Option 1: first model only, altloc A only, one ligand copy
#     box = pocket-script method (centroid centre, (max-min)+10 A,
#     ceil(size/spacing)), optional redocking check
#   - Option 2: input validation, Å or grid-point input, warnings
#   - Metal ions get explicit charges after prepare_receptor4
#   - Resume support, parameter/version log, extraction errors are fatal
# ============================================================

set -o pipefail

# ============================================================
# === Path Settings
# ============================================================
export MGLT="/home/sumanta.kumar@sapt.local/test/mgltools_x86_64Linux2_1.5.7/MGLToolsPckgs/AutoDockTools/Utilities24"
export autogrid4="/home/sumanta.kumar@sapt.local/anaconda3/bin/autogrid4"
export pthnsh="/home/sumanta.kumar@sapt.local/test/mgltools_x86_64Linux2_1.5.7/bin"

AUTODOCK_GPU="/home/apps/AutoDock-GPU-1.5.3/bin/autodock_gpu_256wi"

# ============================================================
# === User-tunable settings
# ============================================================
KEEP_INTERMEDIATE_FILES=false #true/false

# --- Grid box: exactly as in the original script ---------------------------
# NPTS = ceil((ligand extent + BOX_PADDING) / NPTS_SPACING)
# GPF  : spacing GRID_SPACING   (so the real box is ~7.5% larger than the
#        padded extent: 0.403/0.375). Do NOT make these equal unless you want
#        a different (smaller) box than your earlier good runs.
GRID_SPACING=0.375       # spacing written into the GPF
NPTS_SPACING=0.375       # spacing used to convert box size (A) -> NPTS
BOX_PADDING=10           # Option 1: added to ligand extent (total, A) - original method
MAX_NPTS=254             # AutoDock-GPU limit is 256 grid points per axis (npts+1)

TOP_N=5                  # poses kept per compound
LIGAND_PH=7.4            # protonation pH for ligands (obabel -p)
OBABEL_TIMEOUT=300       # seconds allowed for 3D generation per ligand

# Ligand atom types the shared maps are built for. Ligands containing any
# other type are rejected (logged to error.log).
GRID_LIGAND_TYPES="A C HD N NA OA SA F Cl Br I P S"

# Option 1: HETATM residues to KEEP in the receptor (everything else that is
# HETATM - ligand, waters, PEG, sulfate, cofactors - is removed).
# Add cofactors or modified residues here if needed (e.g. "MG ZN MSE ATP").
KEEP_HET_RESNAMES="MG ZN MN CA FE"

# Option 1 receptor content. true = original behaviour: only the ligand residue(s)
# are removed; every other residue (ions, cofactors, ...) stays in the receptor
# (waters are stripped later by prepare_receptor4). false = strict cleanup:
# only HETATM residues listed in KEEP_HET_RESNAMES are kept.
KEEP_OTHER_HETATM=true

# Set explicit +2.0 charges on Mg/Zn/Mn/Ca/Fe after prepare_receptor4.
# false = original behaviour (metals keep whatever prepare_receptor4 gave them,
# i.e. 0.000 when it prints "no Gasteiger parameters").
SET_METAL_CHARGES=false

# AutoDock-GPU search settings
NEV=3000000
NGEN=100000
LSIT=600
PSIZE=600
MRAT=1
# Leave empty to use AutoDock-GPU's own defaults (what the original script
# effectively did: heuristics ON, which sets the number of evaluations from the
# ligand's torsions and overrides NEV; autostop at its default).
# Set 0/1 only if you want to force them.
HEURISTICS=""
AUTOSTOP=""
GPU_DEVNUM=""            # e.g. 1 to pin a GPU (AutoDock-GPU numbering is 1-based)
SHOW_DOCKING_OUTPUT=true # true = stream live AutoDock-GPU output to the terminal (always saved to autodock_gpu.stdout)

ROOT_DIR="$(pwd -P)"

# ============================================================
# === Helpers
# ============================================================

trim() {
    local s="$1"
    s="${s#"${s%%[![:space:]]*}"}"
    s="${s%"${s##*[![:space:]]}"}"
    printf '%s' "$s"
}

# "10 10 10" / "10, 10, 10" / "10,10,10" -> "10,10,10"
clean_triplet() {
    printf '%s' "$1" | tr -s ' ,\t' ',' | sed 's/^,//; s/,$//'
}

NUM='-?[0-9]+(\.[0-9]+)?'
is_triplet() { [[ "$1" =~ ^$NUM,$NUM,$NUM$ ]]; }

# $1="x,y,z"  $2=points|angstrom  -> NPTS (points used as typed; A converted), capped at MAX_NPTS
normalize_grid_size() {
    python3 - "$1" "$2" "$GRID_SPACING" "$MAX_NPTS" <<'PY'
import sys, math
vals, unit, spacing, maxn = sys.argv[1:]
spacing = float(spacing); maxn = int(maxn)
out = []
for x in vals.split(","):
    x = float(x)
    if unit == "angstrom":
        n = int(math.ceil(x / spacing))
        if n % 2:
            n += 1
    else:
        n = int(x)                       # grid points are used exactly as typed
    if n > maxn:
        print(f"WARNING: grid axis capped at {maxn} points", file=sys.stderr)
        n = maxn
    out.append(max(n, 2))
print(",".join(map(str, out)))
PY
}

# Give metal ions explicit charges (Gasteiger gives them nonsense).
# Edit the dictionary if you need e.g. Fe3+ -> 3.0
fix_metal_charges() {
    python3 - "$1" <<'PY'
import sys
path = sys.argv[1]
charges = {"MG": 2.0, "ZN": 2.0, "MN": 2.0, "CA": 2.0, "FE": 2.0}
out, changed = [], []
for l in open(path).read().splitlines():
    if l.startswith(("ATOM", "HETATM")) and len(l) >= 79:
        t = l[77:79].strip().upper()
        if t in charges:
            l = l[:70] + f"{charges[t]:6.3f}" + l[76:]
            changed.append(f"{l[17:20].strip()}{l[22:26].strip()} ({t}) -> {charges[t]:+.1f}")
    out.append(l)
open(path, "w").write("\n".join(out) + "\n")
if changed:
    print("Metal charges set: " + "; ".join(changed))
else:
    print("No metal ions found in receptor PDBQT (no charge changes made)")
PY
}

# Verify all ligand atom types exist in the shared maps
check_ligand_types() {
    local f="$1" t
    while read -r t; do
        if [[ " $GRID_LIGAND_TYPES " != *" $t "* ]]; then
            echo "ERROR: ligand atom type '$t' in $f not covered by grid maps" >> "$ERROR_LOG"
            return 1
        fi
    done < <(grep -E '^(ATOM|HETATM)' "$f" | cut -c78-79 | tr -d ' ' | sort -u)
    return 0
}

write_result_header() {
    echo "Compound_ID,Rank,Run_Number,Cluster_Rank,Binding_Energy,Cluster_Size,Pose_File,Grid_Center,Grid_Size,Grid_Spacing" > "$1"
}

# ============================================================
# === Dependency Check
# ============================================================

echo "Checking Python dependencies..."

if ! python3 -c "import numpy" 2>/dev/null; then
    echo "Installing NumPy..."
    if ! python3 -m pip install --user numpy; then
        echo "ERROR: could not install NumPy"
        exit 1
    fi
    if ! python3 -c "import numpy" 2>/dev/null; then
        echo "ERROR: NumPy still not importable after install"
        exit 1
    fi
fi
echo "Python dependencies OK"

for cmd in python3 obabel realpath timeout; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "ERROR: $cmd is not installed or not in PATH"
        exit 1
    fi
done

for file in \
    "$MGLT/prepare_receptor4.py" \
    "$MGLT/prepare_ligand4.py" \
    "$pthnsh/pythonsh" \
    "$autogrid4" \
    "$AUTODOCK_GPU"; do

    if [[ ! -f "$file" ]]; then
        echo "ERROR: Required file not found: $file"
        exit 1
    fi
done

# Verify the AutoDock-GPU build knows the flags we pass
GPU_HELP="$("$AUTODOCK_GPU" --help 2>&1 < /dev/null)"
flags_to_check="--nev --ngen --lsit --psize --mrat --dlgoutput --xmloutput --nrun"
[[ -n "$HEURISTICS" ]] && flags_to_check+=" --heuristics"
[[ -n "$AUTOSTOP" ]]   && flags_to_check+=" --autostop"
for flag in $flags_to_check; do
    if ! grep -q -- "$flag" <<< "$GPU_HELP"; then
        echo "WARNING: AutoDock-GPU --help does not mention $flag (check your build)"
    fi
done

# ============================================================
# === Grid Mode Selection
# ============================================================

echo
echo "Choose grid box configuration mode:"
echo "1) Automatic (complex PDB + ligand residue)"
echo "2) Manual input"

read -rp "Enter choice [1 or 2]: " GRID_MODE

RUN_REDOCK="n"
CRYSTAL_LIG_PDB=""
RAW_REC_PDBQT=""

if [[ "$GRID_MODE" == "1" ]]; then

    read -rp "Enter full path to complex PDB file: " COMPLEX_PDB
    read -rp "Enter ligand residue name (e.g., LIG; several codes separated by space also work): " LIGAND_RES

    LIGAND_RES="$(trim "$LIGAND_RES")"

    if [[ -z "$LIGAND_RES" ]]; then
        echo "ERROR: ligand residue name is required."
        exit 1
    fi
    if [[ ! -f "$COMPLEX_PDB" ]]; then
        echo "ERROR: Complex PDB not found: $COMPLEX_PDB"
        exit 1
    fi

    COMPLEX_PDB="$(realpath "$COMPLEX_PDB")"
    RECEPTOR_PDB="$ROOT_DIR/rec.pdb"
    CRYSTAL_LIG_PDB="$ROOT_DIR/crystal_ligand.pdb"
    RAW_REC_PDBQT="$ROOT_DIR/rec.pdbqt"

    read -rp "Run redocking validation of the co-crystal ligand first? [y/N]: " RUN_REDOCK

    echo "Extracting receptor/ligand and calculating box..."

    GRID_INFO=$(python3 - "$COMPLEX_PDB" "$LIGAND_RES" \
        "$KEEP_HET_RESNAMES" "$RECEPTOR_PDB" "$CRYSTAL_LIG_PDB" \
        "$NPTS_SPACING" "$GRID_SPACING" "$BOX_PADDING" "$MAX_NPTS" "$KEEP_OTHER_HETATM" <<'PY'
import sys, math
from collections import Counter

(complex_pdb, lig_res, keep_het, rec_out, lig_out,
 npts_spacing, grid_spacing, padding, max_npts, keep_other) = sys.argv[1:]
npts_spacing = float(npts_spacing); grid_spacing = float(grid_spacing)
padding = float(padding); max_npts = int(max_npts)
keep_het = set(keep_het.split())
keep_other = (keep_other.strip().lower() == "true")
lig_codes = set(lig_res.split())

# ---------------------------------------------------------------------------
# The PDB is read as plain text on purpose. Biopython silently DROPS every atom
# whose name repeats inside one residue (e.g. a ligand whose atoms are all
# called N, C, O, S, H), which shrinks the pocket box to a few atoms.
# ---------------------------------------------------------------------------
entries = []                     # (model_ordinal, kind, line)
mcount = 0
cur_model = 0
for raw in open(complex_pdb):
    l = raw.rstrip("\r\n")
    if l.startswith("MODEL"):
        mcount += 1
        cur_model = mcount
    elif l.startswith(("ATOM", "HETATM")):
        entries.append((cur_model, "atom", l.ljust(80)))
    elif l.startswith("TER"):
        entries.append((cur_model, "ter", l))

first_model = 1 if mcount else 0
n_models = max(mcount, 1)
if n_models > 1:
    print(f"WARNING: {n_models} models in file - receptor/ligand files use the first model; "
          f"the box uses the ligand atoms of ALL models (original behaviour)", file=sys.stderr)

def resname(l): return l[17:20].strip()
def xyz(l):     return (float(l[30:38]), float(l[38:46]), float(l[46:54]))

# --- overview of every HETATM residue type (helps to pick the right code) ----
WATER = {"HOH", "WAT", "H2O", "DOD"}
het = {}
for m, k, l in entries:
    if k == "atom" and l.startswith("HETATM") and resname(l) not in WATER:
        d = het.setdefault(resname(l), {"xyz": [], "res": set()})
        d["xyz"].append(xyz(l))
        d["res"].add((l[21], l[22:27]))
print("HETATM residue types in file (all models):", file=sys.stderr)
for name, d in sorted(het.items(), key=lambda kv: -len(kv[1]["xyz"])):
    ext = [max(c[i] for c in d["xyz"]) - min(c[i] for c in d["xyz"]) for i in range(3)]
    mark = "  <-- selected" if name in lig_codes else ""
    print(f"    {name:<5} {len(d['xyz']):>4} atoms, {len(d['res'])} residue(s), extent "
          f"{ext[0]:.1f} x {ext[1]:.1f} x {ext[2]:.1f} A{mark}", file=sys.stderr)

# --- ligand atoms: EVERY atom of every residue with this name (any model/altloc)
lig_lines = [l for m, k, l in entries if k == "atom" and resname(l) in lig_codes]
if not lig_lines:
    sys.exit(f"ERROR: No ligand atoms found for residue name(s) '{lig_res}'.")

resids = sorted({(l[21], l[22:27].strip()) for l in lig_lines})
print(f"Ligand '{lig_res}': {len(lig_lines)} atoms in {len(resids)} residue(s) "
      f"{resids[:6]}{' ...' if len(resids) > 6 else ''}; models in file: {n_models}",
      file=sys.stderr)

dup = Counter((m, l[21], l[22:27], l[12:16].strip()) for m, k, l in entries
              if k == "atom" and resname(l) in lig_codes)
n_dup = sum(c - 1 for c in dup.values() if c > 1)
if n_dup:
    print(f"NOTE: {n_dup} ligand atoms share an atom name with another atom of the same "
          f"residue (e.g. '{max(dup.items(), key=lambda kv: kv[1])[0][3]}'). "
          f"All {len(lig_lines)} atoms are used for the box.", file=sys.stderr)

# --- receptor and ligand files (first model, altloc A/blank) ------------------
rec, lig = [], []
for m, k, l in entries:
    if m != first_model:
        continue
    if k == "ter":
        rec.append(l.rstrip())
        continue
    if l[16] not in (" ", "A"):
        continue
    clean = (l[:16] + " " + l[17:]).rstrip()
    res = resname(l)
    if res in lig_codes:
        lig.append(clean)
        continue
    if l.startswith("HETATM") and not (keep_other or res in keep_het):
        continue                       # strict mode drops waters / other HETATM
    rec.append(clean)                  # (waters are stripped later by prepare_receptor4)

open(rec_out, "w").write("\n".join(rec) + "\nEND\n")
open(lig_out, "w").write("\n".join(lig) + "\nEND\n")

# --- box: centroid centre, (max-min)+padding, ceil(size/spacing) -------------
pts = [xyz(l) for l in lig_lines]
n = len(pts)
center = [sum(p[i] for p in pts) / n for i in range(3)]
size = [max(p[i] for p in pts) - min(p[i] for p in pts) for i in range(3)]
npts = []
for s_ in size:
    v = int(math.ceil((s_ + padding) / npts_spacing))
    if v > max_npts:
        print(f"WARNING: box axis capped at {max_npts} points", file=sys.stderr)
        v = max_npts
    npts.append(v)

print(f"GRIDCENTER={center[0]:.3f},{center[1]:.3f},{center[2]:.3f}")
print(f"NPTS={npts[0]},{npts[1]},{npts[2]}")
print(f"LIG_EXTENT_A={size[0]:.1f},{size[1]:.1f},{size[2]:.1f}")
print(f"BOX_A={npts[0]*grid_spacing:.1f},{npts[1]*grid_spacing:.1f},{npts[2]*grid_spacing:.1f}")
PY
    ) || { echo "ERROR: receptor/ligand extraction failed."; exit 1; }

    GRIDCENTER=$(grep '^GRIDCENTER=' <<< "$GRID_INFO" | cut -d= -f2)
    NPTS=$(grep '^NPTS=' <<< "$GRID_INFO" | cut -d= -f2)
    BOX_A=$(grep '^BOX_A=' <<< "$GRID_INFO" | cut -d= -f2)
    LIG_EXTENT_A=$(grep '^LIG_EXTENT_A=' <<< "$GRID_INFO" | cut -d= -f2)

    if [[ -z "$GRIDCENTER" || -z "$NPTS" ]]; then
        echo "ERROR: could not determine grid center/size."
        exit 1
    fi
    echo "Ligand extent (A): $LIG_EXTENT_A   (x,y,z)"
    echo "Box edges (A)    : $BOX_A"

    if [[ ! -s "$RECEPTOR_PDB" ]]; then
        echo "ERROR: Receptor extraction failed."
        exit 1
    fi

    echo "Preparing receptor PDBQT..."
    if ! "$pthnsh/pythonsh" "$MGLT/prepare_receptor4.py" \
        -r "$RECEPTOR_PDB" \
        -o "$RAW_REC_PDBQT" \
        -A hydrogens \
        -U nphs_lps_waters < /dev/null; then
        echo "ERROR: Receptor preparation failed."
        exit 1
    fi

elif [[ "$GRID_MODE" == "2" ]]; then

    read -rp "Enter path to receptor file (PDB or PDBQT): " REC_INPUT_PATH

    if [[ ! -f "$REC_INPUT_PATH" ]]; then
        echo "ERROR: Receptor file not found: $REC_INPUT_PATH"
        exit 1
    fi
    REC_INPUT_PATH="$(realpath "$REC_INPUT_PATH")"

    echo "Enter grid size as:"
    echo "  1) grid points (NPTS)"
    echo "  2) Angstroms (converted to points using spacing $GRID_SPACING)"
    read -rp "Choice [1 or 2]: " SIZE_CHOICE
    case "$SIZE_CHOICE" in
        1) SIZE_UNIT="points" ;;
        2) SIZE_UNIT="angstrom" ;;
        *) echo "ERROR: invalid choice."; exit 1 ;;
    esac

    read -rp "Enter grid size (x,y,z): " NPTS_RAW
    read -rp "Enter grid center (x,y,z): " GRIDCENTER_RAW

    NPTS_RAW="$(clean_triplet "$NPTS_RAW")"
    GRIDCENTER="$(clean_triplet "$GRIDCENTER_RAW")"

    if ! is_triplet "$NPTS_RAW"; then
        echo "ERROR: grid size must be three numbers, e.g. 60,60,60"
        exit 1
    fi
    if ! is_triplet "$GRIDCENTER"; then
        echo "ERROR: grid center must be three numbers, e.g. 12.5,-3.2,40.1"
        exit 1
    fi

    NPTS="$(normalize_grid_size "$NPTS_RAW" "$SIZE_UNIT")" || exit 1

    EXT="${REC_INPUT_PATH##*.}"
    EXT="${EXT,,}"

    if [[ "$EXT" == "pdbqt" ]]; then

        RAW_REC_PDBQT="$REC_INPUT_PATH"
        echo "Using provided PDBQT receptor: $RAW_REC_PDBQT"

        n_atoms=$(grep -c -E '^(ATOM|HETATM)' "$RAW_REC_PDBQT")
        if [[ "$n_atoms" -eq 0 ]]; then
            echo "ERROR: no ATOM/HETATM records in $RAW_REC_PDBQT"
            exit 1
        fi
        if ! grep -E '^(ATOM|HETATM)' "$RAW_REC_PDBQT" | cut -c78-79 | tr -d ' ' | grep -qx 'HD'; then
            echo "WARNING: receptor PDBQT has no polar hydrogens (HD) - was it prepared with hydrogens?"
        fi

    else

        # Warn about things that usually should not be in a receptor
        extra_het=$(awk '/^HETATM/ {r=substr($0,18,3); gsub(/ /,"",r);
                         if (r!="HOH" && r!="WAT") c[r]=1}
                         END {for (k in c) printf "%s ", k}' "$REC_INPUT_PATH")
        if [[ -n "$extra_het" ]]; then
            echo "WARNING: receptor PDB contains HETATM residues: $extra_het"
            echo "         (a co-crystal ligand left here becomes part of the receptor)"
        fi
        if [[ "$(grep -c '^MODEL' "$REC_INPUT_PATH")" -gt 1 ]]; then
            echo "WARNING: receptor PDB has multiple MODEL records"
        fi

        echo "Preparing receptor PDBQT..."
        RAW_REC_PDBQT="$ROOT_DIR/$(basename "${REC_INPUT_PATH%.*}")_prepared.pdbqt"

        if ! "$pthnsh/pythonsh" "$MGLT/prepare_receptor4.py" \
            -r "$REC_INPUT_PATH" \
            -o "$RAW_REC_PDBQT" \
            -A hydrogens \
            -U nphs_lps_waters < /dev/null; then
            echo "ERROR: Receptor preparation failed."
            exit 1
        fi
        echo "Prepared receptor: $RAW_REC_PDBQT"
    fi

else
    echo "ERROR: Invalid grid mode."
    exit 1
fi

# ============================================================
# === Validate Receptor (+ metal charges)
# ============================================================

if [[ -z "$RAW_REC_PDBQT" || ! -s "$RAW_REC_PDBQT" ]]; then
    echo "ERROR: Receptor PDBQT missing or empty."
    exit 1
fi

# Work on a copy so a user-supplied PDBQT is never modified
REC_PDBQT_PATH="$ROOT_DIR/rec_final.pdbqt"
cp -f "$RAW_REC_PDBQT" "$REC_PDBQT_PATH" || { echo "ERROR: cannot copy receptor"; exit 1; }
if [[ "$SET_METAL_CHARGES" == "true" ]]; then
    fix_metal_charges "$REC_PDBQT_PATH"
else
    echo "Metal charges left as prepared by prepare_receptor4 (SET_METAL_CHARGES=false)"
fi

echo
echo "Receptor validated: $REC_PDBQT_PATH"
echo "Grid center : $GRIDCENTER"
echo "Grid size   : $NPTS  (GPF spacing $GRID_SPACING A; NPTS computed with $NPTS_SPACING A)"

# ============================================================
# === CSV & GA_RUN
# ============================================================

read -rp "Enter full path to input CSV file: " INPUT_CSV

if [[ ! -f "$INPUT_CSV" ]]; then
    echo "ERROR: Input CSV not found: $INPUT_CSV"
    exit 1
fi
INPUT_CSV="$(realpath "$INPUT_CSV")"

read -rp "Enter ga_run value (20-1000): " GA_RUN

if ! [[ "$GA_RUN" =~ ^[0-9]+$ && "$GA_RUN" -ge 20 && "$GA_RUN" -le 1000 ]]; then
    echo "ERROR: Invalid ga_run value."
    exit 1
fi

# Clean copy of the CSV: strip BOM and CR (original file is untouched)
CLEAN_CSV="$ROOT_DIR/.input_clean.csv"
sed -e '1s/^\xEF\xBB\xBF//' -e 's/\r$//' "$INPUT_CSV" > "$CLEAN_CSV"

# ============================================================
# === Output Setup
# ============================================================

RESULT_FOLDER="$ROOT_DIR/result_csv"
mkdir -p "$RESULT_FOLDER"

RESULT_FILE="$RESULT_FOLDER/best_docking_results.csv"
ERROR_LOG="$RESULT_FOLDER/error.log"
FAILED_LIST="$RESULT_FOLDER/failed_compounds.txt"
RUN_INFO="$RESULT_FOLDER/run_parameters.txt"
RESUME="n"

if [[ -s "$RESULT_FILE" && "$(wc -l < "$RESULT_FILE")" -gt 1 ]]; then
    read -rp "Existing results found. Resume (skip compounds already in CSV)? [y/N]: " RESUME
    if [[ ! "$RESUME" =~ ^[Yy]$ ]]; then
        ts="$(date +%Y%m%d_%H%M%S)"
        mv "$RESULT_FILE" "$RESULT_FILE.$ts.bak"
        echo "Previous results moved to $RESULT_FILE.$ts.bak"
        RESUME="n"
    else
        RESUME="y"
    fi
fi

if [[ "$RESUME" == "y" ]]; then
    echo "--- resumed $(date) ---" >> "$ERROR_LOG"
else
    : > "$ERROR_LOG"
    write_result_header "$RESULT_FILE"
fi
: > "$FAILED_LIST"

{
    echo "Date            : $(date)"
    echo "Host            : $(hostname)"
    echo "Resumed         : $RESUME"
    echo "Grid mode       : $GRID_MODE"
    echo "Receptor        : $REC_PDBQT_PATH"
    echo "Grid center     : $GRIDCENTER"
    echo "Grid npts       : $NPTS"
    echo "Grid spacing    : GPF $GRID_SPACING / NPTS calc $NPTS_SPACING"
    echo "Ligand types    : $GRID_LIGAND_TYPES"
    echo "Input CSV       : $INPUT_CSV"
    echo "ga_run (nrun)   : $GA_RUN"
    echo "nev/ngen/lsit   : $NEV / $NGEN / $LSIT"
    echo "psize/mrat      : $PSIZE / $MRAT"
    echo "heuristics/auto : ${HEURISTICS:-default} / ${AUTOSTOP:-default}"
    echo "Metal charges   : SET_METAL_CHARGES=$SET_METAL_CHARGES"
    echo "Other HETATM    : KEEP_OTHER_HETATM=$KEEP_OTHER_HETATM"
    echo "Ligand pH       : $LIGAND_PH"
    echo "Top poses/cmpd  : $TOP_N"
    echo "AutoDock-GPU    : $AUTODOCK_GPU"
    echo "obabel          : $(obabel -V 2>&1 | head -1)"
    echo "autogrid4       : $autogrid4"
    echo "----------------------------------------"
} >> "$RUN_INFO"

# ============================================================
# === Shared AutoGrid maps (computed once)
# ============================================================

MAPS_DIR="$ROOT_DIR/maps"

build_maps() {

    mkdir -p "$MAPS_DIR"
    cp -f "$REC_PDBQT_PATH" "$MAPS_DIR/rec.pdbqt" || return 1

    local rec_types
    rec_types=$(grep -E '^(ATOM|HETATM)' "$REC_PDBQT_PATH" | cut -c78-79 | tr -d ' ' | sort -u | tr '\n' ' ')
    rec_types="${rec_types% }"

    {
        echo "npts ${NPTS//,/ }"
        echo "gridfld rec.maps.fld"
        echo "spacing $GRID_SPACING"
        echo "receptor_types $rec_types"
        echo "ligand_types $GRID_LIGAND_TYPES"
        echo "receptor rec.pdbqt"
        echo "gridcenter ${GRIDCENTER//,/ }"
        echo "smooth 0.5"
        local t
        for t in $GRID_LIGAND_TYPES; do
            echo "map rec.$t.map"
        done
        echo "elecmap rec.e.map"
        echo "dsolvmap rec.d.map"
        echo "dielectric -0.1465"
    } > "$MAPS_DIR/rec.gpf"

    (
        cd "$MAPS_DIR" || exit 1
        "$autogrid4" -p rec.gpf -l rec.glg < /dev/null > /dev/null 2>&1
    )

    if [[ ! -s "$MAPS_DIR/rec.maps.fld" ]] || ! grep -q "Successful Completion" "$MAPS_DIR/rec.glg"; then
        echo "ERROR: AutoGrid failed - see $MAPS_DIR/rec.glg" | tee -a "$ERROR_LOG"
        return 1
    fi
    return 0
}

echo
echo "Building shared grid maps (once)..."
if ! build_maps; then
    exit 1
fi
echo "Maps ready: $MAPS_DIR/rec.maps.fld"

# ============================================================
# === AutoDock-GPU runner (runs in current directory)
# ============================================================

run_autodock() {

    local lig="$1"

    rm -f docking.log.dlg autodock_gpu.stdout     # never reuse output of an earlier attempt

    local args=(
        -L "$lig"
        -M "$MAPS_DIR/rec.maps.fld"
        --dlgoutput 1
        --xmloutput 0
        --nrun "$GA_RUN"
        --nev "$NEV"
        --ngen "$NGEN"
        --lsit "$LSIT"
        --psize "$PSIZE"
        --mrat "$MRAT"
        -N docking.log
    )
    [[ -n "$HEURISTICS" ]] && args+=(--heuristics "$HEURISTICS")
    [[ -n "$AUTOSTOP" ]]   && args+=(--autostop "$AUTOSTOP")
    [[ -n "$GPU_DEVNUM" ]] && args+=(--devnum "$GPU_DEVNUM")

    # line-buffer the output when possible so progress appears live
    local runner=("$AUTODOCK_GPU")
    command -v stdbuf >/dev/null 2>&1 && runner=(stdbuf -oL -eL "$AUTODOCK_GPU")

    local rc
    if [[ "$SHOW_DOCKING_OUTPUT" == "true" ]]; then
        echo "---------- AutoDock-GPU live output ----------"
        "${runner[@]}" "${args[@]}" < /dev/null 2>&1 | tee autodock_gpu.stdout
        rc=${PIPESTATUS[0]}
        echo "----------------------------------------------"
    else
        "${runner[@]}" "${args[@]}" < /dev/null > autodock_gpu.stdout 2>&1
        rc=$?
    fi

    if [[ $rc -ne 0 || ! -s docking.log.dlg ]]; then
        echo "ERROR: AutoDock-GPU failed (exit $rc), see $(pwd)/autodock_gpu.stdout" >> "$ERROR_LOG"
        tail -n 5 autodock_gpu.stdout >> "$ERROR_LOG" 2>/dev/null
        return 1
    fi
    return 0
}

# ============================================================
# === Pose extraction (directly from DLG DOCKED: blocks)
# ============================================================
# args: folder compound_id csv_path pose_output_folder

extract_poses() {

    python3 - "$1" "$2" "$3" "$ERROR_LOG" "$4" \
        "$GRIDCENTER" "$NPTS" "$GRID_SPACING" "$TOP_N" <<'PY'
import os, re, csv, sys

fld, cid, csv_path, log_path, outdir, gridcenter, npts, spacing, topn = sys.argv[1:]
topn = int(topn)

def log(msg):
    with open(log_path, "a") as f:
        f.write(f"{cid}: {msg}\n")

dlg = os.path.join(fld, "docking.log.dlg")
if not os.path.exists(dlg):
    log("docking.log.dlg not found")
    sys.exit(1)

lines = open(dlg).read().splitlines()

# --- poses from DOCKED: blocks -------------------------------------------
models = {}
cur = run = energy = None
for l in lines:
    if l.startswith("DOCKED: MODEL"):
        run = l.split()[-1]
        cur, energy = [], None
    elif l.startswith("DOCKED: ENDMDL"):
        if cur is not None:
            models[run] = (energy, cur)
        cur = None
    elif cur is not None and l.startswith("DOCKED: "):
        body = l[8:]
        m = re.match(r"USER\s+Run\s*=\s*(\d+)", body)
        if m:
            run = m.group(1)
        m = re.search(r"Estimated Free Energy of Binding\s*=\s*(-?\d+(?:\.\d+)?)", body)
        if m:
            energy = float(m.group(1))
        cur.append(body)

if not models:
    log("no DOCKED models found in DLG")
    sys.exit(1)

# --- clustering histogram: rank | lowest E | run | mean E | size ---------
hist = {}
pat = re.compile(r"^\s*(\d+)\s*\|\s*(-?\d+(?:\.\d+)?)\s*\|\s*(\d+)\s*\|\s*"
                 r"(-?\d+(?:\.\d+)?)\s*\|\s*(\d+)")
for l in lines:
    m = pat.match(l)
    if m:
        clus, en, r, _mean, size = m.groups()
        hist.setdefault(r, (clus, float(en), size))

cands = []
if hist:
    for r, (clus, en, size) in hist.items():
        if r in models:
            cands.append((en, r, clus, size))
if not cands:
    for r, (en, _) in models.items():
        if en is not None:
            cands.append((en, r, "NA", "NA"))
if not cands:
    log("could not determine energies for any pose")
    sys.exit(1)

cands.sort(key=lambda x: x[0])
selected = cands[:topn]

os.makedirs(outdir, exist_ok=True)
written = 0
with open(csv_path, "a", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    for rank, (en, r, clus, size) in enumerate(selected, 1):
        name = f"{cid}_rank{rank}_run{r}.pdbqt"
        with open(os.path.join(outdir, name), "w") as o:
            o.write("MODEL 1\n")
            o.write("\n".join(models[r][1]) + "\n")
            o.write("ENDMDL\n")
        w.writerow([cid, rank, r, clus, en, size, name, gridcenter, npts, spacing])
        written += 1

print(f"{cid}: extracted {written} poses")
PY
}

# ============================================================
# === Redocking validation (Option 1 only)
# ============================================================

run_redocking() {

    local d="$ROOT_DIR/redocking"
    mkdir -p "$d"
    local redock_csv="$d/redock_results.csv"
    write_result_header "$redock_csv"

    echo
    echo "======================================"
    echo "Redocking co-crystal ligand"
    echo "======================================"

    (
        cd "$d" || exit 1

        if ! obabel -ipdb "$CRYSTAL_LIG_PDB" -omol2 -O crystal_lig.mol2 -h < /dev/null \
            || [[ ! -s crystal_lig.mol2 ]]; then
            echo "ERROR: redock: obabel failed on crystal ligand" >> "$ERROR_LOG"
            exit 1
        fi
        if ! "$pthnsh/pythonsh" "$MGLT/prepare_ligand4.py" \
            -l crystal_lig.mol2 -o crystal_lig.pdbqt < /dev/null \
            || [[ ! -s crystal_lig.pdbqt ]]; then
            echo "ERROR: redock: prepare_ligand4 failed" >> "$ERROR_LOG"
            exit 1
        fi
        check_ligand_types crystal_lig.pdbqt || exit 1
        run_autodock crystal_lig.pdbqt || exit 1
    ) || { echo "WARNING: redocking failed (see $ERROR_LOG)"; return 1; }

    if ! extract_poses "$d" "REDOCK" "$redock_csv" "$d"; then
        echo "WARNING: redocking pose extraction failed"
        return 1
    fi

    local best
    best=$(ls "$d"/REDOCK_rank1_run*.pdbqt 2>/dev/null | head -1)
    if [[ -z "$best" ]]; then
        echo "WARNING: best redocked pose not found"
        return 1
    fi

    python3 - "$CRYSTAL_LIG_PDB" "$best" <<'PY' | tee "$d/redock_rmsd.txt"
import sys
import numpy as np

crystal_pdb, pose_pdbqt = sys.argv[1:]

def heavy_pdb(path):
    xyz = []
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")):
            el = l[76:78].strip().upper() or l[12:14].strip().upper()
            if el in ("H", "D"):
                continue
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)

def heavy_pdbqt(path):
    xyz = []
    for l in open(path):
        if l.startswith("ENDMDL"):
            break
        if l.startswith(("ATOM", "HETATM")):
            t = l[77:79].strip()
            if t in ("H", "HD"):
                continue
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(xyz)

a, b = heavy_pdb(crystal_pdb), heavy_pdbqt(pose_pdbqt)
if len(a) != len(b):
    print(f"Redocking RMSD skipped: heavy-atom count differs (crystal {len(a)} vs pose {len(b)})")
    sys.exit(0)
rmsd = float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))
verdict = "GOOD (< 2.0 A)" if rmsd < 2.0 else "POOR (>= 2.0 A) - review grid/receptor/settings"
print(f"Redocking RMSD (best-energy pose vs crystal, no symmetry correction): {rmsd:.2f} A -> {verdict}")
PY
}

if [[ "$RUN_REDOCK" =~ ^[Yy]$ && "$GRID_MODE" == "1" ]]; then
    run_redocking
    if [[ -s "$ROOT_DIR/redocking/redock_rmsd.txt" ]]; then
        { echo "Redocking validation:"; cat "$ROOT_DIR/redocking/redock_rmsd.txt"; echo "----------------------------------------"; } >> "$RUN_INFO"
    fi
fi

# ============================================================
# === Process Individual Ligand
# ============================================================

process_one_ligand() {

    local compound_id="$1"
    local smiles="$2"

    local compound_dir="$ROOT_DIR/$compound_id"
    mkdir -p "$compound_dir"

    (
        cd "$compound_dir" || exit 1

        printf '%s %s\n' "$smiles" "$compound_id" > "$compound_id.smi"

        # 3D structure, protonated at LIGAND_PH, largest fragment only
        timeout "$OBABEL_TIMEOUT" obabel -ismi "$compound_id.smi" \
            -omol2 -O "$compound_id.mol2" \
            --gen3D --minimize -p "$LIGAND_PH" -r < /dev/null > obabel.log 2>&1

        if [[ ! -s "$compound_id.mol2" ]]; then
            echo "ERROR: Open Babel failed/timed out/produced empty file for $compound_id" >> "$ERROR_LOG"
            exit 1
        fi

        if ! "$pthnsh/pythonsh" "$MGLT/prepare_ligand4.py" \
            -l "$compound_id.mol2" \
            -o "$compound_id.pdbqt" < /dev/null > prepare_ligand.log 2>&1 \
            || [[ ! -s "$compound_id.pdbqt" ]]; then

            echo "ERROR: Ligand preparation failed for $compound_id" >> "$ERROR_LOG"
            exit 1
        fi

        check_ligand_types "$compound_id.pdbqt" || exit 1

        run_autodock "$compound_id.pdbqt" || exit 1
    )

    local status=$?

    if [[ $status -ne 0 ]]; then
        echo "FAILED: $compound_id"
        return 1
    fi

    if ! extract_poses "$compound_dir" "$compound_id" "$RESULT_FILE" "$RESULT_FOLDER"; then
        echo "FAILED (pose extraction): $compound_id"
        return 1
    fi

    if [[ "$KEEP_INTERMEDIATE_FILES" == "true" ]]; then
        echo "Intermediate files retained: $compound_dir"
    else
        rm -rf -- "$compound_dir"
        echo "Intermediate files deleted: $compound_dir"
    fi

    echo "DONE: $compound_id"
    return 0
}

# ============================================================
# === Progress helpers & combined ranking
# ============================================================

fmt_time() {
    local t=$1
    printf '%dh %02dm %02ds' $((t / 3600)) $(((t % 3600) / 60)) $((t % 60))
}

# Best pose per compound, sorted by binding energy (most negative first)
build_ranking() {

    [[ -s "$RESULT_FILE" ]] || return 0

    local ranked="$RESULT_FOLDER/ranked_best_per_compound.csv"

    python3 - "$RESULT_FILE" "$ranked" <<'PY'
import csv, sys

src, dst = sys.argv[1:]
best = {}
with open(src, newline="") as f:
    for row in csv.DictReader(f):
        try:
            e = float(row["Binding_Energy"])
        except (ValueError, KeyError, TypeError):
            continue
        cid = row["Compound_ID"]
        if cid not in best or e < best[cid][0]:
            best[cid] = (e, row)

ranked = sorted(best.values(), key=lambda x: x[0])
cols = ["Position", "Compound_ID", "Binding_Energy", "Run_Number",
        "Cluster_Size", "Pose_File"]
with open(dst, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(cols)
    for i, (e, r) in enumerate(ranked, 1):
        w.writerow([i, r["Compound_ID"], r["Binding_Energy"], r["Run_Number"],
                    r["Cluster_Size"], r["Pose_File"]])

print(f"Ranked {len(ranked)} compounds -> {dst}")
print()
print(f"{'Pos':>4}  {'Compound':<24} {'Energy (kcal/mol)':>18}")
for i, (e, r) in enumerate(ranked[:10], 1):
    print(f"{i:>4}  {r['Compound_ID']:<24} {e:>18.2f}")
PY
}

# Ctrl-C / kill: still write the ranking for what has finished
on_interrupt() {
    echo
    echo "Interrupted - building ranking from completed compounds..."
    build_ranking
    rm -f "$CLEAN_CSV"
    exit 130
}
trap on_interrupt INT TERM

# ============================================================
# === Per-Ligand Loop
# ============================================================

process_ligands_one_by_one() {

    local total=0 success=0 failed=0 skipped=0 seen=0
    local ok_time=0 ok_n=0
    declare -A SEEN

    # number of valid rows in the CSV (for the [i/N] counter)
    TOTAL_COMPOUNDS=$(awk -F, '
        { id=$1; sm=$2
          gsub(/^[ \t"]+|[ \t"]+$/, "", id); gsub(/^[ \t"]+|[ \t"]+$/, "", sm)
          li=tolower(id); ls=tolower(sm)
          if (id=="" || sm=="" || li=="compound_id" || ls=="smiles" || ls=="smi") next
          n++ }
        END { print n+0 }' "$CLEAN_CSV")
    RUN_START=$SECONDS

    # CSV is read on fd 3 so commands in the loop cannot eat it from stdin
    while IFS=, read -r -u 3 compound_id smiles _ || [[ -n "$compound_id" ]]; do

        compound_id="$(trim "$compound_id")"
        smiles="$(trim "$smiles")"

        # strip optional surrounding double quotes
        compound_id="${compound_id#\"}"; compound_id="${compound_id%\"}"
        smiles="${smiles#\"}";           smiles="${smiles%\"}"

        [[ "${compound_id,,}" == "compound_id" ]] && continue
        [[ "${smiles,,}" == "smiles" || "${smiles,,}" == "smi" ]] && continue   # other header names
        [[ -z "$compound_id" || -z "$smiles" ]] && continue

        seen=$((seen + 1))

        local safe_id="${compound_id//[^A-Za-z0-9._-]/_}"
        if [[ "$safe_id" != "$compound_id" ]]; then
            echo "NOTE: ID '$compound_id' sanitized to '$safe_id'"
            echo "$compound_id: ID sanitized to $safe_id" >> "$ERROR_LOG"
        fi
        compound_id="$safe_id"

        # IDs must not collide with the pipeline's own folders
        case "$compound_id" in
            maps|redocking|result_csv)
                echo "NOTE: ID '$compound_id' is a reserved folder name - renamed to 'cmp_$compound_id'"
                echo "$compound_id: reserved name, renamed cmp_$compound_id" >> "$ERROR_LOG"
                compound_id="cmp_$compound_id" ;;
        esac

        if [[ -n "${SEEN[$compound_id]}" ]]; then
            echo "WARNING: duplicate compound ID '$compound_id' - skipped"
            echo "$compound_id: duplicate ID skipped" >> "$ERROR_LOG"
            skipped=$((skipped + 1))
            continue
        fi
        SEEN[$compound_id]=1

        if [[ "$RESUME" == "y" ]] && \
           awk -F, -v id="$compound_id" '$1==id {f=1} END {exit !f}' "$RESULT_FILE"; then
            echo "SKIP (already done): $compound_id"
            skipped=$((skipped + 1))
            continue
        fi

        total=$((total + 1))

        echo
        echo "======================================"
        local eta_txt="n/a"
        if [[ $ok_n -gt 0 ]]; then
            eta_txt="~$(fmt_time $(( ok_time / ok_n * (TOTAL_COMPOUNDS - seen + 1) )))"
        fi
        echo "Processing: $compound_id   [$seen/$TOTAL_COMPOUNDS]"
        echo "Elapsed: $(fmt_time $((SECONDS - RUN_START)))   ETA: $eta_txt"
        echo "======================================"

        local t0=$SECONDS
        if process_one_ligand "$compound_id" "$smiles"; then
            success=$((success + 1))
            ok_time=$((ok_time + SECONDS - t0))
            ok_n=$((ok_n + 1))
            echo "Time for $compound_id: $(fmt_time $((SECONDS - t0)))"
        else
            failed=$((failed + 1))
            echo "$compound_id" >> "$FAILED_LIST"
        fi

    done 3< "$CLEAN_CSV"

    echo
    echo "======================================"
    echo "DOCKING SUMMARY"
    echo "======================================"
    echo "Processed       : $total"
    echo "Successful      : $success"
    echo "Failed          : $failed (listed in $FAILED_LIST)"
    echo "Skipped         : $skipped (duplicates / already done)"
}

# ============================================================
# === Main
# ============================================================

main() {

    echo
    echo "Starting AutoDock4 GPU docking pipeline..."
    echo "Receptor: $REC_PDBQT_PATH"
    echo "Input CSV: $INPUT_CSV"
    echo "Results: $RESULT_FOLDER"
    echo "Keep intermediate files: $KEEP_INTERMEDIATE_FILES"
    echo

    process_ligands_one_by_one

    rm -f "$CLEAN_CSV"

    echo
    echo "======================================"
    echo "TOP HITS (best pose per compound)"
    echo "======================================"
    build_ranking

    echo
    echo "All docking jobs finished."
    echo "Results saved to: $RESULT_FOLDER"
    echo "All poses       : $RESULT_FILE"
    echo "Ranked list     : $RESULT_FOLDER/ranked_best_per_compound.csv"
    echo "Parameters/versions: $RUN_INFO"
    echo "Error log: $ERROR_LOG"
}

main
