# Structure-Based Drug Discovery Pilot (AutoDock Vina + optional OpenMM/GROMACS)

Pilot repository scaffold for running reproducible docking campaigns with AutoDock Vina, and (optionally) refining/validating hits with molecular dynamics (OpenMM or GROMACS).

## Goals
- Run standardized AutoDock Vina docking across a ligand set with a fully specified search space.
- Keep inputs/configs versioned; keep large run artifacts out of git.
- Produce lightweight, shareable reports (tables + figures) in `reports/`.

## Repository layout
- `configs/`: versioned run configurations (YAML).
- `src/`: small, scriptable utilities (e.g., Vina runner).
- `notebooks/`: exploratory analysis (keep outputs out of git).
- `reports/`: curated results for sharing (figures/tables/summaries).
- `runs/`, `outputs/`, `work/`, `tmp/`: run artifacts (ignored by git; see `.gitignore`).

## Repository structure
- `src/` → pipeline scripts
- `configs/` → docking configurations
- `results/` → screening summaries
- `data/` → lightweight reference files only

Heavy docking outputs are excluded for reproducibility and repository size control.

## Quickstart (docking)
### 1) Create a Python environment
```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2) Install AutoDock Vina
Install `vina` using your preferred method (e.g., system package manager or prebuilt binary) and confirm it’s on your `PATH`:
```bash
vina --help
```

Notes:
- On some macOS setups, Homebrew may not provide a `vina` formula. A reliable alternative is conda-forge: `conda install -c conda-forge vina`.

### 3) Prepare inputs
- Receptor: `receptor.pdbqt`
- Ligands: one or more `*.pdbqt` files

Tip: keep versioned inputs in a tracked folder like `inputs/` or `data/` (not created by default).

### 4) Create a run config
Copy the template and edit paths/box parameters:
```bash
cp configs/docking.template.yaml configs/docking.yaml
```

## Running docking
```bash
cp configs/docking.template.yaml configs/docking.yaml
# edit configs/docking.yaml

python src/run_vina.py --config configs/docking.yaml --dry-run
python src/run_vina.py --config configs/docking.yaml
```

Outputs are written under the configured `output.run_dir/` (ignored by git).

## Ligand preparation
Place input ligands in `data/ligands_sdf/` (e.g., `*.sdf` or `*.mol2`). The preparation step writes `*.pdbqt` into `data/ligands_pdbqt/` and creates `data/ligands_pdbqt/manifest.csv` tracking success/failures.

It also supports multi-molecule SDF files (each record becomes one prepared `*.pdbqt`).

### Install dependencies
This is a pilot workflow; the toolchain can vary by platform.

- OpenBabel (for `obabel`)
  - macOS (Homebrew): `brew install open-babel`
  - Conda (recommended): `conda install -c conda-forge openbabel`
- Meeko (optional, more reliable PDBQT in many cases)
  - `pip install meeko`
  - Note: some environments also require RDKit (often easiest via conda-forge): `conda install -c conda-forge rdkit`

### Prepare ligands
```bash
python src/prepare_ligands.py --input-dir data/ligands_sdf --output-dir data/ligands_pdbqt --max-ligands 50
```

Then run docking:
```bash
python src/run_vina.py --config configs/docking.yaml --dry-run
python src/run_vina.py --config configs/docking.yaml
```

### Known limitations
- PDBQT generation can differ across toolchains (OpenBabel vs Meeko/RDKit); this is acceptable for a pilot, but should be standardized for production workflows.

## Receptor preparation + grid box
### Getting a receptor PDB
Download a receptor structure (PDB) from the Protein Data Bank or your preferred source, then place it at `data/receptor/receptor.pdb` (or adjust paths in your config).

### Prepare `receptor.pdbqt`
This step is intentionally minimal and uses established tooling.

```bash
python src/prepare_receptor.py --input-pdb data/receptor/receptor.pdb --output-pdbqt data/receptor/receptor.pdbqt
```

If `prepare_receptor4.py` (MGLTools/AutoDockTools) is available on your `PATH`, the script will use it.

If it is not available, the script falls back to an OpenBabel-based **pilot** pathway (PDB→PDBQT then rigid filtering). For publication-grade workflows, prefer MGLTools for receptor preparation.

### Compute a docking box (recommended)
If you have a reference ligand (e.g., known binder pose), compute a reasonable search box from its atomic coordinates:
```bash
python src/compute_grid.py --reference-ligand data/ligands_sdf/reference.sdf --padding 6.0
```

This prints a YAML snippet for `grid.center` and `grid.size` you can paste into `configs/docking.yaml`.

Manual alternative:
```bash
python src/compute_grid.py --center 0 0 0 --size 20 20 20
```

## BAF docking example
Prepare a BAF target from the PDB and compute a grid snippet:
```bash
python src/prepare_baf_target.py
```
Paste the printed `grid:` snippet into `configs/docking.yaml` (and set `receptor.path` to `data/receptor/BAF.pdbqt`).

Prepare ligands (up to 20 for a quick pilot run):
```bash
python src/prepare_ligands.py --input-dir data/ligands_sdf --max-ligands 20
```

Run docking:
```bash
python src/run_vina.py --config configs/docking.yaml
```

## Download ChEMBL screening library
ChEMBL is an EMBL-EBI curated bioactivity database. This helper downloads a small, reproducible subset of drug-like molecules suitable for structure-based screening.

```bash
python src/fetch_chembl_subset.py --max-molecules 200

python src/prepare_ligands.py \
  --input-dir data/chembl \
  --pattern "*.sdf" \
  --output-dir data/ligands_pdbqt
```

Notes:
- If RDKit is available, `fetch_chembl_subset.py` writes a multi-molecule SDF at `data/chembl/chembl_subset.sdf`.
- If RDKit is not available, it writes `data/chembl/chembl_subset.smi` (SMILES) and logs a warning.

## Run ChEMBL screening on BAF
Run a screening campaign (docking outputs go to `runs/chembl_screen/`):
```bash
python src/run_screening.py --max-ligands 1000 --output-dir runs/chembl_screen
```

Analyze results (joins with ChEMBL metadata):
```bash
python src/analyze_results.py \
  --results runs/chembl_screen/results.csv \
  --chembl-metadata data/chembl/chembl_subset.csv \
  --top-n 20
```

## BAF–LEM interface screening
Whole-protein docking can be overly permissive for protein–protein interaction targets. This workflow uses the BAF–LEM complex (PDB 2ODG) to define a docking box around the biologically relevant interface.

Prepare the interface-focused target and write `configs/docking_baf_lem.yaml`:
```bash
python src/prepare_baf_lem_target.py
```

Run screening against the interface box:
```bash
python src/run_screening.py \
  --config configs/docking_baf_lem.yaml \
  --max-ligands 1000 \
  --overwrite
```

## Optional: MD refinement (OpenMM / GROMACS)
This scaffold leaves MD tooling optional. A typical next step is:
- re-rank top poses with rescoring or short MD relaxation,
- compute stability/contacts across short trajectories,
- export a concise `reports/` summary (CSV + plots).
