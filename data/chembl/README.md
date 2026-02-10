`data/chembl/` stores a reproducible screening library subset downloaded from ChEMBL (EMBL-EBI).

Expected outputs from `src/fetch_chembl_subset.py`:
- `chembl_subset.sdf` (preferred; multi-molecule SDF)
- `chembl_subset.csv` (metadata)

If RDKit is not available, the script writes `chembl_subset.smi` instead of SDF.

