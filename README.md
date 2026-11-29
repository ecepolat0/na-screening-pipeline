# Influenza Neuraminidase — Virtual Screening and MD Validation Pipeline

Helper scripts covering every stage of a structure-based virtual screening
campaign against influenza neuraminidase (NA): from ligand library preparation
to GPU docking, from interaction-fingerprint filtering to MD setup and MM-GBSA
consolidation.

The scripts were written during a real campaign, as each need came up. Each one
does a single job and runs on its own. What they have in common is that **every
step carries a check against silent failure** — atom-count agreement, residue
numbering offsets, empty PLIP reports, replicate disagreement — so that these
problems cannot slip through unnoticed.

---

## Contents

- [Pipeline flow](#pipeline-flow)
- [Repository layout](#repository-layout)
- [Installation](#installation)
- [Stage-by-stage usage](#stage-by-stage-usage)
- [Adapting this to another project](#adapting-this-to-another-project)
- [Table schema and backward compatibility](#table-schema-and-backward-compatibility)
- [Design notes](#design-notes)
- [Limitations](#limitations)
- [License and citation](#license-and-citation)

---

## Pipeline flow

```
   Plant species list (ethnobotanical review) + COCONUT database
                │
                ▼
   [00] Filter COCONUT by species  ──►  SMILES library  ──►  Gypsum-DL
                │                                            (3D, protonation,
                │                                             tautomers, stereo)
                ▼
   [01] Meeko -> PDBQT conversion  ──►  split into batches (symlinks)
                │
                ▼
   [02] Vina-GPU / QuickVina2-GPU  ──►  batch by batch, 3 replicates
                │
                ▼
   [03] Affinity ranking  ──►  triplicate reconciliation  ──►  best-pose extraction
                │                                                   │
                │                                                   ▼
                │                                             PDBQT ──► PDB
                ▼
   [04] Receptor + ligand merge  ──►  PLIP (batch)  ──►  fingerprint
            │                                                 │
            │  consensus criterion from reference inhibitors ◄─┘
            ▼
        merge across configurations (WT water sets + H274Y mutant)
                │
                ▼
   [05] GROMACS setup: .gro merging, topology patching,
        crystal-water preservation, molecule-order synchronisation
                │
                ▼
   [06] MD analysis: RMSD plateau, ProLIF interaction occupancy,
        bridging residue numbers onto the crystal numbering
                │
                ▼
   [07] MM-GBSA merging and consolidation by structural family
```

Two points deliberately break the illusion of extra evidence:

- **Replicate reconciliation (03):** the score of a single docking run is not
  taken as the final affinity. Three replicates are compared pairwise and any
  disagreement is labelled (`CONSISTENT`, `OUTLIER_EXCLUDED`, `AMBIGUOUS`,
  `NO_CONSENSUS`, ...).
- **Structural-family consolidation (07):** passing three times in highly
  similar receptor sets is *not* three independent pieces of evidence. Sets are
  grouped into families by Jaccard similarity, and the strength of evidence is
  computed from **how many different families** a compound passed in.

---

## Repository layout

| Directory | What it does |
|---|---|
| `00_library_build/` | Builds the compound library: filters COCONUT down to a list of plant species and writes the SMILES library |
| `01_library_prep/` | Converts the SDF library to PDBQT and splits it into docking batches |
| `02_docking/` | Runs the Vina-GPU batches sequentially, resumably |
| `03_pose_triage/` | Affinity ranking, top-N lists, replicate reconciliation, best-pose extraction |
| `04_interaction_filter/` | Interaction fingerprints via PLIP; filtering against a consensus criterion derived from reference inhibitors |
| `05_md_setup/` | GROMACS complex setup: `.gro` merging, topology patching, crystal waters, molecule order |
| `06_md_analysis/` | RMSD plateau, interaction occupancy (ProLIF), bridge to crystal numbering, last-N-ns energies |
| `07_mmgbsa/` | Merging and per-ligand consolidation of MM-GBSA `.dat` files |
| `workflows/` | A step-by-step, copy-paste runbook for the 6G01 / 5NWE crystal complexes |

### The scripts

**00 — Library build**

| Script | Job |
|---|---|
| `filter_coconut_by_species.py` | Filters the full COCONUT export down to the compounds reported from a list of plant species, matching on genus + epithet rather than on the full cited name |
| `extract_smiles.py` | Turns the filtered table into a `SMILES + identifier` .smi library and a traceability CSV |

See `00_library_build/README.md` for the provenance of the species list and the
known issues in it.

**01 — Library preparation**

| Script | Job |
|---|---|
| `batch_sdf_to_pdbqt.py` | Converts one large SDF to PDBQT with Meeko, parallelised over `multiprocessing.Pool`, logging every failure |
| `split_into_batches.py` | Splits a directory of tens of thousands of ligands into batches of N; uses **symlinks** rather than copies and is idempotent |

**02 — Docking**

| Script | Job |
|---|---|
| `run_vina_gpu_batches.sh` | Runs the batches in sequence; drops a `.done` file after each, so an interrupted run resumes where it stopped |
| `run_batches.sh` | Runs a list of config files in sequence, keeps a separate log for each, carries on if one crashes, prints a summary table at the end |

**03 — Pose triage**

| Script | Job |
|---|---|
| `sort_affinities.py` | Ranks the best affinity of every PDBQT in a directory into a CSV |
| `top100_hits.py` | Extracts a top-N hit list per condition (water configuration, WT/mutant); can keep only the best of several variants |
| `reconcile_triplicates.py` | Merges three replicates per ligand, classifies their consistency, produces a reconciled score |
| `extract_best_pose.py` | Picks the best pose across replicates and writes it as a single-model PDBQT; cross-checks the affinity against the CSV |
| `collect_pdbqt.py` | Pulls the PDBQTs for a list of IDs out of a pool (recursively, with `--dry-run`) |
| `pdbqt_to_pdb_batch.py` | Batch PDBQT → PDB conversion with OpenBabel (for PLIP input) |

**04 — Interaction filter**

| Script | Job |
|---|---|
| `merge_receptor_ligand.py` | Merges receptor + each ligand into one PDB. Deliberately avoids a Biopython round-trip: PDBParser silently drops same-named atoms and PDBIO writes no CONECT records |
| `run_plip_batch.py` | Runs PLIP per complex in an isolated subprocess. Works around PLIP always writing `report.xml` by using one subdirectory per complex; catches empty reports (silent failure) |
| `reference_fingerprint.py` | Derives a consensus fingerprint from reference inhibitor complexes (zanamivir, oseltamivir, peramivir, laninamivir, DANA + H274Y) |
| `na_consensus_filter.py` | Turns PLIP XMLs into a canonical fingerprint in N2 numbering, scores them against the consensus criterion and filters |
| `na_consensus_merge.py` | Merges the filter output of different receptor configurations at base-compound level and counts in how many configurations each passed |

**05 — MD setup**

| Script | Job |
|---|---|
| `merge_gro.py` | Merges two `.gro` files without breaking the fixed column widths, and verifies by distance that **the ligand really is in the pocket** |
| `patch_topology.py` | Introduces the ligand to `topol.top`. Must run **before** solvate/genion, because the `[ molecules ]` order has to match the `.gro` exactly; refuses to corrupt an already-patched file |
| `split_ligand_itp.py` | Splits ParmEd's full `.top` into includable `LIG_atomtypes.itp` + `LIG.itp` parts |
| `add_waters.py` | Appends crystal/bridging waters right after the ligand, so they end up adjacent to the solvate waters and genion's "continuous group" requirement still holds |
| `reorder_gro.py` | Moves a residue block within a `.gro` (for genion's contiguous-solvent requirement). Does not touch coordinates |
| `sync_sol_count.py` | Counts the `.gro` and fixes the `[ molecules ]` section — the cure for "number of coordinates does not match topology" |
| `check_ligand_topology.py` | Checks ligand protonation and bond orders, using the protein in the same file as an **internal control** |

**06 — MD analysis**

| Script | Job |
|---|---|
| `interaction_analysis.py` | The combined tool (`md` and `ref` subcommands): measures how well the interactions of the docked pose survive the MD, converts numbers to the crystal numbering, draws a publication figure |
| `interaction_occupancy.py` | Interaction occupancy + PLIP comparison; computes the PLIP and the ProLIF criteria **simultaneously** |
| `residue_number_bridge.py` | Bridges MD residue numbers onto reference crystal numbering by sequence alignment. The offset is not constant (insertions/deletions), and it is validated against a check list |
| `rmsd_plateau.py` | Derives block statistics from an RMSD `.xvg` and plots the plateau |
| `last_ns_energy.py` | Computes the energies of the last X ns from a `gmx_MMPBSA FINAL.csv` |

**07 — MM-GBSA**

| Script | Job |
|---|---|
| `merge_mmgbsa_results.py` | Merges `ALL_RESULTS.dat` with re-run `.dat` files; re-runs **replace** the old rows |
| `consolidate_mmgbsa.py` | Consolidates per ligand: how many structural families it passed in, whether it passed in the mutant, its water-dependence class, `dG_GB` statistics |

---

## Installation

Conda is recommended (rdkit, openbabel, prolif and plip can be awkward on pip):

```bash
conda env create -f environment.yml
conda activate na-screening
```

With pip only:

```bash
pip install -r requirements.txt
```

External tools **not** included in that environment, to be installed separately:

| Tool | Needed in |
|---|---|
| **GROMACS** (`gmx`) | 05, 06 — complex setup and MD |
| **Vina-GPU / QuickVina2-GPU** | 02 — docking (flag names differ between forks; confirm with `--help`) |
| **AmberTools** (`antechamber`, `parmchk2`, `tleap`, `sqm`) + **ParmEd** | `workflows/` — ligand parameterisation |
| **gmx_MMPBSA** | 07 — MM-GBSA |
| **Gypsum-DL** | before 01 — protonation/tautomer/stereo variants of the library |

---

## Stage-by-stage usage

Every script prints its own usage with `-h`. A typical run:

```bash
# [00] build the compound library (see 00_library_build/README.md)
python 00_library_build/filter_coconut_by_species.py \
    --coconut coconut_csv-07-2026.csv \
    --species 00_library_build/data/anatolian_medicinal_plants.csv \
    --out anatolian_compounds.csv
python 00_library_build/extract_smiles.py --in anatolian_compounds.csv \
    --prefix anatolian_library --deduplicate
# ... then 3D conformers and protonation states with Gypsum-DL ...

# [01] library -> PDBQT -> batches
python 01_library_prep/batch_sdf_to_pdbqt.py          # settings in the CONFIG block at the top
python 01_library_prep/split_into_batches.py ligands/ batches/ --batch-size 8000

# [02] docking (edit the paths for your own installation)
bash 02_docking/run_vina_gpu_batches.sh

# [03] ranking and triage
python 03_pose_triage/sort_affinities.py results/ -o 3TI3_sorted.csv
python 03_pose_triage/reconcile_triplicates.py rep1.csv rep2.csv rep3.csv -o top500_reconciled.csv
python 03_pose_triage/extract_best_pose.py --csv top500_reconciled.csv
python 03_pose_triage/pdbqt_to_pdb_batch.py --in-dir top500_best_pose_pdbqt --out-dir top500_pdb

# [04] PLIP and the consensus filter
python 04_interaction_filter/merge_receptor_ligand.py \
    --receptor receptor.pdb --ligand-dir top500_pdb --out-dir top500_complex_pdb --limit 5
python 04_interaction_filter/run_plip_batch.py \
    --in-dir top500_complex_pdb --out-dir top500_plip_out --jobs 4
python 04_interaction_filter/na_consensus_filter.py consensus refs/*.xml
python 04_interaction_filter/na_consensus_filter.py filter top500_plip_out/*.xml -o top500_fp.csv --strict
python 04_interaction_filter/na_consensus_merge.py \
    --wt nowater=wt_0w.csv 1w=wt_1w.csv 2w=wt_2w.csv 4w=wt_4w.csv \
    --mutant h274y=mut.csv -o consensus.csv --min-configs 3

# [05] MD setup  (ORDER MATTERS: before solvate/genion)
python 05_md_setup/merge_gro.py receptor_processed.gro LIG.gro complex.gro
python 05_md_setup/split_ligand_itp.py LIG_full.top LIG
python 05_md_setup/patch_topology.py topol.top LIG
python 05_md_setup/add_waters.py source.pdb complex.gro topol.top
# ... gmx solvate / genion ...
python 05_md_setup/sync_sol_count.py solv_clean.gro topol.top
python 05_md_setup/check_ligand_topology.py md.pdb LIG

# [06] analysis
python 06_md_analysis/rmsd_plateau.py rmsd_lig.xvg --block 5
python 06_md_analysis/interaction_analysis.py md -s prot_lig.pdb -f fit.xtc -l LIG \
    --docked docked_complex.pdb --begin 20 --step 10 \
    --ref 3TI4.pdb --ref-name N2 --short \
    --check R118 E119 D151 R152 R224 E276 R292 R371 Y406 \
    -o complex1

# redraw the figure / renumber without recomputing the MD (seconds)
python 06_md_analysis/interaction_analysis.py ref --md prot_lig.pdb --ref 3TI4.pdb --ref-name N2 \
    --table complex1_occupancy.csv --time-series complex1_time_series.csv --figure -o complex1_v2

# [07] MM-GBSA
python 07_mmgbsa/merge_mmgbsa_results.py ALL_RESULTS.dat --rerun WT_6g01=new/6g01_GBSA.dat -o MMGBSA_FINAL.csv
python 07_mmgbsa/consolidate_mmgbsa.py ALL_RESULTS.dat -o consolidated_hits.csv --wide
```

`workflows/workflow_6G01_5NWE.bash` **is not meant to be executed from top to
bottom.** It is written to be copied block by numbered block (`[x.y]`) into a
terminal, checking the `CHECK` line of each block before moving on.

---

## Adapting this to another project

Nothing here is hard-wired to influenza beyond a handful of clearly marked
constants. To point the pipeline at another target, edit the `CONFIG` blocks at
the top of these files:

| File | What to change |
|---|---|
| `00_library_build/data/anatolian_medicinal_plants.csv` | the species list itself — replace it with your own organisms, keeping the `genus` / `species_epithet` columns |
| `01_library_prep/batch_sdf_to_pdbqt.py` | `INPUT_SDF`, `OUTPUT_DIR`, `N_WORKERS` |
| `02_docking/*.sh` | binary path, receptor, batch/output directories, thread count |
| `03_pose_triage/reconcile_triplicates.py` | `LIGAND_ID_COL`, `SCORE_COL`, `SCORE_THRESHOLD` |
| `03_pose_triage/extract_best_pose.py` | `REP_COLUMNS`, `REP_DIR_TEMPLATE`, `PDBQT_FILENAME_TEMPLATE` |
| `03_pose_triage/top100_hits.py` | `extract_ligand_id` / `extract_parent_id` — your naming scheme |
| `04_interaction_filter/reference_fingerprint.py` | the `COMPLEXES` list (your reference complexes), `CORE_MIN_WT_COUNT`, `MUTATION_RESNR` |
| `04_interaction_filter/na_consensus_filter.py` | the canonical residue map, the tier definitions and the subsite table — this is the most target-specific file in the repo |
| `07_mmgbsa/consolidate_mmgbsa.py` | `CLUSTERS`, `MUTANT_SETS`, the water-containing/water-free set lists |

Everything in `05_md_setup/` and `06_md_analysis/` is target-agnostic: those
scripts take the residue/ligand names and numbering from the command line, so
they work on any protein–ligand system. The MD analysis has no NA-specific
assumptions; `--check` simply takes whichever active-site residues you care
about.

The pieces that are genuinely generic and worth reusing anywhere: `merge_gro.py`,
`patch_topology.py`, `sync_sol_count.py`, `reorder_gro.py`, `add_waters.py`,
`check_ligand_topology.py`, `rmsd_plateau.py`, `reconcile_triplicates.py`,
`split_into_batches.py`.

---

## Table schema and backward compatibility

Stages 06 pass tables to each other, so the column names are an interface:
`interaction_occupancy.py` writes the occupancy table, and
`residue_number_bridge.py` (and `interaction_analysis.py ref`) read it back to
renumber it and to draw the figure. The vocabulary is:

| Column | Meaning |
|---|---|
| `residue`, `residue_no`, `residue_name`, `chain` | the residue, as numbered in the MD topology |
| `residue_ref`, `<ref>_no`, `<ref>_residue` | the same residue in the reference crystal numbering |
| `interaction` | interaction type (ProLIF name) |
| `occupancy_<criterion>_%` | fraction of frames in which the interaction is present |
| `first_half_%`, `second_half_%` | the same, split in two, to spot drift |
| `docked_<criterion>` | `yes`/`no` — was the interaction present in the docked pose |
| `status`, `note` | verdict (`conserved`, `weak/transient`, `lost`, ...) and remarks |
| `time_ns`, `frame` | time axis of the time-series table |
| `criterion` | `prolif` or `plip` |

These names used to be Turkish (`kalinti`, `etkilesim`, `doluluk_<crit>_%`, with
`evet`/`hayir` values). **Tables written by the older versions are still read**:
on load, the legacy column names and values are mapped onto the ones above
(`accept_legacy()` in `residue_number_bridge.py` and `interaction_analysis.py`),
so an MD run analysed earlier does not have to be repeated. One caveat: the
`ref` command picks the occupancy table out of several `--table` arguments by
looking for `occupancy` in the filename, so rename an old
`*_doluluk.csv` to `*_occupancy.csv` (or pass it on its own) if you want it
chosen automatically.

---

## Design notes

A few scripts are written a particular way to avoid a failure that is hard to
notice. Worth reading before changing them:

- **The `[ molecules ]` order must match the `.gro` atom order exactly.** That is
  why `patch_topology.py` has to run before solvate/genion; the script stops
  itself if it would break the order.
- **Crystal waters are inserted right after the ligand** (`add_waters.py`), so
  they end up adjacent to the waters solvate adds; otherwise genion stops with
  "solvent group is not continuous". Only bulk water is handed to genion, so a
  crystal water can never be swapped for an ion.
- **The residue-number offset is not a constant** (`residue_number_bridge.py`).
  Insertions and deletions make it vary by region, so the bridge is built by
  sequence alignment and validated against known active-site residues.
- **In single-input mode PLIP always writes `report.xml`**, never a name derived
  from the input. `run_plip_batch.py` writes each complex into its own
  subdirectory and moves the file afterwards — otherwise 500 files overwrite one
  report.
- **Naive element guessing corrupts two-letter elements.**
  `merge_receptor_ligand.py` reads columns 77-78 of the PDB first; otherwise
  Cl → C and Br → **B**, and halogen-bond detection disappears entirely.
- **MODEL 1 in a PDBQT is the best pose**, but `extract_best_pose.py` still
  compares the `REMARK VINA RESULT` value against the CSV and reports any
  mismatch.

---

## Limitations

- Some scripts keep their settings in a `CONFIG` block at the top of the file
  (the `COMPLEXES` list in `reference_fingerprint.py`, `CLUSTERS` in
  `consolidate_mmgbsa.py`, the column names and threshold in
  `reconcile_triplicates.py`). You have to edit these for your own setup; they
  are not exposed as command-line arguments.
- Part of the N1 residue map in `na_consensus_filter.py` was observed directly in
  6G01 PLIP output; the rest was derived from a regional offset and is **not
  verified**. Run it with `--strict`, which errors out on a residue-type
  mismatch.
- The scripts were written for one target family (influenza NA) and one tool
  chain (Gypsum-DL → Vina-GPU → PLIP → GROMACS → gmx_MMPBSA). This is not a
  general-purpose library.
- Comments and messages were originally written in Turkish and translated to
  English; the Turkish version is preserved in the git history.

---

## License and citation

MIT — see [LICENSE](LICENSE).

If you use these scripts in a study you do not have to cite them, though it is
appreciated. Please do cite the tools they drive (RDKit, Meeko, AutoDock Vina /
Vina-GPU, PLIP, ProLIF, MDAnalysis, GROMACS, AmberTools, gmx_MMPBSA) according
to their own guidelines.
