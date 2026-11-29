# 00 — Building the natural-product library

This stage builds the compound library that the rest of the pipeline screens.
There was no open-source library of natural products from the plants used as
antivirals in Anatolian folk medicine, so it was assembled from two public
sources:

1. **The plant list** comes from an ethnobotanical review of anti-influenza
   plants in Turkish folk medicine (citation below).
2. **The compounds** come from [COCONUT](https://coconut.naturalproducts.net),
   an open collection of natural products, filtered down to those species.

```
  Sargın (2021) Table 3            COCONUT full CSV export
  (plant species list)             (~400k natural products)
            │                                │
            └────────────┬───────────────────┘
                         ▼
         filter_coconut_by_species.py     → compounds reported from those plants
                         ▼
              extract_smiles.py           → <prefix>.smi + <prefix>_full.csv
                         ▼
                     Gypsum-DL            → 3D conformers, protonation,
                         ▼                  tautomer and stereo variants
         01_library_prep/batch_sdf_to_pdbqt.py → PDBQT, ready for docking
```

---

## Files

| File | What it is |
|---|---|
| `data/anatolian_medicinal_plants.csv` | The cleaned species list: 218 taxa, 110 genera, 46 families |
| `data/anatolian_ligand_molecules.smi` | The SMILES library used in the screen (8,596 unique SMILES) |
| `filter_coconut_by_species.py` | Filters the COCONUT dump down to those species |
| `extract_smiles.py` | Turns the filtered table into a `.smi` library + a traceability CSV |

### The species list

Columns: `family`, `scientific_name`, `genus`, `species_epithet`,
`infraspecific_epithet`, `status`, `status_label`, `english_name`, `part_used`,
`preparation`.

The genus and epithet are split out as their own columns on purpose. Parsing
them out of `"Raphanus raphanistrum subsp. sativus (L.) Domin"` at run time is
the step where name matching usually goes wrong, so it is done once, here, and
can be inspected by eye.

`status` is kept exactly as the source paper uses it, and spelled out in
`status_label`: **W** wild, **C** cultivated, **CW** cultivated and wild,
**E** endemic.

---

## Reproducing the library

```bash
# 1. Download the full COCONUT CSV export from https://coconut.naturalproducts.net

# 2. Check that the organism column is where the script expects it
python3 filter_coconut_by_species.py --coconut coconut_csv-07-2026.csv --inspect

# 3. Filter to the Anatolian species
python3 filter_coconut_by_species.py \
    --coconut coconut_csv-07-2026.csv \
    --species data/anatolian_medicinal_plants.csv \
    --out anatolian_compounds.csv

# 4. Write the SMILES library (keep the identifiers)
python3 extract_smiles.py --in anatolian_compounds.csv \
    --prefix anatolian_library --deduplicate

# 5. 3D conformers, protonation and tautomer/stereo variants
python3 /path/to/gypsum_dl/run_gypsum_dl.py \
    --source anatolian_library.smi --output_folder gypsum_out/ \
    --use_durrant_lab_filters

# 6. On to stage 01: SDF -> PDBQT
```

---

## Why the species matching is not a string comparison

A botanical species list carries the author citation —
`Sambucus ebulus L.`, `Tanacetum parthenium (L.) Sch. Bip.` — while COCONUT
stores bare binomials, often several per compound separated by `|`. Comparing
the two strings directly matches almost nothing, **and it fails silently**: you
get an empty table and no error, which is easy to mistake for "these plants have
no known compounds".

So each species becomes a genus + epithet pattern, and the two words must appear
close together with no `|`, `;`, `,` or `]` between them. Without that guard, an
organism list such as `Sambucus racemosa|Rumex ebulus` would match
*Sambucus ebulus*, a species that is not there at all. Entries written as
`Citrus spp.` deliberately match the genus alone.

Both scripts refuse to write over an existing output file unless you pass
`--overwrite`. The filter writes chunk by chunk in append mode, so without that
guard a second run would quietly double every row of the previous one.

---

## Known issues, for whoever picks this up next

- **The shipped `.smi` has no identifiers.** It is the file that was actually
  screened, so it is kept here for provenance, but it carries SMILES only. That
  makes a docking hit impossible to trace back to a compound or a plant without
  re-deriving the mapping. Regenerate it with `extract_smiles.py`, which writes
  `SMILES <TAB> identifier`, before using it for anything new.
- **Six taxa are missing relative to the source.** The paper reports 224 taxa
  (145 W, 3 C, 49 CW, 27 E); this list has 218 (140 W, 3 C, 49 CW, 26 E). The
  gap is five wild and one endemic taxon, presumably lost when the table was
  transcribed from the PDF. Worth recovering from Table 3 of the paper.
- **The compound count does not match the manuscript either.** The `.smi` here
  holds 8,596 unique SMILES while the manuscript reports 8,245 molecules. The
  two were probably produced from different COCONUT exports or with different
  deduplication. Record the COCONUT version you use.
- **Two family assignments were corrected** relative to the source table; the
  species names themselves are untouched:
  - `Scrophularia` → `Scrophulariaceae` for *Scrophularia chrysantha*
    (the genus name had been entered in the family column)
  - `Polygonaceae` → `Portulacaceae` for *Portulaca oleracea*
- **`Compositae` and `Leguminosae`** are kept as the source wrote them. They are
  valid conserved names for Asteraceae and Fabaceae; if you join this table
  against another dataset, normalise them first.
- **Species that return no compounds are not necessarily absent from COCONUT.**
  They may be recorded there under a synonym. The filter prints how many species
  produced no hit; if that number is large, check a few by hand against the
  COCONUT web search before concluding anything.

---

## Source of the plant list

> Sargın, S.A. (2021). Potential anti-influenza effective plants used in Turkish
> folk medicine: A review. *Journal of Ethnopharmacology*, 265, 113319.
> https://doi.org/10.1016/j.jep.2020.113319

The species list in `data/` is a transcription of the taxa in that review,
restructured into machine-readable columns. The paper itself is not
redistributed here; please cite it if you use this list.

COCONUT should be cited separately:

> Sorokina, M., Merseburger, P., Rajan, K., Yirik, M.A., Steinbeck, C. (2021).
> COCONUT online: Collection of Open Natural Products database.
> *Journal of Cheminformatics*, 13, 2.
