# Project 02: one ligand against many kinases

> **Status: outline only.** This project has not been reviewed yet. The status below comes from the code of the pilot notebook, [`main.ipynb`](main.ipynb). Its results have not been checked or rerun, so this README gives no numbers yet.

Project 01 asked which residues of **one protein** many ligands interact with. Project 02 turns the question around: how does **one ligand** bind to **many proteins**?

## Table of contents

- [Objective](#objective)
- [Approach](#approach)
- [Contents](#contents)
- [Where it stands](#where-it-stands)
- [Open questions](#open-questions)
- [Future directions](#future-directions)

## Objective

The aim is to use `plipify` to find which interactions a ligand keeps across a protein family and which depend on the protein. Interactions that only some proteins make are the ones that explain **selectivity**.

Kinases are the test case:

- Most kinase ligands bind the same ATP pocket.
- [KLIFS](https://klifs.net) numbers every kinase pocket on the same 85 positions. For example, position 45 is always the gatekeeper and 46–48 are the hinge. Interactions can therefore be compared position by position across kinases. Project 01 needed a sequence alignment for this step.

The example ligand is staurosporine (`STU`), a promiscuous inhibitor that binds dozens of kinases.

## Approach

The planned workflow. [Where it stands](#where-it-stands) says how much of it the pilot notebook already does.

1. **Retrieve:** every KLIFS structure that contains the ligand, keeping one structure per kinase (the best by KLIFS quality score).
2. **Prepare:** quality checks, protonation with `reduce`, and handling of modified residues (e.g. MSE → MET).
3. **Analyze:** get each kinase's PLIP interactions, map them to the KLIFS positions, then count over kinases how often each position is contacted (hotspots).
4. **Compare:** list the positions where only some kinases interact, and cross-check the results against KLIFS's own interaction fingerprints.
5. **Figures:** the pocket profile over the 85 positions, and a kinase × position matrix.

## Contents

| File | What it is |
|---|---|
| [`main.ipynb`](main.ipynb) | The **pilot notebook**: the first version of the workflow, for one ligand (`LIGAND = "STU"`) |
| `data/`, `output/` | Downloaded structures and generated figures and tables, one folder per ligand. Git ignores both folders |

**Claude test notebook (not included).** Ben also created a notebook with Claude, as a test environment for what this project could produce. Its results are very inaccurate, so neither it nor its executive summary is part of the repository, and nothing in this README is based on them.

## Where it stands

`main.ipynb` goes through steps 1–4 of the [Approach](#approach) in a first form:

| Step | What `main.ipynb` does | Still missing |
|---|---|---|
| 1. Retrieve | Gets every human KLIFS structure with `STU` through `opencadd` (`klifs.structures.by_ligand_expo_id`), keeps the first structure of each kinase and downloads it as PDB | Choosing the best structure by quality score (a `TODO` in the notebook) |
| 2. Prepare | Protonates every structure with `reduce`, because PLIP's own protonation gets ligands such as `STU` wrong | Quality checks and modified residues. A `TODO` notes that KLIFS's PDB downloads may have wrong residue numbers, so converting KLIFS's mol2 files might be needed instead |
| 3. Analyze | `plipify.core.Structure.from_pdbfile(path, ligand_name=LIGAND)`, keeps structures with exactly one binding site of the ligand, maps residues to KLIFS pocket positions, then `plipify.fingerprints.InteractionFingerprint().calculate_fingerprint(..., residue_indices=pocket_mappings)` | A hotspot definition |
| 4. Compare | Gets KLIFS's own interaction fingerprints for the same structures and compares them with the `plipify` fingerprint | Which positions differ between kinases |
| 5. Figures | `fingerprint_barplot`, `fingerprint_heatmap`, `fingerprint_table` and `fingerprint_nglview` from `plipify.visualization` | Publication figures (the section is marked "TBD") |

## Open questions

These need a domain expert, and the answers can change the results:

- **`STU` protonation:** is the N4 amine charged, and should its contacts count as salt bridges?
- **Hotspot definition:** should hotspots come from PLIP alone, or only where PLIP agrees with KLIFS? Which threshold (e.g. contacted in at least half of the kinases)?
- **Structure choice:** is the KLIFS quality score the right way to choose one structure per kinase?
- **Scope:** which kinases belong in the set, e.g. lipid kinases next to protein kinases?
- **KLIFS fingerprint:** confirm the bit order before the comparison is cited.

## Future directions

<!-- TODO: add more once the project has been reviewed. -->

- **Review the pilot:** run `main.ipynb` in the pixi environment and check its results, so this README can give real numbers.
- **A second ligand,** e.g. imatinib (`STI`), to show that the method works beyond `STU`.
- **Robustness:** check whether the hotspots hold with other structure choices, thresholds and protonation methods.
- **Selectivity interpretation:** connect the variable positions to the residues found there, e.g. the gatekeeper size or the DFG state.
- **Other protein families** that have a common pocket numbering, beyond kinases.
- **Reproducibility:** save the KLIFS data snapshot, add `opencadd` to the pixi environment (it is not in `pixi.toml` yet), and move the reusable steps (KLIFS cleanup, structure selection, per-kinase fingerprints) into `plipify` with tests.
