# Project 01: technical README

> **Who this is for.** The working document for discussing the method, results and open problems of project 01 (Andrea, Hamza and contributors). To **install and run** the project, see the [project README](../README.md).
>
> Two companion pages: [environment.md](environment.md) for how pixi, the VS Code kernel and the container are set up, and [roadmap.md](roadmap.md) for applications, positioning against other tools and the API sketch.

## In short

`plipify` combines the protein–ligand interactions of many structures of the **same protein** into one cumulative interaction fingerprint, which shows which residues are interaction hotspots. The project has two applications: **xchem** (any XChem target) and **fragalysis** (the Mpro Moonshot application, the example here).

| | |
|---|---|
| **Dataset** | 558 SARS-CoV-2 Mpro structures from the COVID Moonshot / Fragalysis screen, pinned to the 2022-01-24 file list |
| **Result** | 65 interacting positions, 2,696 interactions, **19 hotspots** holding 96% of them |
| **Top hotspots** | E166 (785), H41 (409, nearly all π-stacking), N142 (308), M165 (269) — they include the catalytic dyad and the oxyanion hole |
| **Status** | Runs end to end in about 5 minutes; last full run 2026-12-08 |
| **Biggest caveats** | Contacts with the dimer's second chain are not counted [K1]; structures are protonated twice [K2]; 29 of 587 structures are skipped — 23 because their ligand is not called `LIG`, 6 for holding two ligand copies [K3] |

## Decisions we need

The open calls, each linked to the detail. The first two are the ones to settle first: neither has a preferred answer yet.

| For | Question | Why it matters |
|---|---|---|
| **Andrea, Hamza** | **How do we solve the index problem?** Argmax ("majority") numbering or a reference structure, and if a reference, how is it chosen? [Open question 1](#1-solving-the-index-problem-argmax-majority-numbering-vs-a-reference-structure) | This is the one with no clear approach. `reference="auto"` works for Mpro, but the heuristic ignores numbering conventions, structure quality and wild-type status [K6], and a reference drops every position it lacks [K5]. The alternative, argmax, needs no choice but matches no real structure. A canonical numbering such as UniProt is a third option we have not tried |
| **Andrea, Hamza** | **Should there be a `relatedness` flag?** [Open question 2](#2-a-flag-for-how-closely-related-the-dataset-is) | How similar the structures are should decide the substitution matrix, the alignment tool and the default `min_consensus`. Mpro is nearly invariant, so the current settings are tuned for one end of that range and would not transfer to orthologues or a protein family. One flag (`"close"`, `"average"`, `"distant"`) could carry those presets |
| **Andrea** | **Is the hover heatmap worth adopting?** The `fragalysis-all-inclusive.ipynb` prototype adds a hover table: pointing at a position shows which amino acids sit there, how many structures carry each, and how many of those interact — the per-residue profile behind the single number in the heatmap. On branch `project01-review-all-inclusive`, [described here](#fragalysis-all-inclusiveipynb-a-conceptual-extension) | It answers "why is this position's count what it is?" without reading the CSV. Worth a look before we decide whether it belongs in the main notebook |
| **Andrea** | What will `plipify` be used for downstream? [Open question 4](#4-question-for-andrea-what-will-plipify-be-used-for-downstream) | It decides the defaults, the outputs and which of the questions above matter at all |
| **Both** | Should the two-ligand structures, and the 23 whose ligand is not named `LIG`, be included? [K3](#known-issues) | 29 of 587 structures are skipped today. The 23 are all `Mpro-z`, the only non-SARS-CoV-2 sequences in the set, so including them would change how much variation the alignment has to handle |
| **Both** | Should the hotspot cut-off scale with the dataset? [K8](#known-issues) | A fixed "> 5 interactions" means opposite things on 20 structures and on 558. A fraction of structures would scale; see the suggestion under [K8](#known-issues) |

## Table of contents

- [In short](#in-short)
- [Decisions we need](#decisions-we-need)
- [Legend](#legend)
- [Contents](#contents)
- [Workflow](#workflow)
  - [1. Retrieve the data](#1-retrieve-the-data)
  - [2. Prepare the structures](#2-prepare-the-structures)
  - [3. Load the structures into `plipify`](#3-load-the-structures-into-plipify)
  - [4. Compute the cumulative interaction fingerprint](#4-compute-the-cumulative-interaction-fingerprint)
  - [5. Visualize](#5-visualize)
- [Data](#data)
- [Results](#results)
- [Known issues](#known-issues)
- [Solved issues](#solved-issues)
- [Open questions](#open-questions)

Separate pages: [environment.md](environment.md) · [roadmap.md](roadmap.md) · [consensus-scoring.md](consensus-scoring.md)

## Legend

| Notation | Meaning |
|---|---|
| **[K3]**, **[K1]**, … | A **known issue**: an open problem, listed under [Known issues](#known-issues) |
| **[S1]**, **[S2]**, … | A **solved issue**: a problem found earlier and fixed or worked around, listed under [Solved issues](#solved-issues) |

A tag at the end of a step or table row means the issue affects that step.

## Contents

Paths are relative to `projects/01/`.

| File | What it is |
|---|---|
| `README.md` | The user-facing README: install the environment and run the notebooks |
| `fragalysis.ipynb` | Main notebook, the Mpro Moonshot application: Mpro structures from Fragalysis → interaction fingerprint → plots and 3D figures |
| `fragalysis-legacy.ipynb` | The earlier version of `fragalysis.ipynb`, kept for comparison. It imports `plipify.fingerprints_legacy`, a frozen copy of `fingerprints.py` from before the [S1]/[S2] fixes (commit `d4b1062`), so it reproduces the original results. The same behaviour is available from the current module with `min_consensus=1.0, residue_numbers=False` |
| `fragalysis-all-inclusive.ipynb` | **On branch `project01-review-all-inclusive`, not on this branch.** See below |
| `xchem.ipynb` | The same workflow for any target from XChem |
| `20210707_Mprodata.txt`, `20220124_Mprodata.txt` | Lists of the files in the Mpro archive on those dates, used to pin the dataset |
| `figures/` | Figures for the READMEs (git-tracked, unlike `output/`) |
| `data/` | Input data (see [Data](#data)) |
| `output/` | Figures and tables written by the notebooks (git-ignored) |

**Documentation (`docs/`)**

| File | What it is |
|---|---|
| `docs/technical-readme.md` | This file: method, results, known and solved issues, open questions |
| `docs/environment.md` | The pixi environment, the tasks, the VS Code kernel and the container |
| `docs/roadmap.md` | Candidate applications, positioning against other tools, and the API sketch |
| `docs/consensus-scoring.md` | Four alternatives to the current consensus rule, with their formulas |

### `fragalysis-all-inclusive.ipynb`: a conceptual extension

This notebook is a conceptual extension of `fragalysis.ipynb` for future iterations. It counts **every** interaction of all 558 structures at every kept position, using `min_consensus=0.9` and `mask_mismatches=False`.

- **Not needed for the current application:** it adds an interactive hover table, which shows for each position which amino acids sit there, how many structures carry each and how many of those interact. It also adds a per-amino-acid breakdown CSV. Both are useful for exploring a dataset, but `fragalysis.ipynb` doesn't need them.
- **Fits into the current workflow:** it introduced **reference numbering** (`reference=...`, see [Open question 1](#1-solving-the-index-problem-argmax-majority-numbering-vs-a-reference-structure)). This has been brought into this branch's `calculate_fingerprint`, and `fragalysis.ipynb` uses it with a single argument, `reference="auto"`.
- **Not brought over:** `mask_mismatches` is not on this branch yet.

## Workflow

The steps follow `fragalysis.ipynb`. Every `plipify` call is named with the module it comes from. Tags such as [K1] or [S3] at the end of a step point to a known or solved issue (see [Legend](#legend)).

### 1. Retrieve the data

- **Download:** the Mpro archive (`Mpro.zip`, ~4.1 GB) comes from Zenodo (see [Data](#data)). The original Fragalysis download link has returned a 502 error since October 2021 [S4]. The notebook skips the download if the PDBs are already in `data/Mpro/aligned/`.
- **Structures:** each crystal is a prealigned PDB, `data/Mpro/aligned/<crystal>/<crystal>_bound.pdb`, with the ligand named `LIG`.
- **Pinning the dataset:** the archive keeps growing, so only the files listed in `20220124_Mprodata.txt` are used [K13].

### 2. Prepare the structures*

- **Split by chain:** Biopython (`PDBParser`, `PDBIO`) writes each crystal's ligand-bearing chain to its own file, `*_bound_chain<X>.pdb`, so that each file has one binding site [K1].
- **Protonate:** Amber's `reduce` adds hydrogens and writes `*_bound_chain<X>_wH.pdb`. PLIP's built-in protonation (OpenBabel) can protonate some ligands and residues wrongly [K2].

\*These steps use Biopython and external tools, not `plipify`.

### 3. Load the structures into `plipify`

- **`plipify.core.Structure.from_pdbfile(path, ligand_name="LIG")`** reads each protonated file and runs PLIP on it. Each `Structure` holds:
  - its residues,
  - its sequence (`Structure.sequence()`, with `-` for unresolved residues),
  - its PLIP binding sites (`Structure.binding_sites`).
- **One binding site only:** structures where PLIP does not find exactly one binding site are skipped (29 of 587). That leaves **558 structures** [K3].
- **No filters:** the old "rudimentary" length and gap filters are switched off, so every remaining structure is used (see below).

#### Why the length and gap filters were removed

The earlier version of `fragalysis.ipynb` curated the structures the way a consensus-sequence workflow curates sequences before aligning them. That workflow is Step 1 of "Curate sequence set" in the figure below, which removes sequences that deviate from the median length. The last commit with these filters active is `1a6225b` (2022-02-11). It kept only structures that met both conditions:

- **Length:** sequence length within one standard deviation of the median (median 304, SD 1.5 residues).
- **Gaps:** no unresolved residues.

Together the two filters cut the set from **558 to 417 structures** [S3].

![Workflow for generating a consensus sequence, from Sternke, Tripp & Barrick (2020), Fig. 3](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/8a8d/8098710/15d6b92cd668/nihms-1689712-f0003.jpg)

**Figure 1. Consensus-sequence curation, as published.** *The step this project dropped is the first one, "Curate sequence set": removing sequences that deviate from the median length. Steps 2 and 3, the per-column consensus and the insertion filter, are what `min_consensus` and the reference numbering do instead. From Sternke M, Tripp KW, Barrick D. "The use of consensus sequence information to engineer stability and activity in proteins." Methods Enzymol. 2020;643:149–179. [doi:10.1016/bs.mie.2020.06.001](https://doi.org/10.1016/bs.mie.2020.06.001), Fig. 3 ([PMC8098710](https://pmc.ncbi.nlm.nih.gov/articles/PMC8098710/)).*

**Following Hamza's instruction, structures are no longer removed for deviating from the median length, so that as many structures as possible are included.** The variation is now handled at single positions instead of by dropping whole structures:

| Problem the old filters avoided | How it is handled now | Matching step in the figure above |
|---|---|---|
| Mutants and homologues with a different amino acid at a position | `min_consensus`: only the structure that differs goes uncounted at that position | Generate the sequence of most-frequent residues |
| Insertions (e.g. `Mpro-z5gwy`) | Insertion columns are left out, and rows are numbered by residue (`residue_numbers` or `reference`) | Filter insertions (remove highly gapped positions) |
| Unresolved residues (gaps) | A structure counts as a gap at the positions it lacks, and still counts everywhere else | — |

`fragalysis.ipynb` still has the old cells under "Rudimentary filters (no longer used)" as a sanity check. They now keep all 558 structures.

### 4. Compute the cumulative interaction fingerprint

`plipify.fingerprints.InteractionFingerprint().calculate_fingerprint(structures, ...)` does three things:

1. **Align the sequences.** `InteractionFingerprint.calculate_indices_mapping(structures, min_consensus, reference)` aligns all sequences with **MUSCLE** (`muscle -align`). It then maps every alignment column to the residue each structure has at that column [K9], [S6].
2. **Fingerprint each structure.** For every structure and every kept position, PLIP's interactions are counted per type:
   - hydrophobic
   - hydrogen bond, donor and acceptor
   - salt bridge
   - π-stacking
   - π-cation
   - halogen bond
   - water bridge
3. **Add them up.** The per-structure counts are summed into one table: rows are residue positions, columns are interaction types.

The flags that control the alignment and the row labels:

| Flag | Value in `fragalysis.ipynb` | What it does |
|---|---|---|
| `min_consensus` | `0.95` (default `0.9`) | A column is kept if at least this fraction of the structures with a residue there share one amino acid. Structures with a different amino acid count as a gap at that column only. `1.0` is the old "all must agree" rule [K4]. |
| `reference` | `"auto"` | Numbers the rows like the residues of one reference structure (see [Open question 1](#1-solving-the-index-problem-argmax-majority-numbering-vs-a-reference-structure)). Columns where the reference has no residue are left out, with a printed note [K7], [K5], [K6]. Accepted values: `None`, `"auto"`, a position in `structures`, the start of an identifier, or a `Structure`. |
| `residue_numbers` | not used (default `True`) | Used only when `reference=None`. Each row takes the residue number that most structures have at that column. Columns that fewer than half of the structures have (insertions) are left out [K10]. `False` gives raw alignment columns. |
| `ensure_same_sequence` | `False` | If `True`, checks that every structure has the same residue at each position. |
| `as_dataframe`, `labeled` | `True` | Return a labelled `pandas.DataFrame`. |
| `remove_non_interacting_residues`, `remove_empty_interaction_types` | `True` | Drop all-zero rows and columns. |

The result, `fp`, has one row per residue number and one column per interaction type. The notebook then keeps **hotspots**, which it defines as positions with more than 5 interactions in total (`fp_focused`) [K8].

### 5. Visualize

All visualizations come from `plipify.visualization`:

| Function | Output |
|---|---|
| `fingerprint_barplot(fp_focused)` | Stacked bar plot of interactions per residue and type |
| `fingerprint_heatmap(fp_focused, cmap="YlGnBu")` | Heatmap of residues × interaction types |
| `fingerprint_table(fp_focused, structure=...)` | Coloured table. The structure supplies the residue names, e.g. `E166` |
| `nglview_color_side_chains_by_frequency(fp_focused, pdb)` | NGLView 3D view, with side chains coloured by interaction frequency |
| `fingerprint_nglview(fp_focused, structure)` | NGLView 3D view of the interactions on one complex |
| `fingerprint_writepdb(fp, structure, output_path, ligand=True, summed=True)` | One PDB per interaction type plus one with all types summed. The counts go in the B-factor column |
| `PymolVisualizer(pdb).set_style()`, `.create_image(...)`, `.render(...)` | PyMOL images of those PDBs, saved to `output/Mpro/` [K11] |

The 3D figures are drawn on `Mpro-P1788_0A` [K12]. `Structure.to_dataframes()` shows PLIP's raw interaction data for that one complex.

## Data

The structures come from the **Fragalysis Mpro example data** of Diamond Light Source, deposited on Zenodo by Rachael Skyner (see [Citations](#citations)). Most of them are crystal structures from the XChem fragment screen of SARS-CoV-2 Mpro and the COVID Moonshot that followed it (`Mpro-x…`, `Mpro-P…`). Twelve are public PDB structures that Fragalysis includes for comparison (`Mpro-z…`, e.g. 5GWY from HCoV-NL63 and 2Q6G from SARS-CoV). The notebook downloads it as `Mpro.zip` (~4.1 GB) and unzips it to `data/Mpro/`:

| Path | What it is | Used by `fragalysis.ipynb` |
|---|---|---|
| `aligned/<crystal>/` | Prealigned PDBs per crystal (`_bound.pdb`, `_apo.pdb`, ligand `.mol`/`.sdf`, SMILES, maps), plus the split and protonated files the notebook writes | Yes |
| `crystallographic/` | Raw crystallographic files (PDB, event maps) | No |
| `metadata.csv` | One row per crystal: name, SMILES, alternate name, site | No |
| `Mpro_cocrystallisation.csv`, `Mpro_soaks.csv`, `Mpro_compound_tracker_*` | Experiment and compound tracking tables | No |

### Citations

- **Mpro structures (Fragalysis example data):** Skyner R. *Fragalysis Example Data (Mpro)*, v0.0.1. Zenodo, 2021. [doi:10.5281/zenodo.4657237](https://doi.org/10.5281/zenodo.4657237). The notebook downloads `Mpro.zip` from [record 5226381](https://doi.org/10.5281/zenodo.5226381), which hosts the same file (identical MD5, `3dd8c8164a0323df547788e48ec57b35`).
- **COVID Moonshot:** Boby ML, Fearon D, Ferla M, Filep M, Koekemoer L, Robinson MC; COVID Moonshot Consortium; Chodera JD, Lee AA, London N, von Delft A, von Delft F, et al. Open science discovery of potent noncovalent SARS-CoV-2 main protease inhibitors. *Science*. 2023;382(6671):eabo7201. [doi:10.1126/science.abo7201](https://doi.org/10.1126/science.abo7201). PMID 37943932; PMCID PMC7615835.
- **PLIP:** Schake P, Bolz SN, Linnemann K, Schroeder M. PLIP 2025: introducing protein–protein interactions to the protein–ligand interaction profiler. *Nucleic Acids Res*. 2025;53(W1):W463–W465. [doi:10.1093/nar/gkaf361](https://doi.org/10.1093/nar/gkaf361).
- **Consensus-sequence workflow (figure above):** Sternke M, Tripp KW, Barrick D. *Methods Enzymol*. 2020;643:149–179. [doi:10.1016/bs.mie.2020.06.001](https://doi.org/10.1016/bs.mie.2020.06.001).

<!-- TODO: also cite MUSCLE 5 and reduce? Suggested, to verify: Edgar RC, Nat Commun 2022;13:6968, doi:10.1038/s41467-022-34630-w (Muscle5); Word JM et al., J Mol Biol 1999;285:1735–1747, doi:10.1006/jmbi.1998.2401 (reduce). -->

## Results

These results come from a full run of `fragalysis.ipynb` in the pixi environment (MUSCLE 5.3, `PYTHONHASHSEED=0`) on **2026-12-08**. All figures and CSVs in [`figures/results/`](../figures/results) come from that run.

**The run before it, on 2026-12-06, did not give exactly the same counts** [K14]. Same environment, same seed, and the 587 protonated input files untouched since 2026-11-02, so the inputs were identical:

| | 2026-12-06 | 2026-12-08 (recorded here) |
|---|---|---|
| Interacting positions (rows of `fp`) | 64 | 65 |
| Interactions in total | 2,697 | 2,696 |
| H-bond (donor) / H-bond (acceptor) / water bridge | 995 / 186 / 1 | 994 / 185 / 2 |
| Hotspots [K8] | 19 positions, 2,595 interactions | 19 positions, 2,593 interactions |
| E166 | 785 (351 hydrophobic, 395 donor, 38 acceptor) | 785 (351 hydrophobic, 394 donor, 39 acceptor) |

Every hotspot residue, their ranking, and H41's 336 π-stacking contacts are identical. What moved is three hydrogen bonds: one donor and one acceptor contact were counted as a water bridge instead, which also lifted one previously empty position into `fp`.

### From structures to one fingerprint

Each of the 558 structures gives its own interaction fingerprint, and the 558 fingerprints are summed into one cumulative fingerprint:

| Step | Count |
|---|---|
| Crystal chains in the pinned archive (`20220124_Mprodata.txt`) | 587 |
| With exactly one PLIP binding site [K3] | **558**: 186 `Mpro-P`, 360 `Mpro-x`, 12 `Mpro-z` |
| Skipped [K3] | **29**: 23 with no binding site (all `Mpro-z`, whose ligand is not named `LIG`), 6 with two |
| Unique sequences among them | 24 |
| Reference chosen by `reference="auto"` [K6] | `Mpro-x0771_0A` |
| Alignment columns left out because the reference has no residue there | 3: column 156 (the `Mpro-z5gwy` insertion), 306 and 307 (the shifted C-terminus, [K9]) |
| Interacting positions (rows of `fp`) | **65** |
| Interactions in total | **2,696** |
| Hotspots: positions with more than 5 interactions [K8] | **19** positions, holding 2,593 interactions (96%) |

By interaction type, the total breaks down as:

| Hydrophobic | H-bond (donor) | π-stacking | H-bond (acceptor) | π-cation | Halogen | Salt bridge | Water bridge |
|---|---|---|---|---|---|---|---|
| 1,136 | 994 | 338 | 185 | 19 | 12 | 10 | 2 |

### Hotspots

![Hotspot table: the 19 positions with more than 5 interactions, as residues by interaction type, with E166 and H41 far darker than the rest](../figures/results/fingerprint_hotspots.png)

**Figure 2. Cumulative interaction fingerprint of the 19 hotspots** (`fragalysis.ipynb`, 2026-12-08 run; 558 structures). *Coloured by count. Two things to notice: E166 dominates the table, and its contacts are split between hydrophobic and donor hydrogen bonds; H41's column is almost entirely π-stacking, the only position where that interaction appears at all.*

The eight largest hotspots are:

| Residue | Interactions | Mostly |
|---|---|---|
| E166 | 785 | hydrophobic and hydrogen bonds |
| H41 | 409 | π-stacking (336) |
| N142 | 308 | hydrophobic |
| M165 | 269 | hydrophobic |
| S144 | 225 | hydrogen bonds |
| Q189 | 209 | hydrophobic |
| G143 | 132 | hydrogen bonds |
| C145 | 79 | hydrogen bonds |

They include the catalytic dyad (H41, C145) and the oxyanion hole (G143, S144, C145).

The tables are written by the "Save the fingerprint tables for publication" cell of `fragalysis.ipynb`, as PNG (300 dpi) and CSV:

- [`fingerprint_hotspots.csv`](../figures/results/fingerprint_hotspots.csv)
- [`fingerprint_all.csv`](../figures/results/fingerprint_all.csv)

<details>
<summary>All 65 interacting positions</summary>

![Table of all 65 interacting positions, where most rows hold only a handful of interactions](../figures/results/fingerprint_all.png)

**Figure 3. The complete fingerprint, all 65 interacting positions** (`fragalysis.ipynb`, 2026-12-08). *The tail is what the hotspot cut-off removes [K8]: 46 of the 65 positions hold 4% of the interactions between them.*

</details>

<details>
<summary>Heatmap of the hotspots (<code>fingerprint_heatmap</code>)</summary>

![Heatmap of the 19 hotspots, residues by interaction type, in which the hydrophobic and donor hydrogen-bond columns carry nearly everything](../figures/results/heatmap_hotspots.png)

**Figure 4. Hotspot heatmap** (`fragalysis.ipynb`, 2026-12-08). *The same numbers as Figure 2, drawn by `fingerprint_heatmap`. It makes the column imbalance obvious: hydrophobic contacts and donor hydrogen bonds account for 2,066 of the 2,593 hotspot interactions, while water bridges, salt bridges and halogen bonds are nearly empty.*

</details>

### Comparison with `fragalysis-legacy.ipynb`

The legacy notebook has the same hotspot table, with rows labelled by residue, in the cell "Highlight fingerprints that have more than 5 interactions". It was run in the pixi environment (MUSCLE 5.3, `PYTHONHASHSEED=0`) on 2026-12-06, without its 3D view cells:

| | `fragalysis.ipynb` | `fragalysis-legacy.ipynb` |
|---|---|---|
| Fingerprint module | `plipify.fingerprints` | `plipify.fingerprints_legacy` (commit `d4b1062`) |
| Structures in the fingerprint | **558** | **416**: length and gap filters (558 → 417) [S3], then `structures[1:]` |
| Interacting positions (rows of `fp`) | 65 | 59 |
| Interactions in total | 2,696 | 1,655 |
| π-stacking interactions | 338 | 1 |
| Hotspots (more than 5 interactions) | 19 | 15 |

![Legacy hotspot table: 15 positions, with no row for H41 and far smaller counts throughout](../figures/results/legacy_fingerprint_hotspots.png)

**Figure 5. Hotspot table from the legacy workflow** (`fragalysis-legacy.ipynb`, 2026-12-06 run; 416 structures). *The same analysis before the [S1] and [S3] fixes, and the comparison for Figure 2. What to look for is what is missing: there is no H41 row at all, because one mutant structure removed the position for everyone, and every count is lower because the filters had dropped a quarter of the structures.*

The table is in [`legacy_fingerprint_hotspots.csv`](../figures/results/legacy_fingerprint_hotspots.csv). The PNG was drawn from the run's table with the same `save_fingerprint_table` function as in `fragalysis.ipynb`.

Four of the 19 hotspots are missing from the legacy table:

- **H41 and S46 [S1]:** `structures[1:]` is meant to leave out the H41A mutant `Mpro-z2q6g_0A`, but it drops whichever structure comes first, and that depends on the order of the files on disk. On this run it dropped `Mpro-P1701_0A`, and `Mpro-z2q6g_0A` stayed in. Under "all must agree", its Ala41 removes position 41 for all 416 structures, so the H41 hotspot (409 interactions, 336 of them π-stacking) disappears. Its SARS-CoV residues remove positions 46, 88, 94, 134 and 286 in the same way.
- **H172 and T190:** both are in the legacy fingerprint, but with 1 and 3 interactions. The 142 structures removed by the filters bring them to 6 each.

The row labels are correct here despite [S2]: the length filter removed `Mpro-z5gwy` (300 residues), the only structure with an insertion, so the alignment columns equal the residue numbers.

### Hotspots in 3D

`fingerprint_writepdb` writes the interaction counts into the B-factor column of `Mpro-P1788_0A` [K12], and `PymolVisualizer` colours each residue from white (no interactions) to the interaction type's colour (most interactions). The images below show all interaction types summed.

| With ligand | Without ligand |
|---|---|
| ![The Mpro binding site with its ligand, side chains shaded from white to dark by interaction count](../figures/results/pymol/summed_interactions_pymol_image.png) | ![The same pocket without the ligand, showing the shaded residues that line it](../figures/results/pymol/summed_interactions_pymol_image_no_ligand.png) |

**Figure 6. Hotspots in 3D, all interaction types summed** (`fragalysis.ipynb`, 2026-12-08; drawn on `Mpro-P1788_0A`). * The darkest side chains are the hotspots of the table above, and they line the pocket on both sides rather than clustering on one face: the 558 ligands are contacting the same walls, which is the result the whole analysis is after.*

<details>
<summary>One image per interaction type</summary>

**Figure 7. One 3D render per interaction type** (`fragalysis.ipynb`, 2026-12-08). *Each is scaled to its own maximum. The pair worth comparing is hydrophobic and `hbond-don`, which shade many residues, against `waterbridge` and `saltbridge`, which shade almost none.*

| | | |
|---|---|---|
| ![hydrophobic](../figures/results/pymol/hydrophobic_pymol_image.png)<br>hydrophobic | ![hbond-don](../figures/results/pymol/hbond-don_pymol_image.png)<br>hbond-don | ![hbond-acc](../figures/results/pymol/hbond-acc_pymol_image.png)<br>hbond-acc |
| ![pistacking](../figures/results/pymol/pistacking_pymol_image.png)<br>pistacking | ![pication](../figures/results/pymol/pication_pymol_image.png)<br>pication | ![halogen](../figures/results/pymol/halogen_pymol_image.png)<br>halogen |
| ![saltbridge](../figures/results/pymol/saltbridge_pymol_image.png)<br>saltbridge | ![waterbridge](../figures/results/pymol/waterbridge_pymol_image.png)<br>waterbridge | |

</details>

## Known issues

Open problems, all in one place. Problems already fixed are under [Solved issues](#solved-issues).

**Ordered by importance:** first by how much each changes the Mpro fingerprint today, then by how much it would matter as soon as the dataset is less uniform than Mpro (another XChem target, orthologues, a protein family). [K1] is the most important, and the numbers follow that order.

| | Issue | Effect on the current Mpro results |
|---|---|---|
| **[K1]** | Contacts with the dimer's second chain are lost | Every structure: the ligand's contacts across the interface are never counted |
| **[K2]** | Structures are protonated twice, by `reduce` and again by PLIP | Every structure; size of the effect unmeasured |
| **[K3]** | 29 of 587 structures are skipped, having no single binding site | 5% of the data: 23 with no `LIG` residue (all `Mpro-z`) and 6 with two ligand copies |
| **[K4]** | A position where variants are common is dropped for everyone | None today; decides which positions exist on varied data |
| **[K5]** | Residues unresolved in the reference are dropped for every structure | None today; cost 4 positions in a 6-structure test |
| **[K6]** | `reference="auto"` ignores numbering, quality and wild-type status | None today; it picks `Mpro-x0771_0A`, which is a sound choice |
| **[K7]** | Inserted residues are not counted | None today: the one insertion carries no contacts |
| **[K8]** | The hotspot cut-off (> 5 interactions) is arbitrary and does not scale with dataset size | Decides which 19 of 65 positions are reported, not the counts |
| **[K9]** | MUSCLE misplaces residues next to unresolved loops | 3 residues and the F305 column; no hotspot affected |
| **[K10]** | Argmax numbering follows the largest group | None: `fragalysis.ipynb` uses `reference` instead |
| **[K11]** | The PyMOL camera view is hard-coded for Mpro | Figures only; must be redone for another target |
| **[K12]** | The representative ligand is mislabelled in the notebook | Wording only |
| **[K13]** | The dataset is pinned to the 2022-01-24 file list | Deliberate: newer structures are ignored |
| **[K14]** | Counts move by one or two between runs, seed fixed | 1 interaction in 2,697 between two runs |
| **[K15]** | `Structure.from_pdbfile` has a no-op `shorthand == "hbond"` at `plipify/core.py:353`, possibly a bug | Unknown: H-bond results look right, so it may be harmless; to be investigated |
| **[K16]** | `calculate_fingerprint` does not cover every combination of its boolean flags | None: the notebook uses one combination; other combinations are untested |

The detail, grouped by how much each tier matters:

### High: they change the Mpro counts now

These affect every structure, or a noticeable share of the data, in the current results.

- **[K1] Contacts with the second chain are lost.** Files are split into single chains, so a ligand's contacts with the other chain of the Mpro dimer are not counted. For example, Ser1 of the other chain lines the S1 pocket.
- **[K2] The structures are protonated twice.** `reduce` adds hydrogens, then `Structure.from_pdbfile` runs PLIP's own protonation as well, because `protonate` defaults to `True` and the notebook doesn't pass `protonate=False`.
- **[K3] 29 of 587 structures are skipped,** because `Structure.from_pdbfile` is asked for exactly one binding site. They split in two, and the two halves have different causes:
  - **23 have no binding site,** and all 23 are `Mpro-z` structures, the public PDB entries Fragalysis includes for comparison. **The cause is the ligand name, not PLIP:** none of the 23 contains a residue called `LIG`, because PDB entries keep the ligand's own chemical-component code. Each of the 23 does carry exactly one non-buffer ligand under such a code — `R30`, `X4P`, `DTZ`, `GQU`, `XFD`, `X4V`, `SDJ`, `R9V`, `XY4`, `XEY`, `XF1`, `XF4`, `XF7`. So the notebook's `ligand_name="LIG"` is what drops them, and they could be recovered by reading the ligand code per structure instead of hard-coding one. That would also raise the `Mpro-z` group from 12 structures to 35, which matters out of proportion to the count: they are the only non-SARS-CoV-2 sequences in the set, so they carry most of the dataset's sequence variation. <!-- TODO: check each of the 13 codes is the intended ligand and not a crystallisation additive, then decide whether to include them. -->
  - **6 have two binding sites,** three crystals in both of their chains: `Mpro-x1101`, `Mpro-x12025` and `Mpro-P0097` (`_0A` and `_1A` each). These hold two copies of the ligand. We need to decide whether to include them, and if so whether both copies count.

### Medium: small for Mpro, large for other datasets

Mpro is almost invariant, so these barely change its fingerprint. With more varied data they decide which positions and interactions are counted at all.

- **[K4] Positions with many variants are dropped for everyone.** `min_consensus=0.95` keeps a position only if 95% of the structures share its amino acid. Rare mutants such as H41A are handled, but a position where variants are common would disappear from `fp` entirely. Argmax also treats every mismatch the same: L→I counts the same as L→D (alternatives are under [Future directions](roadmap.md)).
- **[K5] Residues unresolved in the reference are dropped for every structure.** With `reference`, a position the reference lacks is left out even if other structures interact there. In a 6-structure test, `"auto"` chose a structure without the C-terminus, so positions 303–306 were dropped for all six.
- **[K6] `"auto"` does not consider:**
  - the numbering convention,
  - resolution or structure quality,
  - whether a structure is wild type.

  It can also pick a different reference when the dataset changes. For the full set of 558 structures it picks `Mpro-x0771_0A`, on this branch and on the all-inclusive branch, and leaves out alignment columns 156 (the `Mpro-z5gwy` insertion), 306 and 307 (the shifted C-terminus, [K9]).
- **[K7] Inserted residues are not counted.** Positions that the reference lacks, or that fewer than half of the structures have, are left out. For `Mpro-z5gwy` (HCoV-NL63, one extra residue after 155) this loses nothing, but another dataset could lose real contacts.
- **[K8] The hotspot cut-off (> 5 interactions) is arbitrary and absolute.** It does not change the counts, but it decides which 19 of the 65 positions are reported and drawn. Worse, it does not scale: 5 interactions out of 558 structures is a weak signal, while the same 5 out of 20 structures would be a strong one, so the same number means opposite things on a small and a large dataset.
  - **Ben's suggestion:** make the cut-off a user-facing parameter whose default scales with the dataset, rather than a constant written into the notebook. There are two ways to do that, and they are not the same measure:

    | | What it counts | On the Mpro set | Needs |
    |---|---|---|---|
    | **Scaled count** | The same thing as today, total interactions at a position, but with the threshold set as a share of the dataset, e.g. `0.01 × 558 ≈ 6` | Close to today's result, since the current 5 was chosen for this dataset | Nothing: one line in the notebook |
    | **Frequency** (preferred) | *How many structures contact the position at all*, as a fraction of all structures: "contacted in at least 1% of structures" | Stricter. A position touched by 3 structures making 2 contacts each passes the count rule and fails this one | The per-structure fingerprints, which `calculate_fingerprint(..., cumulative=False)` already returns; the notebook currently uses only the summed table |

    The frequency version is the one worth having, because it is the measure `plipify` is named for and it is scale-free. The absolute count should stay available for anyone who wants the current behaviour.

    **A percentage needs a floor.** On 558 structures 1% is about 6, but on a 20-structure set it is 0.2, so everything would pass. A default of the form `max(2 structures, 1% of N)` keeps it meaningful at both ends. <!-- TODO: run both rules on the Mpro set and compare which positions each selects; it needs cumulative=False, so the notebook has to keep the per-structure fingerprints. -->

    The API sketch carries this as `hotspot_threshold` ([roadmap](roadmap.md#flags-the-user-would-need)).

### Low: edge cases, cosmetic, or already contained

- **[K9] Residues misplaced next to unresolved loops** ([issue #28](https://github.com/volkamerlab/plipify/issues/28)). MUSCLE can put a residue on the wrong side of a stretch with no atoms, because `-` is removed before aligning. None of the affected residues are hotspots, so `fp` loses nothing that matters here:
  - **Loop 44–53:** 3 residues are misplaced. For example, `Mpro-P0207_0B` has C44 but lacks 45–53, and MUSCLE placed C44 in the column of N53. They differ from their column's consensus, so they are masked: not counted, but not miscounted either.
  - **C-terminus:** in 14 structures F305 and Q306 are shifted one column to the right, so that column holds F in 79 structures and Q in 14. At 85% agreement it is below `min_consensus=0.95` and is dropped for all structures, which also removes F305 of the 79 correctly placed ones.
  - **Possible fixes:** map structures that are numbered like the majority by residue number and align only the homologues with MUSCLE, or keep unresolved residues in the MUSCLE input as a placeholder such as `X` instead of removing them (untested: MUSCLE may align `X` unpredictably).
  - **Tests still missing:** a residue at the edge of an unresolved stretch, and numbering that does not start at 1.
- **[K10] Argmax numbering follows the largest group.** `fragalysis.ipynb` uses `reference` instead, so this only matters with `residue_numbers=True`. In a dataset that mixes numbering conventions, row labels follow whichever group is largest. If two rows get the same number, `calculate_fingerprint` raises an error.
- **[K11] The PyMOL camera view is hard-coded** for the prealigned Mpro structures, so it has to be redone for another target.
- **[K12] The representative ligand is mislabelled.** The notebook calls the `Mpro-P1788_0A` ligand "the methoxy lead compound", but its SMILES (`Mpro-P1788_0A_smiles.txt`) has no methoxy group: it is a chloro-tetrahydroisoquinoline carboxamide of isoquinoline with a cyanocyclopropyl sulfonamide. <!-- TODO: fix the label in fragalysis.ipynb, or confirm which compound was meant. -->
- **[K13] The dataset is pinned to the 2022-01-24 file list.** Newer Mpro structures in the archive are ignored. This is deliberate, for reproducibility.
- **[K14] Counts still move by one or two between runs,** even with `PYTHONHASHSEED=0` and identical inputs [S5]. Measured over the 2026-12-06 and 2026-12-08 runs: 2,697 vs. 2,696 interactions, and 64 vs. 65 interacting positions, as one donor and one acceptor hydrogen bond were counted as a water bridge instead ([Results](#from-structures-to-one-fingerprint)). It changes no hotspot and no conclusion, 0.04% of the total, but it means a published number should be quoted from a named run rather than described as *the* count. The remaining source has not been found; the likely candidate is an ordering inside PLIP that does not depend on string hashing, such as iteration over sets of objects, whose order follows memory addresses. <!-- TODO: confirm by running PLIP twice on just Mpro-x0397_0A and diffing its water-bridge and hydrogen-bond lists. -->
- **[K15] A comparison that looks like an assignment in `Structure.from_pdbfile`, possibly a bug** (`plipify/core.py:353`). Inside the loop over `Structure.INTERACTIONS`, the branch `if shorthand == "hbond-acc": shorthand == "hbond"` uses `==` where `=` was probably meant, so it does nothing. Results are unaffected today because `INTERACTIONS` lists the generic `HbondInteraction` (shorthand `"hbond"`), which reads `hbond_features` and `hbond_info` from PLIP's `BindingSiteReport` and is split into `HbondDonorInteraction` and `HbondAcceptorInteraction` by PLIP's `PROTISDON` flag. The `"hbond-don"` entry is skipped by the `continue` on the next line. Neither `HbondDonorInteraction` nor `HbondAcceptorInteraction` is in `INTERACTIONS`, so the `"hbond-acc"` branch looks like dead code left over from an earlier design. <!-- TODO: check with git blame what the branch was meant to do, then delete it or fix it; confirm that no H-bond is counted twice or dropped by comparing the H-bond counts per residue before and after. -->
- **[K16] Some boolean paths in `calculate_fingerprint` are not covered.** `plipify/fingerprints.py` carries the comment `# TODO: Some boolean paths are not covered here! Provide errors or implement missing path.` just before the per-structure loop (line 159; the copy in `docs/reference-walkthrough/fingerprints.py` has it at line 192). The flags are `labeled`, `cumulative`, `as_dataframe`, `remove_non_interacting_residues`, `remove_empty_interaction_types`, `ensure_same_sequence` and `residue_numbers`, and only the combination that `fragalysis.ipynb` passes has been run. The remaining combinations may fail or give a different shape of result without a clear error. <!-- TODO: list which combinations are actually untested (the original author's comment does not say), then either raise a clear error for each unsupported one or implement it, and add a test per combination. -->

## Solved issues

Problems found in earlier versions of the project, and how they were fixed.

- **[S1] One odd structure removed a position for everyone ("all must agree").**
  - *Problem:* a position was dropped for all structures if even one structure had a different amino acid there. Without the length and gap filters, single mutant or homologue chains (e.g. H41A in `Mpro-z2q6g`) removed hotspots such as H41, N142, S144, M165, Q189 and C145, and the total fell from 1658 to 1016 interactions.
  - *Fix:* `min_consensus` (step 4). A position is kept if most structures agree on its amino acid, and only the structures that differ go uncounted there.
- **[S2] Row labels were shifted after an insertion.**
  - *Problem:* rows were numbered by MUSCLE alignment column, not residue number. The extra residue of `Mpro-z5gwy` after 155 pushed every later row one too high, so E166's 785 interactions appeared as "L167", and the PyMOL and NGLView figures coloured the wrong residues (26 of 65 rows).
  - *Test:* `plipify/tests/test_fingerprints.py` checks rows after an insertion (`test_rows_are_residue_numbers_after_insertion`) and the `reference` options (`test_reference_*`, `test_auto_reference_skips_structure_with_insertion`, `test_fingerprint_rows_follow_reference`).
  - *Fix:* rows are numbered by residue, with `residue_numbers=True` (argmax) or `reference` (see [Open question 1](#1-solving-the-index-problem-argmax-majority-numbering-vs-a-reference-structure)). `fragalysis.ipynb` uses `reference="auto"`.
- **[S3] The length and gap filters threw away a quarter of the data.**
  - *Problem:* the old filters (sequence length within one SD of the median, no gaps) cut the set from 558 to 417 structures.
  - *Fix:* removed on Hamza's instruction. Variation is now handled per position (see [step 3](#3-load-the-structures-into-plipify)).
- **[S4] The Fragalysis download link is dead.**
  - *Problem:* Fragalysis's Mpro download has returned a 502 error since October 2021.
  - *Fix (workaround):* the notebook downloads the same archive from Zenodo (see [Data](#data)).
- **[S5] PLIP gave slightly different counts from run to run.**
  - *Problem:* the same files gave ±1–2 interactions per run, because PLIP's choice between equal hydrogen bonds depends on Python's random hash seed.
  - *Test:* PLIP was run on all 558 structures with `PYTHONHASHSEED` set to `0`, to `1` and left random. Each pair of runs differed in 1–2 structures and by up to 1 interaction in total (2725 vs. 2726):
    - `Mpro-x0397_0A` gains or loses an E166 hydrogen bond (donor),
    - `Mpro-z2q6g_0B` gains or loses a Q189 hydrogen bond (acceptor).

    Runs with the same seed gave identical counts.
  - *Fix:* the pixi environment sets `PYTHONHASHSEED=0` (`[activation.env]` in `pixi.toml`), so every `pixi run` and its kernels start from the same seed.
  - *Partly solved only.* Two full runs in the same environment, with the same seed and byte-identical inputs, still differed by one interaction in 2,697 (2026-12-06 and 2026-12-08, see [Results](#from-structures-to-one-fingerprint)). The seed fixes the ordering of string-keyed dicts and sets, which was the variation measured above, but not every ordering PLIP depends on. Tracked as [K14].
- **[S6] MUSCLE took 9–13 minutes for 558 structures.**
  - *Problem:* every run of `fragalysis.ipynb` realigned all 558 sequences, and `fragalysis.ipynb` has no cache.
  - *Fix:* MUSCLE 5.3, in the pixi environment, removes duplicate sequences before aligning. Only 24 of the 558 sequences are unique, so the alignment takes about 1 second.
- **[S7] Tool versions differed between the pixi and uv environments.**
  - *Problem:* the project also had a uv `.venv`, which used the system MUSCLE 5.2 (`/usr/bin/muscle`) and a `reduce` 4.16 built in `/usr/local/bin`, while pixi has MUSCLE 5.3 and `reduce` 4.15. Different `reduce` versions can protonate slightly differently, and MUSCLE 5.2 does not de-duplicate [S6], so counts and run time depended on which environment ran the notebook.
  - *Fix:* on 2026-12-15 the uv `.venv` and the system copies of MUSCLE and `reduce` were removed, and the project 02 dependencies were added to `pixi.toml`. pixi is now the only environment, so a notebook started outside it stops with `muscle` or `reduce` not found instead of quietly using other versions.

## Open questions

### 1. Solving the index problem: argmax ("majority") numbering vs. a reference structure

MUSCLE numbers the fingerprint rows by **alignment column**, which shifted the row labels after an insertion [S2]. There are two fixes:

- **Argmax ("majority") numbering:** `residue_numbers=True`, on this branch, `project01-newlead`. Each row takes the residue number most structures have at that column.
- **Reference numbering:** `reference=...`, introduced on the all-inclusive branch, `project01-review-all-inclusive`, and already brought into this branch. Rows are numbered like the residues of one chosen structure. `fragalysis.ipynb` uses `reference="auto"`.

**"Majority" is really argmax (mode) numbering.** For each kept alignment column, `residue_numbers=True` collects the residue number of every structure with a residue there. The row takes the most frequent one (`Counter(...).most_common(1)`), which is the argmax over residue numbers. That number does not need more than half of the votes. Separately, a column is kept only if more than half of the structures have a residue there; this is the only true majority test.

| | Argmax numbering (`residue_numbers=True`, `reference=None`) | Reference numbering (`reference="auto"`, an index, an identifier or a `Structure`) |
|---|---|---|
| **Row label** | The residue number most structures have at that column | The residue number of one chosen structure at that column |
| **Choice needed** | None | A reference structure, chosen by hand or by the `"auto"` heuristic |
| **Robust to odd structures** | Yes. One structure with an insertion or odd numbering is outvoted | Yes, as long as the reference itself is typical. `"auto"` avoids structures with insertions |
| **Positions left out** | Columns that fewer than half of the structures have (insertions) | Columns where the reference has no residue: insertions in other structures, **and residues unresolved in the reference** [K5] |
| **Matches a real structure** | No. Labels are a consensus, so drawing them on one structure assumes it shares that numbering | Yes. Rows map one-to-one onto the reference, so `fingerprint_writepdb` and NGLView colour exactly its residues |
| **Duplicate row numbers** | Possible in mixed or badly aligned sets; `calculate_fingerprint` then raises an error | Not possible: each reference residue sits in one column |
| **Datasets with mixed numbering** | Labels follow whichever group is largest | Labels follow the chosen protein, which the user controls |
| **Reproducibility** | Changes if the make-up of the dataset changes | Stable while the same reference is used. `"auto"` can switch to another reference if the dataset changes |
| **Explaining it** | Simple: "the usual residue number at this position" | Needs the reference named in every figure and table |

**Main question: how do we choose the proper reference?**

- **How `"auto"` chooses** (`InteractionFingerprint._auto_reference`):
  1. It picks the structure that has the consensus amino acid at the most positions that **most structures share**. Unresolved residues never match, so more complete structures score higher.
  2. On a tie, it picks the structure with the fewest residues at positions most structures lack (insertions), so a structure with an insertion such as `Mpro-z5gwy` is never chosen.
  3. Any remaining tie goes to the first structure in the list.

  What it does not consider is listed in [K6].
- **Open points:**
  - Should the reference instead be a canonical sequence, such as the UniProt numbering?
  - Should the user always name it explicitly?
  - What should happen when the reference is missing a residue that other structures interact with [K5]?
- **Documentation:** all of the flags in the table under [step 4](#4-compute-the-cumulative-interaction-fingerprint) need clear docs, with guidance on when to change the defaults. This covers `min_consensus`, `reference`, `residue_numbers` and `mask_mismatches`.

### 2. A flag for how closely related the dataset is

The best alignment settings depend on how similar the structures are:

| Dataset | Example | What it might need |
|---|---|---|
| Closely related | One protein, rare mutants (Mpro) | A strict `min_consensus`. Insertions are rare. |
| Moderately related | Orthologues, e.g. Mpro from several coronaviruses | Something in between |
| Distantly related | A protein family | A looser substitution matrix, or a structure-based alignment instead of a sequence alignment |

- **Proposal:** add a user-facing flag, e.g. `relatedness="close" | "average" | "distant"`. It would choose:
  - the substitution matrix (e.g. BLOSUM80 / BLOSUM62 / BLOSUM45),
  - the alignment tool (MUSCLE, or another sequence or structural aligner),
  - default `min_consensus` and masking settings.

  The aim is the most informative interaction heatmap for that kind of dataset.
- **To check:**
  - Which of these settings MUSCLE exposes.
  - Whether a different tool is needed for distant sets.
  - How to measure which setting gives the "best" heatmap.

### 3. The heatmap is one configuration out of many

The heatmap in `fragalysis.ipynb` is a single variant of the cumulative fingerprint. It comes from one combination of:

- `min_consensus` (0.95),
- `reference` (`"auto"`),
- `mask_mismatches` (masking on; the flag is on the all-inclusive branch),
- the hotspot cut-off (`fp.sum(axis=1) > 5`),
- the structures included (one binding site per structure, from the 2022-01-24 file list).

Each choice changes which structures and interactions are counted. For later applications, this becomes a combinatorial explosion of possible fingerprints.

- If the best fingerprint is the one built from the **largest number of fingerprints** (structures and interactions), how do we find the settings that maximize it without trying every combination?
- Is "the most structures counted" the right goal at all? Or should we balance coverage against how well positions are aligned?

### 4. Question for Andrea: what will `plipify` be used for downstream?

How do we plan to use `plipify` to support other downstream analyses? The answer decides which of the questions above matter most, and lets us tailor the defaults, outputs and flags to that use. Possible uses:

- comparing interaction profiles between targets,
- selecting fragments,
- feeding fingerprints into machine-learning models,
- guiding docking or design.

