# Project 01: one protein against many ligands

<!-- TODO: one-paragraph summary of the project's goal and main result. -->

`plipify` combines the protein–ligand interactions of many structures of the **same protein** into one cumulative interaction fingerprint. The fingerprint shows which residues are interaction hotspots. The project has two applications:

- **xchem:** any target from XChem.
- **fragalysis:** the Mpro Moonshot application. Its example is the SARS-CoV-2 main protease (Mpro), using 558 structures from the COVID Moonshot / Fragalysis fragment screen.

## Table of contents

Legend, How to run and Workflow are shown in full. The sections from Contents onwards are folded: click **Show section** to open one. To read the page with every section open, see [`docs/README-expanded.md`](docs/README-expanded.md). <!-- collapsed-only -->

- [Legend](#legend)
- [How to run](#how-to-run)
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
- [Future directions](#future-directions)
- [Hypothetical: `fragalysis.ipynb` as an API](#hypothetical-fragalysisipynb-as-an-api)

## Legend

| Notation | Meaning |
|---|---|
| **[K3]**, **[K1]**, … | A **known issue**: an open problem, listed under [Known issues](#known-issues) |
| **[S1]**, **[S2]**, … | A **solved issue**: a problem found earlier and fixed or worked around, listed under [Solved issues](#solved-issues) |

A tag at the end of a step or table row means the issue affects that step.

## How to run

### Environment (pixi)

The environment is defined in [`pixi.toml`](../../pixi.toml) at the repository root and pinned in `pixi.lock`. From the repository root:

```bash
pixi install     # first time only: creates .pixi/envs/default from pixi.lock
pixi run lab     # starts Jupyter Lab; open projects/01/fragalysis.ipynb
pixi run test    # runs plipify's unit tests
pixi run kernel  # registers the Jupyter kernel for VS Code (see below)
```

It provides:

- **Python and PLIP:** Python 3.11 and PLIP 3.0.1 with Open Babel 3.2.1.
- **Alignment and protonation tools:** MUSCLE 5.3 and `reduce` 4.15.
- **Visualization:** PyMOL (open source), NGLView and RDKit (for `xchem.ipynb`).
- **Notebooks and tests:** Jupyter Lab and pytest.
- **`plipify` itself:** installed in editable mode, so changes to `plipify/` apply without reinstalling.
- **A fixed hash seed:** `PYTHONHASHSEED=0`, so PLIP's counts are reproducible [S5].

Only `linux-64` is configured.

**Why pixi:** `plipify` calls two command-line tools that are not Python packages, MUSCLE 5 and `reduce`, as well as compiled chemistry libraries (Open Babel, PyMOL). pixi installs all of them from conda-forge and bioconda together with the Python packages, and pins them in one lock file, so a single `pixi install` rebuilds the same environment on any Linux machine.

**Why not uv?:** uv only installs from PyPI, and MUSCLE and `reduce` are not on PyPI. The Python side would work, because Open Babel, PyMOL and PLIP all have PyPI wheels now. To use uv instead, you would have to:

1. **Declare the dependencies:** add a `pyproject.toml`. `setup.py` declares none (`install_requires` is commented out).
2. **Install MUSCLE 5 yourself:** use the system package manager or a release binary from [rcedgar/muscle](https://github.com/rcedgar/muscle/releases), and put it on `PATH` as `muscle`. MUSCLE 3, which some distributions still ship, does not understand `-align`.
3. **Build `reduce` from source:** use [rlabduke/reduce](https://github.com/rlabduke/reduce) with CMake, and put it on `PATH`.
4. **Note that these two tools are not pinned:** uv only manages <u>***Python***</u> packages, so `uv.lock` cannot record MUSCLE or `reduce`. Each machine can end up with a different version.

The existing uv `.venv` works on this machine only because of steps 2 and 3. It uses `/usr/bin/muscle` 5.2 and a `reduce` 4.16 built in `/usr/local/bin`, while pixi has MUSCLE 5.3 and `reduce` 4.15 [K13].

### Using the environment in VS Code (a Jupyter kernel)

`pixi run lab` needs no setup. VS Code runs notebooks on a **Jupyter kernel**, so the pixi environment has to be registered as one, because the environment is only fully set up when Python starts through `pixi run`. Started any other way, the pixi Python silently falls back to the system `muscle` and `reduce` and has no fixed seed. Register the kernel once, from the repository root:

```bash
pixi run kernel  # installs the Jupyter kernel "Python (plipify-pixi)"
```

This writes `~/.local/share/jupyter/kernels/plipify-pixi/kernel.json`. The kernel starts the environment's Python directly and sets three variables, the same ones `pixi run` sets: `PATH` with the environment first (for `muscle` and `reduce`), `CONDA_PREFIX` and `PYTHONHASHSEED=0`. The file contains absolute paths, so run `pixi run kernel` again if you move the repository.

In VS Code:

1. Reload the window: `Ctrl+Shift+P` → **Developer: Reload Window**.
2. Open the notebook and click the kernel name in the top right.
3. Choose **Select Another Kernel… → Jupyter Kernel… → Python (plipify-pixi)**. Registered kernels are not shown in the first list, which only has the Python environments VS Code found itself (`.venv`, `base`, `default`).

Don't pick `.venv` (the old uv environment), and don't pick `default (.pixi/envs/default/bin/python)` either: that one may start the pixi Python without the environment set up.

**Check the kernel** with a temporary first cell:

```python
import os, sys, shutil, subprocess, plipify
print("python :", sys.executable)
print("plipify:", plipify.__file__)
print("muscle :", shutil.which("muscle"), subprocess.run(["muscle", "--version"], capture_output=True, text=True).stdout.split()[1])
print("reduce :", shutil.which("reduce"), subprocess.run(["reduce", "-version"], capture_output=True, text=True).stderr.split()[0])
print("PYTHONHASHSEED:", os.environ.get("PYTHONHASHSEED"))
```

The kernel is set up correctly when:

- **paths:** `python`, `muscle` and `reduce` are all under `.pixi/envs/default/`,
- **MUSCLE:** the version is `5.3.linux64`,
- **reduce:** the version starts with `reduce.4.15`,
- **seed:** `PYTHONHASHSEED` is `0`,
- **plipify:** it points to this repository's `plipify/` folder, so edits to the library apply immediately.

`/usr/bin/muscle` means the kernel is not using the environment.

### Running `fragalysis.ipynb` step by step

1. **Open a terminal in the repository:**

   ```bash
   cd path/to/plipify
   ```

2. **First time only, build and test the environment:**

   ```bash
   pixi install
   pixi run test     # expect "12 passed"
   ```

3. **Start Jupyter** in one of two ways:
   - **Browser:** `pixi run lab`.
   - **VS Code:** run `pixi run kernel` once, then pick the Jupyter kernel **Python (plipify-pixi)** (see [Using the environment in VS Code](#using-the-environment-in-vs-code-a-jupyter-kernel)).

4. **Open `projects/01/fragalysis.ipynb`.**

5. **Get the data.** The first run downloads `Mpro.zip` (~4.1 GB) from Zenodo and unzips it into `data/Mpro/`. If you already have the archive, copy it into `projects/01/` first, and the notebook will skip the download. The notebook then splits the files by chain and protonates them. All of this is done once; later runs reuse the files.

6. **Run all cells:** **Run → Run All Cells** in Jupyter Lab, or **Run All** in VS Code.

7. **Check the output** against [Results](#results). After the "Generate interaction fingerprint" cell, you should see:
   - `558` structures,
   - a reference of `Mpro-x0771_0A`,
   - 3 positions left out (columns 156, 306 and 307).

   The hotspot table should have 19 rows, with GLU166 = 785.

8. **Find the results** in `projects/01/output/Mpro/`:
   - `tables/`: the fingerprint tables as PNG and CSV,
   - the PyMOL images, `*_pymol_image*.png`,
   - the PDB files with interaction counts in the B-factor column.

**How long it takes:**

- **Loading:** loading the 587 structure files with PLIP takes about 3 minutes.
- **Alignment:** MUSCLE 5.3 aligns them in about 1 second; the system MUSCLE 5.2 took 9–13 minutes [S6].
- **In total:** the whole notebook runs in about 5 minutes, plus the download, splitting and protonation on the first run.

The NGLView cells only render in a live notebook. If one hangs in VS Code, skip it; the rest of the notebook doesn't depend on it.

## Contents

<details>
<summary>Show section</summary>

| File | What it is |
|---|---|
| `fragalysis.ipynb` | Main notebook, the Mpro Moonshot application: Mpro structures from Fragalysis → interaction fingerprint → plots and 3D figures |
| `fragalysis-legacy.ipynb` | The earlier version of `fragalysis.ipynb`, kept for comparison. It imports `plipify.fingerprints_legacy`, a frozen copy of `fingerprints.py` from before the [S1]/[S2] fixes (commit `d4b1062`), so it reproduces the original results. The same behaviour is available from the current module with `min_consensus=1.0, residue_numbers=False` |
| `fragalysis-all-inclusive.ipynb` | **On branch `project01-review-all-inclusive`, not on this branch.** See below |
| `xchem.ipynb` | The same workflow for any target from XChem |
| `20210707_Mprodata.txt`, `20220124_Mprodata.txt` | Lists of the files in the Mpro archive on those dates, used to pin the dataset |
| `figures/` | Figures for this README (git-tracked, unlike `output/`) |
| `data/` | Input data (see [Data](#data)) |
| `output/` | Figures and tables written by the notebooks (git-ignored) |

**Documentation (`docs/`)**

| File | What it is |
|---|---|
| `docs/README-expanded.md` | This README with every section open. Generated by `pixi run readme` from `README.md`: edit the README, not this copy, and rerun the task |

### `fragalysis-all-inclusive.ipynb`: a conceptual extension

This notebook is a conceptual extension of `fragalysis.ipynb` for future iterations. It counts **every** interaction of all 558 structures at every kept position, using `min_consensus=0.9` and `mask_mismatches=False`.

- **Not needed for the current application:** it adds an interactive hover table, which shows for each position which amino acids sit there, how many structures carry each and how many of those interact. It also adds a per-amino-acid breakdown CSV. Both are useful for exploring a dataset, but `fragalysis.ipynb` doesn't need them.
- **Fits into the current workflow:** it introduced **reference numbering** (`reference=...`, see [Open question 1](#1-solving-the-index-problem-argmax-majority-numbering-vs-a-reference-structure)). This has been brought into this branch's `calculate_fingerprint`, and `fragalysis.ipynb` uses it with a single argument, `reference="auto"`.
- **Not brought over:** `mask_mismatches` is not on this branch yet.

</details>

## Workflow

The steps follow `fragalysis.ipynb`. Every `plipify` call is named with the module it comes from. Tags such as [K1] or [S3] at the end of a step point to a known or solved issue (see [Legend](#legend)).

### 1. Retrieve the data

- **Download:** the Mpro archive (`Mpro.zip`, ~4.1 GB) comes from Zenodo (see [Data](#data)). The original Fragalysis download link has returned a 502 error since October 2021 [S4]. The notebook skips the download if the PDBs are already in `data/Mpro/aligned/`.
- **Structures:** each crystal is a prealigned PDB, `data/Mpro/aligned/<crystal>/<crystal>_bound.pdb`, with the ligand named `LIG`.
- **Pinning the dataset:** the archive keeps growing, so only the files listed in `20220124_Mprodata.txt` are used [K14].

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

*Workflow for generating a consensus sequence. From Sternke M, Tripp KW, Barrick D. "The use of consensus sequence information to engineer stability and activity in proteins." Methods Enzymol. 2020;643:149–179. [doi:10.1016/bs.mie.2020.06.001](https://doi.org/10.1016/bs.mie.2020.06.001), Fig. 3 ([PMC8098710](https://pmc.ncbi.nlm.nih.gov/articles/PMC8098710/)).*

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

<details>
<summary>Show section</summary>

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

</details>

## Results

<details>
<summary>Show section</summary>

These results come from a full run of `fragalysis.ipynb` in the pixi environment (MUSCLE 5.3, `PYTHONHASHSEED=0`) on 2026-12-06. All figures are in [`figures/results/`](figures/results/).

### From structures to one fingerprint

Each of the 558 structures gives its own interaction fingerprint, and the 558 fingerprints are summed into one cumulative fingerprint:

| Step | Count |
|---|---|
| Crystal chains in the pinned archive (`20220124_Mprodata.txt`) | 587 |
| With exactly one PLIP binding site [K3] | **558**: 186 `Mpro-P`, 360 `Mpro-x`, 12 `Mpro-z` |
| Unique sequences among them | 24 |
| Reference chosen by `reference="auto"` [K6] | `Mpro-x0771_0A` |
| Alignment columns left out because the reference has no residue there | 3: column 156 (the `Mpro-z5gwy` insertion), 306 and 307 (the shifted C-terminus, [K9]) |
| Interacting positions (rows of `fp`) | **64** |
| Interactions in total | **2,697** |
| Hotspots: positions with more than 5 interactions [K8] | **19** positions, holding 2,595 interactions (96%) |

By interaction type, the total breaks down as:

| Hydrophobic | H-bond (donor) | π-stacking | H-bond (acceptor) | π-cation | Halogen | Salt bridge | Water bridge |
|---|---|---|---|---|---|---|---|
| 1,136 | 995 | 338 | 186 | 19 | 12 | 10 | 1 |

### Hotspots

![Hotspot table: interactions per residue and type, for the 19 positions with more than 5 interactions](figures/results/fingerprint_hotspots.png)

The eight largest hotspots are:

| Residue | Interactions | Mostly |
|---|---|---|
| E166 | 785 | hydrophobic and hydrogen bonds |
| H41 | 409 | π-stacking (336) |
| N142 | 308 | hydrophobic |
| M165 | 269 | hydrophobic |
| S144 | 226 | hydrogen bonds |
| Q189 | 209 | hydrophobic |
| G143 | 132 | hydrogen bonds |
| C145 | 79 | hydrogen bonds |

They include the catalytic dyad (H41, C145) and the oxyanion hole (G143, S144, C145).

The tables are written by the "Save the fingerprint tables for publication" cell of `fragalysis.ipynb`, as PNG (300 dpi) and CSV:

- [`fingerprint_hotspots.csv`](figures/results/fingerprint_hotspots.csv)
- [`fingerprint_all.csv`](figures/results/fingerprint_all.csv)

<details>
<summary>All 64 interacting positions</summary>

![Table of all 64 interacting positions](figures/results/fingerprint_all.png)

</details>

<details>
<summary>Heatmap of the hotspots (<code>fingerprint_heatmap</code>)</summary>

![Heatmap of the 19 hotspots](figures/results/heatmap_hotspots.png)

</details>

### Comparison with `fragalysis-legacy.ipynb`

The legacy notebook has the same hotspot table, with rows labelled by residue, in the cell "Highlight fingerprints that have more than 5 interactions". It was run in the pixi environment (MUSCLE 5.3, `PYTHONHASHSEED=0`) on 2026-12-06, without its 3D view cells:

| | `fragalysis.ipynb` | `fragalysis-legacy.ipynb` |
|---|---|---|
| Fingerprint module | `plipify.fingerprints` | `plipify.fingerprints_legacy` (commit `d4b1062`) |
| Structures in the fingerprint | **558** | **416**: length and gap filters (558 → 417) [S3], then `structures[1:]` |
| Interacting positions (rows of `fp`) | 64 | 59 |
| Interactions in total | 2,697 | 1,655 |
| π-stacking interactions | 338 | 1 |
| Hotspots (more than 5 interactions) | 19 | 15 |

![Legacy hotspot table: interactions per residue and type, for the 15 positions with more than 5 interactions](figures/results/legacy_fingerprint_hotspots.png)

The table is in [`legacy_fingerprint_hotspots.csv`](figures/results/legacy_fingerprint_hotspots.csv). The PNG was drawn from the run's table with the same `save_fingerprint_table` function as in `fragalysis.ipynb`.

Four of the 19 hotspots are missing from the legacy table:

- **H41 and S46 [S1]:** `structures[1:]` is meant to leave out the H41A mutant `Mpro-z2q6g_0A`, but it drops whichever structure comes first, and that depends on the order of the files on disk. On this run it dropped `Mpro-P1701_0A`, and `Mpro-z2q6g_0A` stayed in. Under "all must agree", its Ala41 removes position 41 for all 416 structures, so the H41 hotspot (409 interactions, 336 of them π-stacking) disappears. Its SARS-CoV residues remove positions 46, 88, 94, 134 and 286 in the same way.
- **H172 and T190:** both are in the legacy fingerprint, but with 1 and 3 interactions. The 142 structures removed by the filters bring them to 6 each.

The row labels are correct here despite [S2]: the length filter removed `Mpro-z5gwy` (300 residues), the only structure with an insertion, so the alignment columns equal the residue numbers.

### Hotspots in 3D

`fingerprint_writepdb` writes the interaction counts into the B-factor column of `Mpro-P1788_0A` [K12], and `PymolVisualizer` colours each residue from white (no interactions) to the interaction type's colour (most interactions). The images below show all interaction types summed.

| With ligand | Without ligand |
|---|---|
| ![Summed interactions on Mpro-P1788_0A, with the ligand](figures/results/pymol/summed_interactions_pymol_image.png) | ![Summed interactions on Mpro-P1788_0A, without the ligand](figures/results/pymol/summed_interactions_pymol_image_no_ligand.png) |

<details>
<summary>One image per interaction type</summary>

| | | |
|---|---|---|
| ![hydrophobic](figures/results/pymol/hydrophobic_pymol_image.png)<br>hydrophobic | ![hbond-don](figures/results/pymol/hbond-don_pymol_image.png)<br>hbond-don | ![hbond-acc](figures/results/pymol/hbond-acc_pymol_image.png)<br>hbond-acc |
| ![pistacking](figures/results/pymol/pistacking_pymol_image.png)<br>pistacking | ![pication](figures/results/pymol/pication_pymol_image.png)<br>pication | ![halogen](figures/results/pymol/halogen_pymol_image.png)<br>halogen |
| ![saltbridge](figures/results/pymol/saltbridge_pymol_image.png)<br>saltbridge | ![waterbridge](figures/results/pymol/waterbridge_pymol_image.png)<br>waterbridge | |

</details>

</details>

## Known issues

<details>
<summary>Show section</summary>

Open problems, all in one place. Problems that have already been fixed are under [Solved issues](#solved-issues).

**The issues are ordered by importance.** Each one is ranked by how much it changes the Mpro fingerprint today, and then by how much it would matter as soon as the dataset is less uniform than Mpro (another XChem target, orthologues, a protein family). [K1] is the most important; the numbers follow this order.

### High: they change the Mpro counts now

These affect every structure, or a noticeable share of the data, in the current results.

- **[K1] Contacts with the second chain are lost.** Files are split into single chains, so a ligand's contacts with the other chain of the Mpro dimer are not counted. For example, Ser1 of the other chain lines the S1 pocket.
- **[K2] The structures are protonated twice.** `reduce` adds hydrogens, then `Structure.from_pdbfile` runs PLIP's own protonation as well, because `protonate` defaults to `True` and the notebook doesn't pass `protonate=False`.
- **[K3] 29 of 587 structures are skipped.** PLIP does not find exactly one binding site in them: some have none, and 6 have two copies of the ligand. We need to decide whether the two-ligand structures should be included.

### Medium: small for Mpro, large for other datasets

Mpro is almost invariant, so these barely change its fingerprint. With more varied data they decide which positions and interactions are counted at all.

- **[K4] Positions with many variants are dropped for everyone.** `min_consensus=0.95` keeps a position only if 95% of the structures share its amino acid. Rare mutants such as H41A are handled, but a position where variants are common would disappear from `fp` entirely. Argmax also treats every mismatch the same: L→I counts the same as L→D (alternatives are under [Future directions](#future-directions)).
- **[K5] Residues unresolved in the reference are dropped for every structure.** With `reference`, a position the reference lacks is left out even if other structures interact there. In a 6-structure test, `"auto"` chose a structure without the C-terminus, so positions 303–306 were dropped for all six.
- **[K6] `"auto"` does not consider:**
  - the numbering convention,
  - resolution or structure quality,
  - whether a structure is wild type.

  It can also pick a different reference when the dataset changes. For the full set of 558 structures it picks `Mpro-x0771_0A`, on this branch and on the all-inclusive branch, and leaves out alignment columns 156 (the `Mpro-z5gwy` insertion), 306 and 307 (the shifted C-terminus, [K9]).
- **[K7] Inserted residues are not counted.** Positions that the reference lacks, or that fewer than half of the structures have, are left out. For `Mpro-z5gwy` (HCoV-NL63, one extra residue after 155) this loses nothing, but another dataset could lose real contacts.
- **[K8] The hotspot cut-off (> 5 interactions) is arbitrary.** It does not change the counts, but it decides which 19 of the 64 positions are reported and drawn.

### Low: edge cases, cosmetic, or already contained

- **[K9] Residues misplaced next to unresolved loops** ([issue #28](https://github.com/volkamerlab/plipify/issues/28)). MUSCLE can put a residue on the wrong side of a stretch with no atoms, because `-` is removed before aligning. None of the affected residues are hotspots, so `fp` loses nothing that matters here:
  - **Loop 44–53:** 3 residues are misplaced. For example, `Mpro-P0207_0B` has C44 but lacks 45–53, and MUSCLE placed C44 in the column of N53. They differ from their column's consensus, so they are masked: not counted, but not miscounted either.
  - **C-terminus:** in 14 structures F305 and Q306 are shifted one column to the right, so that column holds F in 79 structures and Q in 14. At 85% agreement it is below `min_consensus=0.95` and is dropped for all structures, which also removes F305 of the 79 correctly placed ones.
  - **Possible fixes:** map structures that are numbered like the majority by residue number and align only the homologues with MUSCLE, or keep unresolved residues in the MUSCLE input as a placeholder such as `X` instead of removing them (untested: MUSCLE may align `X` unpredictably).
  - **Tests still missing:** a residue at the edge of an unresolved stretch, and numbering that does not start at 1.
- **[K10] Argmax numbering follows the largest group.** `fragalysis.ipynb` uses `reference` instead, so this only matters with `residue_numbers=True`. In a dataset that mixes numbering conventions, row labels follow whichever group is largest. If two rows get the same number, `calculate_fingerprint` raises an error.
- **[K11] The PyMOL camera view is hard-coded** for the prealigned Mpro structures, so it has to be redone for another target.
- **[K12] The representative ligand is mislabelled.** The notebook calls the `Mpro-P1788_0A` ligand "the methoxy lead compound", but its SMILES (`Mpro-P1788_0A_smiles.txt`) has no methoxy group: it is a chloro-tetrahydroisoquinoline carboxamide of isoquinoline with a cyanocyclopropyl sulfonamide. <!-- TODO: fix the label in fragalysis.ipynb, or confirm which compound was meant. -->
- **[K13] Tool versions differ between environments.** The uv `.venv` uses MUSCLE 5.2 and `reduce` 4.16 from the system, while pixi has MUSCLE 5.3 and `reduce` 4.15. Different `reduce` versions can protonate slightly differently, so results may not match exactly between the two. Using the pixi environment avoids this.
- **[K14] The dataset is pinned to the 2022-01-24 file list.** Newer Mpro structures in the archive are ignored. This is deliberate, for reproducibility.

</details>

## Solved issues

<details>
<summary>Show section</summary>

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
  - *Fix:* the pixi environment sets `PYTHONHASHSEED=0` (`[activation.env]` in `pixi.toml`), so `pixi run lab` and its kernels give the same counts every run. This is solved only in pixi: the uv `.venv` does not set the seed.
- **[S6] MUSCLE took 9–13 minutes for 558 structures.**
  - *Problem:* every run of `fragalysis.ipynb` realigned all 558 sequences, and `fragalysis.ipynb` has no cache.
  - *Fix:* MUSCLE 5.3, in the pixi environment, removes duplicate sequences before aligning. Only 24 of the 558 sequences are unique, so the alignment takes about 1 second. The uv `.venv` still calls the system MUSCLE 5.2, which has no de-duplication and remains slow.

</details>

## Open questions

<details>
<summary>Show section</summary>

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

</details>

## Future directions

<details>
<summary>Show section</summary>

<!-- TODO: add more. -->

- **Better consensus scoring.** Today each position's consensus is the most common amino acid (argmax of raw counts), and a structure is counted there only if its residue is identical to it [K4]. There are established alternatives:
  All four ideas below score one alignment column $i$ across the $N$ structures, the idea behind sequence profiles, position-specific scoring matrices and sequence logos. $r_k$ is the residue of structure $k$ in column $i$.

  - **Similarity-weighted consensus,** as in EMBOSS `cons` (Gribskov et al. 1987): score every candidate amino acid $a$ against all residues in the column with a substitution matrix, so that L, I and V count as similar instead of as mismatches:

    ```math
    \text{Score}_i(a) = \sum_{k=1}^{N} w_k \, S(a, r_k)
    ```

    - $S(a, r_k)$ is the substitution score: BLOSUM80 for close sets, BLOSUM62 by default and BLOSUM45 for divergent ones.
    - $w_k$ is the weight of structure $k$ (see sequence weighting below; $w_k = 1$ without weighting).
    - **Decision rule:** the consensus is $\arg\max_a \text{Score}_i(a)$, provided the structures that score positively against it hold at least half of the total weight $\sum_k w_k$ (EMBOSS's default "plurality"). Otherwise the column has no consensus (`X`).
    - **Example:** a column with 3 Leu, 3 Ile and 4 Ala gives Ala by argmax of the raw counts, although six structures share a large aliphatic residue. With BLOSUM62, Leu and Ile both score 14 and Ala scores 10.

    EMBOSS is on bioconda (`emboss` 6.6.0), so `cons` can serve as a reference implementation.
  - **Consensus strength:** a continuous score per position instead of the single `min_consensus` fraction. $p_{i,a}$ is the (weighted) fraction of structures with amino acid $a$ in column $i$.
    - **Shannon information content** (Schneider & Stephens 1990, here without their small-sample correction):

      ```math
      R_i = \log_2 20 - H_i, \qquad H_i = -\sum_{a=1}^{20} p_{i,a} \log_2 p_{i,a}
      ```

      $R_i$ ranges from 0 bits (all 20 amino acids equally frequent) to $\log_2 20 \approx 4.32$ bits (one amino acid in every structure).
    - **Jensen–Shannon divergence** (Capra & Singh 2007) compares $p_i$ with a background distribution $q$, e.g. the BLOSUM62 background frequencies:

      ```math
      \text{JSD}_i = \tfrac{1}{2} D_\text{KL}(p_i \,\|\, m_i) + \tfrac{1}{2} D_\text{KL}(q \,\|\, m_i), \qquad m_i = \tfrac{1}{2}(p_i + q)
      ```

      It also rewards conserved rare residues: a conserved Trp or Cys scores higher than a conserved Ala.
  - **Sequence weighting,** so that a large group of near-identical sequences doesn't dominate the vote. Henikoff & Henikoff (1994) give each structure a position-based weight:

    ```math
    w_k = \frac{1}{L} \sum_{i=1}^{L} \frac{1}{c_i \, n_i(r_{k,i})}
    ```

    $L$ is the number of columns, $c_i$ the number of different residues in column $i$, and $n_i(r_{k,i})$ the number of structures that share structure $k$'s residue there. The weights sum to 1. For Mpro this cuts both ways: only 24 of the 558 sequences are unique, so weighting would give the few differing structures, such as other coronaviruses' Mpro, much more say.
  - **Gaps:** the weighted gap fraction of column $i$ is

    ```math
    f_{i,\text{gap}} = \frac{\sum_{k:\, r_k = \text{gap}} w_k}{\sum_{k} w_k}
    ```

    A column with $f_{i,\text{gap}} > 0.5$ is called a gap instead of forcing an amino acid from a minority of structures. The current rule, which leaves out positions that fewer than half of the structures have, already matches this cut-off. For the substitution score, gaps can either be a 21st character with a fixed score $S(a, \text{gap})$, or be left out, with $\text{Score}_i(a)$ then multiplied by $(1 - f_{i,\text{gap}})$.

  These would also be natural settings for the `relatedness` flag ([Open question 2](#2-a-flag-for-how-closely-related-the-dataset-is)).

  References:
  - Gribskov M, McLachlan AD, Eisenberg D. Profile analysis: detection of distantly related proteins. *PNAS*. 1987;84(13):4355–4358.
  - Schneider TD, Stephens RM. Sequence logos: a new way to display consensus sequences. *Nucleic Acids Res*. 1990;18(20):6097–6100.
  - Henikoff S, Henikoff JG. Position-based sequence weights. *J Mol Biol*. 1994;243(4):574–578.
  - Capra JA, Singh M. Predicting functionally important residues from sequence conservation. *Bioinformatics*. 2007;23(15):1875–1882.
  - Rice P, Longden I, Bleasby A. EMBOSS: the European Molecular Biology Open Software Suite. *Trends Genet*. 2000;16(6):276–277. [doi:10.1016/S0168-9525(00)02024-2](https://doi.org/10.1016/S0168-9525(00)02024-2).

- **Add PandaMap to the workflow.** [PandaMap](https://github.com/pritampanda15/PandaMap) ([preprint](https://www.biorxiv.org/content/10.64898/2026.08.06.743421v1.full), `pip install pandamap`, MIT licence) draws protein–ligand interaction diagrams for one complex. It produces 2D maps, an interactive 3D view, a text report and a CSV of every interaction. It detects 16 interaction classes, and its distances agree with PLIP's on its test structures. It is per-complex, while `plipify` aggregates over many complexes, so it could add:
  - **2D figures:** 2D interaction maps for the representative structure (e.g. `Mpro-P1788_0A`), next to the cumulative fingerprint. `plipify` currently has only bar plots, heatmaps, tables and 3D views.
  - **A cross-check:** compare PandaMap's contacts with PLIP's for a sample of structures, as a check on the fingerprint.
  - **Extra interaction classes:** see whether its classes that PLIP lacks are worth adding to the fingerprint.

  To check: whether its CSV can be read into `plipify`'s per-structure tables, and whether it handles 558 structures quickly enough.

  **Example: PandaMap on `Mpro-P1788_0A`.** This 2D map is the structure used for the 3D figures in `fragalysis.ipynb`, run through PandaMap 4.7.1 on the same protonated file that `plipify` reads (`Mpro-P1788_0A_bound_chainA_wH.pdb`). The command was:

  ```bash
  pandamap Mpro-P1788_0A_bound_chainA_wH.pdb --ligand LIG --csv \
      --output Mpro-P1788_0A_pandamap_2d.png --title "Mpro-P1788_0A: PandaMap 2D interaction map"
  ```

  ![PandaMap 2D interaction map of Mpro-P1788_0A](figures/Mpro-P1788_0A_pandamap_2d.png)

  The interactions behind the figure are in [`figures/Mpro-P1788_0A_pandamap_interactions.csv`](figures/Mpro-P1788_0A_pandamap_interactions.csv).

  **PandaMap is much more permissive than PLIP.** On this file:

  | Tool | Contacts | Residues | What it finds |
  |---|---|---|---|
  | PLIP | 3 | 3 | The E166 backbone hydrogen bond, π-stacking with H41 and a hydrophobic contact with N142 |
  | PandaMap | 25 | 15 | Adds many contacts that PLIP would reject |

  Examples of PandaMap contacts that PLIP would reject:
  - an "ionic" contact with E166's backbone oxygen at 5.2 Å,
  - a "π-cation" contact with R188's backbone nitrogen,
  - "π-π stacking" with H172 at 4.3 Å.

  So the map is good for showing where a ligand sits and which residues line the pocket. Its counts should not be mixed into the `plipify` fingerprint without first matching its definitions to PLIP's.

</details>

## Hypothetical: `fragalysis.ipynb` as an API

<details>
<summary>Show section</summary>

Today every setting is spread over the notebook's cells. As an API, the whole workflow could be one function (and a matching command line), with the notebook's current values as defaults. One flag, `analysis`, would choose which of the three `plipify` projects to run (see [Choosing the analysis](#choosing-the-analysis-analysis)); this example is project 01, the default.

How it would look for the user, on the command line:
```bash
plipify run data/Mpro/aligned --file-list 20220124_Mprodata.txt --outputs csv,heatmap,pdb --out output/Mpro
```

The same run from Python:
```python
import plipify

result = plipify.run(   # hypothetical function
    data_source="data/Mpro/aligned",     # or a Zenodo DOI, a Fragalysis target or a list of PDB IDs
    file_list="20220124_Mprodata.txt",   # pin the dataset [K14]
    outputs=["csv", "heatmap", "pdb"],
    out_dir="output/Mpro",
    # Defaults, which need not be passed:
    # analysis="one-protein", ligand_name="LIG", min_consensus=0.95, reference="auto", hotspot_threshold=5
)
result.fingerprint   # all positions × interaction types
result.hotspots      # positions with more than hotspot_threshold interactions
result.report        # what happened at each step
```

Under the hood, both would chain the calls that `fragalysis.ipynb` makes today:

1. Split each file to the ligand-bearing chain and protonate it with `reduce` (notebook code today, not part of `plipify`).
2. `plipify.core.Structure.from_pdbfile(path, ligand_name="LIG")` for each file, keeping structures with exactly one binding site.
3. `plipify.fingerprints.InteractionFingerprint().calculate_fingerprint(structures, min_consensus=0.95, reference="auto", ...)`.
4. The requested outputs, e.g. `plipify.visualization.fingerprint_heatmap(...)` and `fingerprint_writepdb(...)`.

### Choosing the analysis: `analysis`

The [repository README](../../README.md) lists three projects. Each would be one value of `analysis`, because each compares the structures in a different way:

| `analysis` | Project | Compares | How positions are matched across structures | What changes for the user |
|---|---|---|---|---|
| `"one-protein"` (default) | 01: one protein against many ligands | Many ligands bound to the same protein (e.g. Mpro) | Sequence alignment with MUSCLE, then `min_consensus` and `reference` | Nothing: the defaults below are this project's |
| `"one-ligand"` | 02: one ligand against several targets | One ligand bound to many proteins of a family (e.g. staurosporine in kinases) | A shared pocket numbering, e.g. KLIFS's 85 kinase pocket positions, instead of a sequence alignment | `ligand_name` must be the ligand's own code (e.g. `STU`); `min_consensus` and `reference` do not apply |
| `"pdb-statistics"` | 03: automated interaction statistics for any protein in the PDB | All PDB structures of one protein, whatever their ligands | Not designed yet | `data_source` would be the protein, and PDB downloads would be automatic |

<!-- TODO: confirm the value names, and how project 03 takes its input (e.g. a UniProt ID). The project 02 row follows the pilot notebook projects/02/main.ipynb, which has not been reviewed yet. -->

### Flags the user would need

Only the `data_source` is required. Every other flag has a default taken from `fragalysis.ipynb`.

| Step | Flag | Default (as in `fragalysis.ipynb`) | What the user decides |
|---|---|---|---|
| Analysis | `analysis` | `"one-protein"` | Which project's workflow to run: `"one-protein"`, `"one-ligand"` or `"pdb-statistics"` (see above) |
| Data | `data_source` | required | Where the structures come from: a local folder, a Zenodo archive, a Fragalysis target or a list of PDB IDs |
| | `ligand_name` | `"LIG"` | Which residue name is the ligand. Fragalysis and XChem files always call it `LIG`, so their users never set it. It is still needed as a filter, because the files also hold DMSO (`DMS`, in 557 of 587 Mpro files), chloride and buffer molecules that PLIP would otherwise treat as ligands. Other sources need it set: PDB entries use the ligand's own code (e.g. `STU` in project 02) |
| | `file_list` | none | A list of files that pins the dataset to a snapshot [K14] |
| | `include`, `exclude` | none | Patterns to keep or drop structures, e.g. `exclude="Mpro-z*"` |
| Preparation | `chains` | `"ligand"` | Keep only the ligand-bearing chain, or `"all"` chains so contacts with the second chain count [K1] |
| | `protonate` | `"reduce"` | `"reduce"`, PLIP's own OpenBabel protonation, or `None` for files that already have hydrogens [K2] |
| | `binding_sites` | `"exactly-one"` | Skip structures without exactly one binding site, or keep every site [K3] |
| Alignment | `min_consensus` | `0.95` | How strictly a position must agree on one amino acid [K4] |
| | `reference` | `"auto"` | How rows are numbered: `"auto"`, a structure, or `None` for argmax numbering with `residue_numbers` [K5], [K6] |
| | `relatedness` | `"close"` | Proposed preset for substitution matrix, aligner and `min_consensus` ([Open question 2](#2-a-flag-for-how-closely-related-the-dataset-is)) |
| Fingerprint | `interaction_types` | all PLIP types | Which interaction types to count |
| | `split_backbone_sidechain_hbonds` | `False` | Count backbone and side-chain hydrogen bonds separately (already an `InteractionFingerprint` option) |
| | `hotspot_threshold` | `5` | The cut-off for a hotspot, as a count or as a fraction of structures [K8] |
| Output | `outputs` | `["csv", "heatmap"]` | Any of `csv`, `table`, `barplot`, `heatmap`, `pdb`, `pymol`, `nglview` |
| | `representative` | the reference structure | Which structure the 3D figures are drawn on [K12] |
| | `view` | PyMOL default | A PyMOL view, instead of the hard-coded one [K11] |
| | `out_dir` | `output/<target>` | Where results go |
| Reproducibility | `seed` | `0` | The hash seed for PLIP. It must be set before Python starts, so the API would have to run PLIP in a subprocess with `PYTHONHASHSEED` set [S5] |
| | `cache` | `True` | Reuse PLIP results for files that have not changed, so a rerun with new alignment settings skips PLIP |

### What the result would record

To make every run traceable, `result.report` would save, next to the outputs:

- the counts from [Results](#from-structures-to-one-fingerprint): structures in, skipped (and why), used, positions, interactions and hotspots,
- the reference that `"auto"` picked and the columns left out,
- the tool versions (`plip`, `muscle`, `reduce`, `plipify`) and the seed [K13],
- every flag value, so the run can be repeated exactly.

</details>
