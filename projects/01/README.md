# Project 01: one protein against many ligands

Which residues of a protein do its ligands keep coming back to? This project uses `plipify` to answer that for **many structures of the same protein**. It runs [PLIP](https://github.com/pharmai/plip) on every protein–ligand complex and adds up the interactions into one cumulative fingerprint, which shows the interaction **hotspots**.

The main example is the SARS-CoV-2 main protease (Mpro), using 558 structures from the COVID Moonshot / Fragalysis fragment screen.

![Mpro interaction hotspots: 19 residues by interaction type, summed over 558 structures, with E166 and H41 dominating](figures/results/fingerprint_hotspots.png)

**The cumulative interaction fingerprint: 19 hotspots from 558 Mpro structures** (`fragalysis.ipynb`). *The 19 residues that 558 different ligands interact with most. E166 is contacted 785 times, and H41 almost exclusively by π-stacking.*

Today this runs as a notebook. The goal is to make it callable from a workflow, the way `plip` is callable for a single complex: see [Where this is going](#where-this-is-going).

> To discuss the method, results and open issues, see the [technical README](docs/technical-readme.md).

## Quickstart

If you already have [git](https://git-scm.com/downloads) and [pixi](https://pixi.sh):

```bash
git clone -b project01-newlead https://github.com/volkamerlab/plipify.git
cd plipify
pixi install
pixi run lab      # then open projects/01/fragalysis.ipynb and run all cells
```

<!-- TODO: drop `-b project01-newlead` once the pixi environment is merged into master. -->

## Installation

You need **Linux (x86-64)** and about **14 GB of free disk space**: ~3 GB for the environment, ~4 GB for the downloaded archive and ~7 GB once it is unzipped.

### 1. Install git and pixi

[pixi](https://pixi.sh) installs everything else, including Python, PLIP and the command-line tools `plipify` needs. You don't need conda, pip or a system Python.

```bash
sudo apt install git                        # or your distribution's package manager
curl -fsSL https://pixi.sh/install.sh | sh  # installs pixi into ~/.pixi
```

Close and reopen the terminal, then check that both work:

```bash
git --version
pixi --version
```

### 2. Get the code

```bash
git clone -b project01-newlead https://github.com/volkamerlab/plipify.git
cd plipify
```

Run every command below from this `plipify` folder.

### 3. Create the environment

```bash
pixi install     # first time only, takes a few minutes
pixi run test    # expect "12 passed"
```

This installs the following, at the versions pinned in `pixi.lock`:

| What | Why |
|---|---|
| Python 3.11, PLIP 3.0, Open Babel | Finds the interactions in each structure |
| MUSCLE 5 | Aligns the protein sequences |
| `reduce` | Adds hydrogens to the structures |
| PyMOL, NGLView, RDKit | Figures and 3D views |
| JupyterLab, pytest | Notebooks and tests |
| `plipify` | This repository, installed in editable mode |

`lab`, `test` and `kernel` are **pixi tasks**: named commands kept under `[tasks]` in [`pixi.toml`](../../pixi.toml), so everyone starts the project the same way. What each one runs, and why tasks rather than plain commands, is in the technical README: [the tasks](docs/environment.md#the-tasks-what-each-pixi-run-does).

## Usage

The notebook runs the same way in either place. Pick one:

- **JupyterLab in the browser** — nothing to configure, so start here.
- **VS Code** — one extra step, registering the kernel. See the dropdown below.

There is also a container, if you would rather not install anything but Docker: see [Docker](#docker).

### Run it in JupyterLab

1. **Start the server from a terminal,** in the `plipify` folder:

   ```bash
   pixi run lab
   ```

   It keeps running and prints a URL with a token:

   ```text
   http://localhost:8888/lab?token=4f1c0e…
   ```

2. **Open that URL in your browser.** It usually opens by itself; if not, copy the line from the terminal, token included. Leave the terminal open — closing it stops the server.
3. **In the file browser on the left, open** `projects/01/fragalysis.ipynb`. There is no kernel to choose: notebooks opened here already run in the pixi environment.
4. **Run every cell:** *Run → Run All Cells*.
5. **Check the output,** as described in [What a correct run looks like](#what-a-correct-run-looks-like).
6. **Stop the server** with `Ctrl+C` in the terminal when you are done.

<details>
<summary><b>Run it in VS Code instead</b></summary>

VS Code starts its own Jupyter, which does not know about pixi, so the environment has to be registered as a **Jupyter kernel** first. Do that once:

1. **Register the kernel** from a terminal, in the `plipify` folder:

   ```bash
   pixi run kernel
   ```

   It prints `Installed kernelspec plipify-pixi in …`. Unlike `pixi run lab`, this command finishes immediately: there is no server to leave running, and no URL to open.

2. **Reload VS Code** so it notices the new kernel: `Ctrl+Shift+P` → *Developer: Reload Window*.
3. **Open** `projects/01/fragalysis.ipynb` in VS Code.
4. **Click the kernel name** in the top right of the notebook (it may say *Select Kernel*).
5. **Choose** *Select Another Kernel… → Jupyter Kernel… → **Python (plipify-pixi)***.

   This is the step to get right. Registered kernels are **not** in the first list you see — that one holds only the Python installations VS Code found by itself. Don't pick `.venv`, `base` or `default (.pixi/envs/default/bin/python)`; none of them set up the environment properly.

6. **Run every cell:** *Run All* in the toolbar.
7. **Check the output,** as described in [What a correct run looks like](#what-a-correct-run-looks-like).

You only register the kernel once per clone. After that, step 1 is unnecessary — but run it again if you move or rename the repository, because the kernel stores absolute paths.

If a run misbehaves, or `muscle` turns out to be `/usr/bin/muscle`, check the kernel with the cell in the technical README: [the VS Code Jupyter kernel](docs/environment.md#the-vs-code-jupyter-kernel).

</details>

### What a correct run looks like

- **First run:** the notebook downloads the Mpro data (`Mpro.zip`, ~4 GB) from Zenodo, unzips it, then splits and protonates the structures. This happens once.
- **Later runs:** about 5 minutes.

> **Tip:** If you already have `Mpro.zip`, copy it into `projects/01/` before running and the download is skipped.

The cell *Generate interaction fingerprint* is the one to watch. It should report **558 structures** aligned, the reference `Mpro-x0771_0A` and **3 positions left out** (columns 156, 306 and 307). Two cells later, the hotspot table should have **19 rows**, with **GLU166 = 785** interactions at the top.

Individual cells can differ by one or two from a previous run, even on the same machine: PLIP's choice between a hydrogen bond and a water bridge is not fully deterministic. The residues, their order and the totals above are stable; see [K15](docs/technical-readme.md#known-issues) if you need an exactly reproducible number.

<details>
<summary>What that cell prints</summary>

```text
muscle 5.3.linux64 []  32.1Gb RAM, 8 cores
Built Jul 30 2025 21:13:04
(C) Copyright 2004-2021 Robert C. Edgar.
https://drive5.com

[align /tmp/tmp12bnjkd0/in.fasta]
Input: 558 seqs, avg length 303, max 306, min 296

00:00 11Mb    100.0% Derep 24 uniques, 534 dupes
00:00 11Mb   CPU has 8 cores, running 8 threads
00:00 555Mb   100.0% Calc posteriors
00:00 540Mb   100.0% UPGMA5
00:00 541Mb   100.0% Consistency (1/2)
00:00 541Mb   100.0% Consistency (2/2)
00:00 541Mb   100.0% Refining

Fingerprint positions are numbered like the residues of Mpro-x0771_0A_bound_chainA_wH.
! Note: 3 position(s) have no residue in the reference (insertions in other structures, or unresolved in the reference) and were left out: alignment column(s) 156, 306, 307
```

The RAM, core count and temporary path depend on your machine; the rest should match.

</details>

## What `plipify` gives you

The run turns 558 structures into one table: a row per residue, a column per interaction type, and the count of how many times that interaction was seen across the whole set.

```text
residue  hydrophobic  hbond-don  hbond-acc  waterbridge  saltbridge  pistacking  pication  halogen
THR25             31          3          0            0           0           0         0        0
HIS41             37          6         13            0           1         336        16        0
GLU166           351        394         39            0           1           0         0        0
```

Everything else is a view of that table. In the notebook `fp` is the full table and `fp_focused` the 19 hotspots (`fp[fp.sum(axis=1) > 5]`); `plipify.visualization` prints each of these:

| Call | What it prints |
|---|---|
| `fingerprint_table(fp_focused, structure=...)` | The table above, colour-scaled, with the residues named as `E166` rather than numbered. Passing a `structure` is what supplies the one-letter codes |
| `fingerprint_barplot(fp_focused)` | One stacked bar per residue, split by interaction type |
| `fingerprint_heatmap(fp_focused, cmap="YlGnBu")` | Residues × interaction types as a heatmap |
| `fingerprint_nglview(fp_focused, structure)` | An interactive 3D view of the interactions on one complex |
| `nglview_color_side_chains_by_frequency(fp_focused, pdb)` | The same 3D view, with side chains coloured by how often they interact |
| `fingerprint_writepdb(fp, structure, ...)` | A PDB per interaction type, with the counts written into the B-factor column, so any structure viewer can colour by them |
| `PymolVisualizer(pdb).render(...)` | Publication-resolution PyMOL images of those PDBs (300 dpi) |

**The same 19 hotspots as a heatmap and in 3D** (`fragalysis.ipynb`):

| `fingerprint_heatmap` | `PymolVisualizer`, all types summed |
|---|---|
| ![Heatmap of the 19 hotspots, where the hydrophobic and donor hydrogen-bond columns carry nearly everything](figures/results/heatmap_hotspots.png) | ![The Mpro pocket with its ligand, side chains shaded from white to dark by interaction count](figures/results/pymol/summed_interactions_pymol_image.png) |

The useful part is that the numbers are per residue *and* per interaction type, so a hotspot can be read at a glance: H41 is almost entirely π-stacking (336 of its 409 contacts), while E166's 785 are hydrophobic contacts (351) and hydrogen bonds (433) in nearly equal measure.

### Where it writes them

Everything the notebook saves goes to `projects/01/output/Mpro/`:

| Output | What it is |
|---|---|
| `tables/` | The fingerprint tables, as PNG and CSV |
| `*_pymol_image*.png` | PyMOL images of the hotspots on one Mpro structure |
| `*.pdb` | Structures with the interaction counts in the B-factor column, to open in PyMOL or ChimeraX |

## Docker

A container with the same pinned environment, if you prefer not to install pixi. From the repository root:

```bash
docker build -t plipify .
docker run --rm -p 8888:8888 -v "$PWD/projects:/app/projects" plipify
```

Open the `http://127.0.0.1:8888/lab?token=…` URL it prints. Mounting `./projects` keeps the data and your results on your own machine instead of inside the image, and means a new container picks up where the last one left off.

The image is 3.71 GB and holds the same Python, PLIP, MUSCLE and `reduce` as a local `pixi install`. To check it:

```bash
docker run --rm plipify pytest plipify/tests     # expect "12 passed"
```

## Files

| File | What it is |
|---|---|
| `fragalysis.ipynb` | **Start here.** The Mpro workflow: structures → fingerprint → tables, plots and 3D figures |
| `xchem.ipynb` | The same workflow for any target from XChem |
| `fragalysis-legacy.ipynb` | The earlier version of `fragalysis.ipynb`, kept for comparison |
| `20220124_Mprodata.txt` | The list of Mpro files used, which fixes the dataset to its state on 2022-01-24 |
| `docs/` | The technical documentation: [method and results](docs/technical-readme.md), [environment](docs/environment.md), [roadmap](docs/roadmap.md) |
| `figures/` | Figures used in the READMEs |
| `data/`, `output/` | Downloaded data and notebook outputs (created on the first run, not in git) |

## Where this is going

**The direction is not settled: we are waiting for Andrea's input on what `plipify` should support downstream.** What it does is clear enough: `plipify` aggregates the protein–ligand interactions of many complexes into one ensemble, so that interactions you would otherwise inspect one structure at a time can be seen at a glance, as in the figure at the top of this page.

`plip` answers "what interactions does *this one complex* make?" in a single command. The near-term goal is to make the ensemble question just as callable: a `plipify` API with one entry point, and an [MCP](https://modelcontextprotocol.io) server on top of it, so the same run can come from a script, a pipeline or a chat. Roughly:

```bash
plipify run data/Mpro/aligned --file-list 20220124_Mprodata.txt --outputs csv,heatmap --out output/Mpro
```

That puts hotspots inside a working scientific workflow rather than at the end of one: ask where the hotspots are for a set of ligands against one target, keep the candidates that reproduce them, and hand the table to whatever comes next.

Because the output is a plain matrix of structures × (residue, interaction type), the applications that look most promising are on the machine-learning side:

- **Featurizing complexes.** The fingerprint is already an interpretable feature matrix for affinity, selectivity or pose-quality models, with the residue and the interaction type named in every column.
- **Auditing predicted structures.** Docking and co-folding models produce poses that look plausible but miss directional contacts. Comparing a predicted ensemble against the fingerprint of known complexes measures how much of the real interaction pattern a model reproduces.
- **Splitting datasets without leakage.** Sequence-identity splits can put the same binding mode in both train and test. Clustering complexes by interaction-profile similarity instead would give stricter out-of-distribution benchmarks.
- **Filtering designed binders.** Generative design produces thousands of candidates; keeping those whose contacts match the native network is the same hotspot comparison, applied to designs instead of ligands.

The full list of candidate applications, and the flags such a call would need, are in the technical README: [applications](docs/roadmap.md#candidate-applications) and [`fragalysis.ipynb` as an API](docs/roadmap.md#the-api-and-mcp-server).

## FAQ

> **`pixi: command not found` after installing pixi?**

Close and reopen the terminal, so it picks up `~/.pixi/bin`.

> **The download is slow or stops.**

The archive is ~4 GB. Download it by hand from [Zenodo](https://zenodo.org/record/5226381), save it as `projects/01/Mpro.zip` and rerun the notebook.

> **An NGLView 3D cell hangs or shows nothing.**

The NGLView cells only render in a live notebook. Skip them: the rest of the notebook doesn't depend on them.

> **I moved the repository and the VS Code kernel no longer works.**

Run `pixi run kernel` again. The kernel stores absolute paths.

> **Why pixi and not pip, conda or uv?**

`plipify` needs MUSCLE and `reduce`, which are not Python packages. pixi installs them together with the Python packages and pins all of them in one lock file. See the [technical README](docs/environment.md) for details, and [`devtools/pixi-tasks.md`](../../devtools/pixi-tasks.md) for every `pixi run` task.

## Citation

If you use this project, please cite PLIP and the Mpro data:

- **PLIP:** Schake P, Bolz SN, Linnemann K, Schroeder M. PLIP 2025: introducing protein–protein interactions to the protein–ligand interaction profiler. *Nucleic Acids Res*. 2025;53(W1):W463–W465. [doi:10.1093/nar/gkaf361](https://doi.org/10.1093/nar/gkaf361)
- **Mpro structures:** Skyner R. *Fragalysis Example Data (Mpro)*, v0.0.1. Zenodo, 2021. [doi:10.5281/zenodo.4657237](https://doi.org/10.5281/zenodo.4657237)
- **COVID Moonshot:** Boby ML, Fearon D, Ferla M, et al. Open science discovery of potent noncovalent SARS-CoV-2 main protease inhibitors. *Science*. 2023;382(6671):eabo7201. [doi:10.1126/science.abo7201](https://doi.org/10.1126/science.abo7201)
