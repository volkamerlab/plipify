# Project 01: roadmap

Where `plipify` could go: the applications worth building for, what other interaction-fingerprint tools do better, and the shape of the API and MCP server. Nothing here is implemented, and the direction is not settled — see [Open question 4](technical-readme.md#4-question-for-andrea-what-will-plipify-be-used-for-downstream).

Part of the project 01 documentation: [technical README](technical-readme.md) · [environment](environment.md) · **roadmap**.

## Contents

- [Candidate applications](#candidate-applications)
- [Positioning: what `plipify` adds, and where other IFP tools are ahead](#positioning-what-plipify-adds-and-where-other-ifp-tools-are-ahead)
- [Smaller additions](#smaller-additions)
- [The API and MCP server](#the-api-and-mcp-server)

## Candidate applications

Scoping notes from Ben, 2026-12-08, pending [Andrea's answer on what `plipify` should support downstream](technical-readme.md#4-question-for-andrea-what-will-plipify-be-used-for-downstream); the short version for users is in the [project README](../README.md#where-this-is-going). None of these has been prototyped. They all rest on the same two properties: `plipify` aggregates many complexes into one ensemble, and it returns a plain matrix of structures × (residue, interaction type).

**The ones that look most promising are on the ML side,** because the matrix is already a feature table:

- **Featurization for models.** Affinity, selectivity and pose-quality models can take the fingerprint directly, and every column names its residue and interaction type, so a trained model stays interpretable. This would gain most from keeping PLIP's geometry rather than only counts (see [Positioning](#positioning-what-plipify-adds-and-where-other-ifp-tools-are-ahead)).
- **Auditing predicted structures.** Docking and co-folding models produce poses that look plausible but miss directional contacts. Running `plipify` over a predicted ensemble and comparing it with the fingerprint of the crystallographic set turns "does this model reproduce the real interaction pattern?" into a number per residue, rather than an eyeball comparison of poses.
- **Interaction-aware dataset splits.** Sequence-identity splits can leave the same binding mode in train and test. Clustering complexes by interaction-profile similarity would give out-of-distribution benchmarks that hold up. PLIP is already used this way to annotate binding residues in PLINDER. <!-- TODO: check the PLINDER reference. -->
- **Filtering generative designs.** Candidates from a design pipeline can be kept or dropped by whether their contacts reproduce the native network, e.g. a catalytic hydrogen-bond or metal-coordination geometry. Mechanically this is the hotspot comparison above, applied to designs instead of ligands.

**Also plausible, and further out:** mutational scanning and resistance profiling (which contact networks collapse when a residue changes); cross-target selectivity across an aligned family, which is close to what project 02 does for kinases; PPI and antibody paratope mapping, and nucleic-acid complexes, both of which depend on how well PLIP handles those interfaces. <!-- TODO: confirm PLIP's support for DNA/RNA and protein-protein interfaces before building on it. -->


## Positioning: what `plipify` adds, and where other IFP tools are ahead

Scoping notes from Ben, 2026-12-08. Where a point concerns `plipify` itself I checked it against the code on this branch; the claims about ProLIF, Arpeggio and BINANA are **not verified** and need a look at their documentation before any of this is quoted. <!-- TODO: verify the ProLIF / Arpeggio / BINANA comparisons. -->

**Where it sits.** PLIP and `plipify` neither generate poses nor predict affinity: they translate coordinates into interaction features. PLIP works on one complex at a time (`1 ligand : 1 protein`), `plipify` over an ensemble (`N complexes : 1 target`), adding batch execution, a common residue numbering and a rectangular table. That makes it a fit for pocket characterization (conserved hotspots, as here), interaction-guided filtering or rescoring of docked poses, comparing an analog series position by position, interaction persistence over MD frames, and featurizing complexes for a model.

**Four gaps, in the order they look worth doing:**

- **Keep PLIP's geometry instead of only counts.** PLIP already returns the numbers behind each contact: `DIST_H-A`, `DIST_D-A`, `DON_ANGLE` for hydrogen bonds, `CENTDIST`, `ANGLE`, `OFFSET` for π-stacking. `plipify` keeps each one in `interaction.interaction` and then only counts them, so a 3.49 Å and a 3.51 Å hydrogen bond become 1 and 0 at the cutoff. Exposing the distances and angles alongside the counts would cost little and would make the table far better for models.
- **Finer sub-types, for the same reason.** Donor/acceptor direction is already a column (`hbond-don` / `hbond-acc`, from PLIP's `PROTISDON`), and `split_backbone_sidechain_hbonds=True` splits backbone from side chain. What is thrown away: salt-bridge sign (`PROTISPOS`) and π-stacking geometry (PLIP's `TYPE`, parallel vs. T-shaped). Both are one column each.
- **Read structures in memory.** Every structure goes through files today: the notebook writes a split chain and a protonated copy per crystal, and `Structure.from_pdbfile` re-reads it through PLIP and Open Babel. Reading MD trajectories or SDF pose libraries without writing intermediate PDBs is what makes ProLIF fast, and is the main cost for large datasets.
- **3D export is largely there.** `fingerprint_writepdb` already writes the frequencies into the B-factor column and `PymolVisualizer` renders them, so what is missing is the convenience: one call that projects the ensemble frequencies onto a chosen structure as a pharmacophore or a ready PyMOL session, instead of the notebook's hand-written cells [K11].


## Smaller additions

- **Better consensus scoring.** The current rule is argmax of raw counts, which treats every mismatch alike. Four established alternatives — a substitution-matrix consensus, Shannon information content, Jensen–Shannon divergence and sequence weighting — are written out with their formulas in [consensus-scoring.md](consensus-scoring.md).

### Add PandaMap to the workflow

[PandaMap](https://github.com/pritampanda15/PandaMap) ([preprint](https://www.biorxiv.org/content/10.64898/2026.08.06.743421v1.full), `pip install pandamap`, MIT licence) draws protein–ligand interaction diagrams for one complex. It produces 2D maps, an interactive 3D view, a text report and a CSV of every interaction. It detects 16 interaction classes, and its distances agree with PLIP's on its test structures. It is per-complex, while `plipify` aggregates over many complexes, so it could add:
- **2D figures:** 2D interaction maps for the representative structure (e.g. `Mpro-P1788_0A`), next to the cumulative fingerprint. `plipify` currently has only bar plots, heatmaps, tables and 3D views.
- **A cross-check:** compare PandaMap's contacts with PLIP's for a sample of structures, as a check on the fingerprint.
- **Extra interaction classes:** see whether its classes that PLIP lacks are worth adding to the fingerprint.

To check: whether its CSV can be read into `plipify`'s per-structure tables, and whether it handles 558 structures quickly enough.

**Example: PandaMap on `Mpro-P1788_0A`.** This 2D map is the structure used for the 3D figures in `fragalysis.ipynb`, run through PandaMap 4.7.1 on the same protonated file that `plipify` reads (`Mpro-P1788_0A_bound_chainA_wH.pdb`). The command was:

```bash
pandamap Mpro-P1788_0A_bound_chainA_wH.pdb --ligand LIG --csv \
    --output Mpro-P1788_0A_pandamap_2d.png --title "Mpro-P1788_0A: PandaMap 2D interaction map"
```

![PandaMap 2D interaction map of Mpro-P1788_0A, with the ligand at the centre ringed by 15 labelled residues](../figures/Mpro-P1788_0A_pandamap_2d.png)

**Figure 8. PandaMap 2D interaction map of a single complex** (PandaMap 4.7.1 on `Mpro-P1788_0A_bound_chainA_wH.pdb`, the same protonated file `plipify` reads). *What `plipify` has no equivalent of: one ligand drawn flat, ringed by the residues around it. Worth noticing how crowded it is — PandaMap draws 25 contacts across 15 residues where PLIP finds 3, which is the permissiveness discussed below, not extra sensitivity.*

The interactions behind the figure are in [`figures/Mpro-P1788_0A_pandamap_interactions.csv`](../figures/Mpro-P1788_0A_pandamap_interactions.csv).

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


## The API and MCP server

**This is the direction of the project** (Ben, 2026-12-08): `plipify` should be invokable the way `plip` is, so that a user can ask where the interaction hotspots are for a dataset of many ligands against one protein from inside their own workflow — filtering or probing candidates — instead of running a notebook. An MCP server over the same entry point would let an agent ask the same question. The summary for users is in the [project README](../README.md#where-this-is-going); this section is the concrete shape of the call.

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
    # analysis="one-protein", ligand_name="LIG", min_consensus=0.95, reference="auto", hotspot_threshold="1%"
)
result.fingerprint   # all positions × interaction types
result.hotspots      # positions above hotspot_threshold (a fraction of structures, or a count)
result.report        # what happened at each step
```

Under the hood, both would chain the calls that `fragalysis.ipynb` makes today:

1. Split each file to the ligand-bearing chain and protonate it with `reduce` (notebook code today, not part of `plipify`).
2. `plipify.core.Structure.from_pdbfile(path, ligand_name="LIG")` for each file, keeping structures with exactly one binding site.
3. `plipify.fingerprints.InteractionFingerprint().calculate_fingerprint(structures, min_consensus=0.95, reference="auto", ...)`.
4. The requested outputs, e.g. `plipify.visualization.fingerprint_heatmap(...)` and `fingerprint_writepdb(...)`.

### Choosing the analysis: `analysis`

The [repository README](../../../README.md) lists three projects. Each would be one value of `analysis`, because each compares the structures in a different way:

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
| | `relatedness` | `"close"` | Proposed preset for substitution matrix, aligner and `min_consensus` ([Open question 2](technical-readme.md#2-a-flag-for-how-closely-related-the-dataset-is)) |
| Fingerprint | `interaction_types` | all PLIP types | Which interaction types to count |
| | `split_backbone_sidechain_hbonds` | `False` | Count backbone and side-chain hydrogen bonds separately (already an `InteractionFingerprint` option) |
| | `hotspot_threshold` | `"1%"` of structures, floored at 2 | The cut-off for a hotspot. Ben's suggestion is that the default scale with the dataset, because a fixed count of 5 means opposite things on 20 structures and on 558. A percentage is read as *how many structures contact the position at all*, which needs the per-structure fingerprints (`cumulative=False`); a plain number keeps today's meaning, total interactions at the position ([K8](technical-readme.md#known-issues)) |
| Output | `outputs` | `["csv", "heatmap"]` | Any of `csv`, `table`, `barplot`, `heatmap`, `pdb`, `pymol`, `nglview` |
| | `representative` | the reference structure | Which structure the 3D figures are drawn on [K12] |
| | `view` | PyMOL default | A PyMOL view, instead of the hard-coded one [K11] |
| | `out_dir` | `output/<target>` | Where results go |
| Reproducibility | `seed` | `0` | The hash seed for PLIP. It must be set before Python starts, so the API would have to run PLIP in a subprocess with `PYTHONHASHSEED` set [S5] |
| | `cache` | `True` | Reuse PLIP results for files that have not changed, so a rerun with new alignment settings skips PLIP |

### What the result would record

To make every run traceable, `result.report` would save, next to the outputs:

- the counts from [Results](technical-readme.md#from-structures-to-one-fingerprint): structures in, skipped (and why), used, positions, interactions and hotspots,
- the reference that `"auto"` picked and the columns left out,
- the tool versions (`plip`, `muscle`, `reduce`, `plipify`) and the seed [K13],
- every flag value, so the run can be repeated exactly.

