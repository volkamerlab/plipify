# Better consensus scoring

Options for replacing the current consensus rule, kept here so the [roadmap](roadmap.md) stays readable. Nothing here is implemented.

Part of the project 01 documentation: [technical README](technical-readme.md) · [environment](environment.md) · [roadmap](roadmap.md).

## The problem

Today each position's consensus is the most common amino acid (argmax of raw counts), and a structure is counted there only if its residue is identical to it [K4](technical-readme.md#known-issues). Argmax also treats every mismatch alike: L→I counts the same as L→D. There are established alternatives.

## Four alternatives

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

These would also be natural settings for the `relatedness` flag ([Open question 2](technical-readme.md#2-a-flag-for-how-closely-related-the-dataset-is)).

## References
- Gribskov M, McLachlan AD, Eisenberg D. Profile analysis: detection of distantly related proteins. *PNAS*. 1987;84(13):4355–4358.
- Schneider TD, Stephens RM. Sequence logos: a new way to display consensus sequences. *Nucleic Acids Res*. 1990;18(20):6097–6100.
- Henikoff S, Henikoff JG. Position-based sequence weights. *J Mol Biol*. 1994;243(4):574–578.
- Capra JA, Singh M. Predicting functionally important residues from sequence conservation. *Bioinformatics*. 2007;23(15):1875–1882.
- Rice P, Longden I, Bleasby A. EMBOSS: the European Molecular Biology Open Software Suite. *Trends Genet*. 2000;16(6):276–277. [doi:10.1016/S0168-9525(00)02024-2](https://doi.org/10.1016/S0168-9525(00)02024-2).

