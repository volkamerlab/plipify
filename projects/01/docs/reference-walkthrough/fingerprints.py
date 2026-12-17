# REVIEW COPY of plipify/fingerprints.py with the reference-structure sections marked.
# For reading only: nothing imports it. Edit the real file, not this one.
# The code is identical; only comments starting with '#>>>', '#   ' or '#<<<' were added.
# [KEY] = changes the result.  [SUPPORT] = interface, messages, docs.
#
# Sections:
#   R1  [SUPPORT] The new argument  (original lines 81-81)
#   R2  [SUPPORT] Docstring for the argument  (original lines 119-123)
#   R3  [KEY] Hand `reference` to the mapping  (original lines 136-139)
#   R4  [KEY] Majority numbering is switched off when a reference is given  (original lines 148-148)
#   R5  [KEY] The mapping keys become the table's row labels  (original lines 215-215)
#   R6  [SUPPORT] Docstring: accepted values  (original lines 334-344)
#   R7  [KEY] Residue number of each letter in each sequence  (original lines 352-356)
#   R8  [KEY] Residue number at each alignment column, per structure  (original lines 377-381)
#   R9  [KEY] Remember the kept columns and their consensus residue  (original lines 389-401)
#   R10 [SUPPORT] No reference: previous behaviour (alignment columns)  (original lines 405-406)
#   R11 [KEY] reference="auto"  (original lines 413-414)
#   R12 [SUPPORT] The other ways to name a reference: identifier, position, object  (original lines 415-434)
#   R13 [KEY] Take the chosen structure's own residue numbers  (original lines 435-435)
#   R14 [SUPPORT] Messages: which reference was used, which columns were left out  (original lines 437-447)
#   R15 [KEY] Re-key every structure by the reference's residue numbers  (original lines 448-451)
#   R16 [KEY] How "auto" picks the reference  (original lines 453-473)
#
# Numbering modes: where each runs, in the order the code runs (copy lines / original lines)
#   Which mode runs: comment block at the top of calculate_fingerprint  (copy 163-173 / original 125-135)
#   All modes: R3 builds the mapping, keyed by alignment column  (copy 174-180 / original 136-139)
#   reference=None: R10 returns the alignment-column keys unchanged  (copy 460-465 / original 403-406)
#   Option B, reference numbering (reference=...): R11-R15 re-key every mapping by the
#     reference's residue numbers, to the end of calculate_indices_mapping  (copy 467-522 / original 408-451)
#   Option A, argmax numbering (default: reference=None, residue_numbers=True): R4 and the
#     block below it re-key by the most common residue number; skipped with a reference  (copy 186-219 / original 145-174)
#   Legacy (reference=None, residue_numbers=False): no re-keying, rows stay alignment columns
#   All modes, after numbering: step 1 counts interactions per structure, step 2 adds them
#     up, step 3 builds the table, and R5 turns the keys into row labels  (copy 222-276 / original 177-228)

"""
fingerprints.py
---------------

Factories that take a Structure or multiple structures and produce
an interaction fingerprint.

"""

import subprocess
from collections import defaultdict, Counter
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.AlignIO.FastaIO import Seq, SeqRecord
from Bio.AlignIO import read as read_alignment
from Bio.SeqIO import write as write_sequences

from .core import ProteinResidue


class InteractionFingerprint:
    """
    This class will take a protein-ligand structure,
    analyze its interactions and report a fingerprint
    per residue.

    """

    def __init__(
        self,
        interaction_types=(
            "hydrophobic",
            "hbond-don",
            "hbond-acc",
            "waterbridge",
            "saltbridge",
            "pistacking",
            "pication",
            "halogen",
            "metal",
            "covalent",
        ),
        split_backbone_sidechain_hbonds=False,
    ):
        self.indices = None
        self.split_backbone_sidechain_hbonds = split_backbone_sidechain_hbonds
        self.interaction_types = interaction_types

    def count_interactions_with_hbond_split(self, residue):
        """
        The purpose of this function is to enable the split of sidechain and backbone hydrogen bonds
        """
        interaction_types = []
        for interaction in residue.interactions:
            int_type = interaction.shorthand
            if int_type == "hbond-don" or int_type == "hbond-acc":
                sidechain = interaction.interaction["SIDECHAIN"]
                if sidechain:
                    int_type += "-sc"
                else:
                    int_type += "-bb"
            interaction_types.append(int_type)
        counter = Counter(interaction_types)
        return counter

    def calculate_fingerprint(
        self,
        structures,
        residue_indices=None,
        labeled=True,
        cumulative=True,
        as_dataframe=False,
        remove_non_interacting_residues=False,
        remove_empty_interaction_types=False,
        ensure_same_sequence=True,
        min_consensus=0.9,
        residue_numbers=True,
        #>>> R1 [SUPPORT] The new argument
        #   Default None, so existing calls do not change.
        reference=None,
        #<<< R1
    ):
        """
        Cumulative interaction fingerprint for one or multiple structures.

        Parameters
        ----------
        structures : list of core.Structure objects
        residue_indices :  list of dict[int, <int or None>], or None
            list of dictionaries (one per structure) that maps
            unaligned position in sequence vs aligned position (after
            running Muscle on all the sequences). If not provided,
            it will be auto computed with `self.calculate_indices_mapping`
        labeled : bool
            decide whether to make each fingerprint bit a labeled value
            or simple integer
        cumulative : bool
            defines if the fp is a summed up fp or multiple structures
        as_dataframe : bool
            if true return fp as data_frame, else as array
        remove_non_interacting_residues : bool
            remove all fp bits that belong to residues for which
            there are no interactions
        remove_empty_interaction_types : bool
            remove interaction types that do not report any residues
        ensure_same_sequence : bool
            if true, check that all residues are identical for each position
            across structures. Only meaningful if cumulative=True
        min_consensus : float
            passed to `self.calculate_indices_mapping` when `residue_indices`
            is not provided; ignored otherwise
        residue_numbers : bool
            if True (default), number the rows by the residue number most
            structures have at each position, so they match PDB numbering in
            the plots and PDB/PyMOL output. Positions that fewer than half of
            the structures have (insertions) are left out.
            If False, rows are numbered by alignment column, as before. Column
            numbers drift away from residue numbers after an insertion.
        reference : None, "auto", int, str or Structure
            if given, number the rows by the residues of one reference structure
            instead of by the majority (see `calculate_indices_mapping`); this
            replaces `residue_numbers`. Only used when `residue_indices` is not
            provided.
        """
        # Row numbering: `reference` and `residue_numbers` decide which mode runs.
        # - reference given: Option B, reference numbering. calculate_indices_mapping
        #   returns dicts already keyed by the reference's residue numbers, and
        #   Option A below is skipped.
        # - reference=None, residue_numbers=True (default): Option A, argmax numbering.
        #   The mapping comes back keyed by alignment column and Option A below
        #   re-keys it by the most common residue number.
        # - reference=None, residue_numbers=False: no re-keying, rows stay MUSCLE
        #   alignment columns (the legacy behaviour).
        # If you pass your own `residue_indices`, no mapping is built here; Option A
        # still re-keys it unless `reference` is set or residue_numbers=False.
        #>>> R3 [KEY] Hand `reference` to the mapping
        #   Without this line the argument would do nothing.
        if residue_indices is None:
            residue_indices = self.calculate_indices_mapping(
                structures, min_consensus=min_consensus, reference=reference
            )
        #<<< R3
        if len(structures) != len(residue_indices):
            raise ValueError(
                f"Number of residue indices mappings ({len(residue_indices)}) "
                f"does not match number of structures ({len(structures)})"
            )
        # Option A (default): argmax numbering, to the end of this if-block.
        # Skipped when `reference` is given: Option B has already numbered the rows
        # in calculate_indices_mapping, so re-keying here would number them twice.
        #>>> R4 [KEY] Majority numbering is switched off when a reference is given
        #   Otherwise the reference's numbers would be re-keyed a second time.
        #   This also applies if you pass your own `residue_indices`: they are then left as they are.
        if residue_numbers and reference is None and residue_indices:
        #<<< R4
            # Re-key every mapping from alignment column to residue number.
            # Note: the default changes to residue numbers. If you want the old
            # behaviour to stay the default, use residue_numbers=False instead.
            # Note: the interactions of an inserted residue are not counted. For
            # Mpro-z5gwy that loses nothing, because the column has no interactions.
            numbers = {}  # alignment column -> most common residue number there
            for col in residue_indices[0]:
                found = [
                    m[col]["seq_index"] for m in residue_indices if m[col]["seq_index"] is not None
                ]
                if 2 * len(found) > len(residue_indices):  # skip insertions
                    numbers[col] = Counter(found).most_common(1)[0][0]
            if len(set(numbers.values())) != len(numbers):
                raise ValueError(
                    "Two fingerprint rows got the same residue number; "
                    "use residue_numbers=False and check the alignment."
                )
            n_left_out = len(residue_indices[0]) - len(numbers)
            if n_left_out:
                print(
                    f"! Note: {n_left_out} position(s) that fewer than half of the "
                    f"structures have (insertions) were left out"
                )
            residue_indices = [{numbers[c]: m[c] for c in numbers} for m in residue_indices]
        # End of Option A. Whichever mode ran, the mapping keys are now the final
        # row labels (they become `df.index` below).
        # TODO: Some boolean paths are not covered here! Provide errors or implement missing path.

        # From here on the code is the same for every numbering mode. `residue_indices`
        # holds one dict per structure, all with the same keys in the same order.
        # Counting uses only the dict values (which residue of each structure sits at a
        # position); the keys are used once more, as the DataFrame's row labels.
        # Step 1: one fingerprint per structure, one count per (position, interaction
        # type). seq_index=None becomes a GAP with zero counts. A structure that
        # raises an error is left out of the sum with a warning.
        fingerprints = []
        for structure, indices in zip(structures, residue_indices):
            try:
                fingerprints.append(
                    self._calculate_fingerprint_one_structure(
                        structure, indices.values(), labeled=labeled
                    )
                )
            except Exception as e:
                print(
                    f"! Warning, could not process structure {structure} "
                    f"due to error `{type(e).__name__}`: {e}"
                )

        # Step 2: add up the structures' counts position by position.
        if cumulative:
            cumul_fp = self._acumulate_fingerprints(
                fingerprints, ensure_same_sequence=ensure_same_sequence
            )
            # Step 3: build the table, one column per interaction type and one row
            # per position, in the order of the mapping keys.
            if labeled and as_dataframe:
                plotdata = defaultdict(list)
                for entry in cumul_fp:
                    plotdata[entry.label["type"]].append(entry)
                df = pd.DataFrame.from_dict(
                    {k: [x.value for x in v] for (k, v) in plotdata.items()}
                )
                # The only place the numbering shows: the mapping keys (alignment
                # columns, argmax residue numbers or the reference's residue numbers)
                # become the row labels.
                #>>> R5 [KEY] The mapping keys become the table's row labels
                #   (Unchanged line, but it is where the numbering becomes visible.)
                df.index = residue_indices[0].keys()
                #<<< R5
                # change to eliminate redundant transpose
                if remove_non_interacting_residues:
                    # remove all zero rows
                    df = df.loc[(df != 0).any(axis=1)]
                if remove_empty_interaction_types:
                    # remove all zero columns
                    df = df.loc[:, (df != 0).any(axis=0)]
                return df

        # Every other combination returns the per-structure fingerprints from step 1.
        # Note: with cumulative=True but not (labeled and as_dataframe), the summed
        # `cumul_fp` from step 2 is thrown away here (one of the paths in the TODO above).
        return fingerprints

    def _acumulate_fingerprints(self, fingerprints, ensure_same_sequence=True):
        """
        Calculate the cumulative fingerprint from fingerprints of multiple structures.

        Parameters
        ----------
        fingerprints = list of fingperprints to sum up
        ensure_same_sequence = if true, check that all residues are identical
            for each position across structures.
        """
        summed_fp = []
        # Iterate over the positions in the finger print
        # [ 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 1 ]
        # [ 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 1 ]
        # [ 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 1 ]
        # [ 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 1 ]
        #   ^ -->
        for position in zip(*fingerprints):
            total = sum([getattr(structure, "value", structure) for structure in position])
            if hasattr(position[0], "label"):  # this is the labeled fingerprint!
                labels = [structure.label for structure in position]
                if ensure_same_sequence:
                    # Check all residues are equivalent!
                    for attr in ("name", "seq_index", "chain"):
                        attrs = set(getattr(label["residue"], attr) for label in labels)
                        if len(attrs) > 1:
                            raise ValueError(
                                f"Residue at position {position[0].value} should be the same "
                                f"one across structures. Too many seen values for `{attr}`: {attrs}! "
                                f"Your structures might not be sequence-aligned."
                            )
                types = set(label["type"] for label in labels)
                if len(types) > 1:
                    raise ValueError(
                        f"Position {position[0].value} contains more than one type: {types}."
                    )
                old_res = labels[0]["residue"]
                residue = ProteinResidue(old_res.name, old_res.seq_index, old_res.chain)
                new_label = {"residue": residue, "type": labels[0]["type"]}
                summed_fp.append(_LabeledValue(value=total, label=new_label))
            else:
                summed_fp.append(total)
        return summed_fp

    def _calculate_fingerprint_one_structure(self, structure, indices, labeled=False):
        """
        Calculate the interaction fingerprint for a single structure.

        Parameters
        ----------
        structure = structure object based on pdb file
        indices = list of dict
            each dict contains kwargs that match Structure.get_residue_by
            so it can return a Residue object. For example:
            {"seq_index": 1, "chain": "A"}
        """
        empty_counter = Counter()
        fp_length = len(indices) * len(self.interaction_types)
        fingerprint = []
        for index_kwargs in indices:
            residue = structure.get_residue_by(**index_kwargs)
            if residue:
                if self.split_backbone_sidechain_hbonds:
                    counter = self.count_interactions_with_hbond_split(residue)
                else:
                    counter = residue.count_interactions()
            else:
                # FIXME: This is a bit hacky. Let's see if we can
                # come up with something more elegant.
                residue = ProteinResidue("GAP", 0, None)
                counter = empty_counter
            for interaction in self.interaction_types:
                if labeled:
                    label = {"residue": residue, "type": interaction}
                    n_interactions = _LabeledValue(counter[interaction], label=label)
                else:
                    n_interactions = counter[interaction]
                fingerprint.append(n_interactions)
        assert len(fingerprint) == fp_length, "Expected length not matched"
        if not labeled:
            return np.asarray(fingerprint)
        return fingerprint

    def clear_fingerprint(self):
        self._fingerprint = None

    @staticmethod
    def calculate_indices_mapping(structures, min_consensus=0.9, reference=None):
        """
        Align sequences of `structures` with MUSCLE and map every alignment
        column to the residue each structure has at that column.

        A column is reported when at least `min_consensus` of the structures
        with a residue there share the same (consensus) residue type.
        Structures with a gap, or with a non-consensus residue, at a reported
        column get ``seq_index=None``, which is fingerprinted as a GAP.

        Parameters
        ----------
        structures : list of plipify.core.Structure
        min_consensus : float
            fraction (0-1] of structures with a residue at a column that must
            agree on the residue type for the column to be kept. 1.0 keeps
            only columns where all structures agree.
        reference : None, "auto", int, str or Structure
            what the keys of the returned dicts are.
            None (default): 1-based alignment columns. These drift away from
            residue numbers after an insertion.
            Otherwise: the residue numbers of a reference structure, given as a
            position in `structures`, the start of its identifier (e.g.
            "Mpro-x0771_0A"), one of `structures` itself, or "auto" for the
            structure that best matches the consensus (see `_auto_reference`).
            Kept columns where the reference has no residue (insertions in other
            structures, or residues unresolved in the reference) are left out,
            with a note.

        Returns
        -------
        indices : list of dict[int, dict]
            One dict per structure, all with the same keys (see `reference`).
            Values are kwargs for ``Structure.get_residue_by``.
        """
        #>>> R7 [KEY] Residue number of each letter in each sequence
        #   (Existing code.) Unresolved residues are '-' and keep their place in the count.
        # sequence() has "-" for unresolved residues, so the n-th letter
        # of a sequence sits at seq_index (position in the string + 1)
        sequences = [s.sequence() for s in structures]
        seq_indices = [[i + 1 for i, c in enumerate(s) if c != "-"] for s in sequences]
        ungapped = [s.replace("-", "") for s in sequences]
        #<<< R7

        # positional identifiers: structure identifiers may be missing or duplicated
        identifiers = [f"s{i}" for i in range(len(structures))]
        records = [SeqRecord(Seq(s), id=i) for s, i in zip(ungapped, identifiers)]

        with TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            infile = str(tmp / "in.fasta")
            outfile = str(tmp / "out.fasta")
            logfile = str(tmp / "log.txt")
            write_sequences(records, infile, "fasta")
            subprocess.run(["muscle", "-align", infile, "-output", outfile, "-log", logfile])
            aligned = read_alignment(outfile, "fasta")

        # muscle reorders sequences in its output
        aligned_by_id = {record.id: str(record.seq) for record in aligned}
        rows = [aligned_by_id[i] for i in identifiers]
        for row, seq in zip(rows, ungapped):
            assert row.replace("-", "") == seq, "MUSCLE altered an input sequence"

        #>>> R8 [KEY] Residue number at each alignment column, per structure
        #   (Existing code.) The reference's numbers are read from this.
        # for each structure, the seq_index at each alignment column (None for gaps)
        columns = []
        for row, indices in zip(rows, seq_indices):
            residues = iter(indices)
            columns.append([None if c == "-" else next(residues) for c in row])
        #<<< R8

        old2new = [{} for _ in structures]
        # for col in range(aligned.get_alignment_length()):
        #     residue_types = {row[col] for row in rows} - {"-"}
        #     if len(residue_types) != 1:
        #         continue # current problem - would skip this index if there was not 100% one amino acid in this index

        #>>> R9 [KEY] Remember the kept columns and their consensus residue
        #   `kept` is new. It feeds both the automatic choice and the re-keying.
        kept = []  # (0-based column, consensus residue) for every column kept
        for col in range(aligned.get_alignment_length()):
            residue_types = Counter(row[col] for row in rows if row[col] != "-")
            if not residue_types:
                continue
            consensus, n_consensus = residue_types.most_common(1)[0]
            if n_consensus / sum(residue_types.values()) < min_consensus:
                continue
            kept.append((col, consensus))
            for mapping, row, structure_columns in zip(old2new, rows, columns):
                # structures with a different residue here count as a gap for this column
                seq_index = structure_columns[col] if row[col] == consensus else None
                mapping[col + 1] = {"seq_index": seq_index, "chain": "any"}
        #<<< R9

        # reference=None: the keys stay alignment columns. With residue_numbers=True
        # (the default), Option A in calculate_fingerprint re-keys them afterwards.
        #>>> R10 [SUPPORT] No reference: previous behaviour (alignment columns)
        if reference is None:
            return old2new
        #<<< R10

        # Option B: reference numbering, to the end of this function. Option A (argmax
        # numbering, in calculate_fingerprint) is skipped when a reference is given.
        # Re-key every mapping by the reference's own residue numbers.
        # Uses the reference's unmasked numbers, so a position where the reference
        # has a non-consensus residue still gets a number.
        #>>> R11 [KEY] reference="auto"
        if isinstance(reference, str) and reference == "auto":
            ref = InteractionFingerprint._auto_reference(rows, kept)
        #<<< R11
        #>>> R12 [SUPPORT] The other ways to name a reference: identifier, position, object
        elif isinstance(reference, str):
            matches = [
                i for i, s in enumerate(structures) if (s.identifier or "").startswith(reference)
            ]
            if len(matches) != 1:
                raise ValueError(
                    f"`reference` {reference!r} matches {len(matches)} structures; "
                    "it must match exactly one"
                )
            ref = matches[0]
        elif isinstance(reference, (int, np.integer)) and not isinstance(reference, bool):
            ref = range(len(structures))[reference]  # IndexError if out of range
        else:
            matches = [i for i, s in enumerate(structures) if s is reference]
            if not matches:
                raise ValueError(
                    "`reference` must be None, 'auto', a position in `structures`, "
                    "the start of an identifier, or one of `structures`"
                )
            ref = matches[0]
        #<<< R12
        #>>> R13 [KEY] Take the chosen structure's own residue numbers
        #   Not masked by consensus, so a mutated position still gets a number.
        ref_columns = columns[ref]
        #<<< R13

        #>>> R14 [SUPPORT] Messages: which reference was used, which columns were left out
        print(
            f"Fingerprint positions are numbered like the residues of "
            f"{getattr(structures[ref], 'identifier', None) or f'structures[{ref}]'}."
        )
        dropped = [col for col, _ in kept if ref_columns[col] is None]
        if dropped:
            print(
                f"! Note: {len(dropped)} position(s) have no residue in the reference "
                f"(insertions in other structures, or unresolved in the reference) and "
                f"were left out: alignment column(s) " + ", ".join(str(col + 1) for col in dropped)
            )
        #<<< R14
        #>>> R15 [KEY] Re-key every structure by the reference's residue numbers
        #   Columns where the reference has no residue are dropped here.
        return [
            {ref_columns[col]: mapping[col + 1] for col, _ in kept if ref_columns[col] is not None}
            for mapping in old2new
        ]
        #<<< R15

    #>>> R16 [KEY] How "auto" picks the reference
    #   1. Only columns that more than half of ALL structures have are compared.
    #   2. Most consensus matches wins.
    #   3. Tie: fewest residues in insertion columns.
    #   4. Still tied: the first structure in the list.
    @staticmethod
    def _auto_reference(rows, kept):
        """
        Pick the reference structure for residue numbering: the one that has the
        consensus residue at the most kept columns that most structures share,
        and on a tie the fewest residues in kept columns that most structures
        lack (insertions). The first such structure wins any remaining tie.

        Counting only shared columns matters: an insertion column is often kept
        with 100% agreement (all structures that have a residue there agree), so
        a plain consensus count would favour a structure carrying an insertion.
        """
        shared = {col for col, _ in kept if 2 * sum(row[col] != "-" for row in rows) > len(rows)}

        def score(row):
            matches = sum(row[col] == consensus for col, consensus in kept if col in shared)
            insertions = sum(row[col] != "-" for col, _ in kept if col not in shared)
            return matches, -insertions

        scores = [score(row) for row in rows]
        return max(range(len(rows)), key=scores.__getitem__)
    #<<< R16


class _LabeledValue:
    """
    This class is used to assign additional information to a value in the fingerprint.
    """

    def __init__(self, value, label):
        self.value = value
        self.label = label

    def __repr__(self):
        return "<LabeledValue {} labeled with object {}>".format(self.value, self.label)
