"""
Tests for the sequence alignment mapping in plipify.fingerprints.

Run with `pytest -s` to see the printed alignments.
"""

import shutil

import pytest

from plipify.fingerprints import InteractionFingerprint

pytestmark = pytest.mark.skipif(shutil.which("muscle") is None, reason="muscle not installed")


class FakeStructure:
    """Minimal stand-in for plipify.core.Structure: only what the mapping needs."""

    def __init__(self, identifier, sequence):
        self.identifier = identifier
        self._sequence = sequence

    def sequence(self):
        return self._sequence

    def get_residue_by(self, **kwargs):
        # no interaction data: every position is an empty fingerprint bit
        return None

    def __repr__(self):
        return f"FakeStructure({self.identifier!r}, {self._sequence!r})"


def map_and_show(*structures):
    """Run the mapping, print it as a small table and return seq_index lists per structure."""
    mappings = InteractionFingerprint.calculate_indices_mapping(list(structures))
    columns = list(mappings[0])
    print()
    print("column    " + "".join(f"{c:>3}" for c in columns))
    for structure, mapping in zip(structures, mappings):
        indices = [mapping.get(c, {}).get("seq_index") for c in columns]
        letters = ["-" if i is None else structure.sequence()[i - 1] for i in indices]
        print(f"{structure.identifier:<10}" + "".join(f"{letter:>3}" for letter in letters))
        print("seq_index " + "".join(f"{'.' if i is None else i:>3}" for i in indices))
    return [list(mapping) for mapping in mappings], [
        [v["seq_index"] for v in mapping.values()] for mapping in mappings
    ]


def test_identical_sequences():
    """
    Same sequence twice: no gaps, column i is residue i in both.

    FAIL if any column maps to a different residue number.
    """
    keys, (a, b) = map_and_show(FakeStructure("a", "MKTAYW"), FakeStructure("b", "MKTAYW"))

    assert a == b == [1, 2, 3, 4, 5, 6]


def test_insertion():
    """
    b has an extra G, so muscle puts a gap in a at column 3:

        a  MK-TAYW
        b  MKGTAYW

    FAIL if a and b get different keys, or if a loses residues after the gap.
    The old code did both: it compared a before and after alignment letter by
    letter, so after the gap nothing matched and a kept only residues 1-2.
    """
    keys, (a, b) = map_and_show(FakeStructure("a", "MKTAYW"), FakeStructure("b", "MKGTAYW"))

    assert keys[0] == keys[1], "a and b must have the same keys"
    assert a == [1, 2, None, 3, 4, 5, 6]
    assert b == [1, 2, 3, 4, 5, 6, 7]


def test_missing_residues():
    """
    b has residues 1, 2 and 6 missing in the crystal structure ("-" in sequence()):

        a  MKTAYWQR
        b  --TAY-QR

    FAIL if b's residues lose their real numbers (3, 4, 5, 7, 8).
    """
    keys, (a, b) = map_and_show(FakeStructure("a", "MKTAYWQR"), FakeStructure("b", "--TAY-QR"))

    assert keys[0] == keys[1], "a and b must have the same keys"
    assert a == [1, 2, 3, 4, 5, 6, 7, 8]
    assert b == [None, None, 3, 4, 5, None, 7, 8]


# A homologue with an extra G (like Mpro-z5gwy), plus three wild-type structures:
#
#     homolog  MKGTAYW
#     wt0-2    MK-TAYW
#
# The insertion column 3 is kept, so alignment columns after it are one higher
# than the wild-type residue numbers.
_WITH_HOMOLOG = [FakeStructure("homolog", "MKGTAYW")] + [
    FakeStructure(f"wt{i}", "MKTAYW") for i in range(3)
]


def _fp(**kwargs):
    return InteractionFingerprint().calculate_fingerprint(
        _WITH_HOMOLOG, labeled=True, as_dataframe=True, ensure_same_sequence=False, **kwargs
    )


def test_rows_are_residue_numbers_after_insertion():
    """
    residue_numbers=True (default): rows are the wild-type residue numbers and
    the insertion column is left out.

    FAIL if rows follow alignment columns (1-7) instead of wild-type residues (1-6).
    """
    assert list(_fp().index) == [1, 2, 3, 4, 5, 6]


def test_alignment_columns_kept_on_request():
    """FAIL if residue_numbers=False no longer gives the alignment columns (1-7)."""
    assert list(_fp(residue_numbers=False).index) == [1, 2, 3, 4, 5, 6, 7]
