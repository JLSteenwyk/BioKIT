from argparse import Namespace
from collections import Counter
from itertools import combinations, combinations_with_replacement

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from biokit.services.alignment import _columns
from biokit.services.alignment.alignment_recoding import AlignmentRecoding
from biokit.services.alignment.base import Alignment
from biokit.services.alignment.consensus_sequence import _dumb_consensus
from biokit.services.alignment.position_specific_score_matrix import _pos_specific_score_matrix
from biokit.services.alignment.transition_transversion_ratio import TransitionTransversionRatio


def _alignment(*rows):
    return MultipleSeqAlignment(SeqRecord(Seq(row), id=str(i)) for i, row in enumerate(rows))


@pytest.mark.parametrize("mode", ["auto", "dna", "protein"])
@pytest.mark.parametrize("last", ["c", "e"])
def test_site_counts_across_blocks(monkeypatch, mode, last):
    # Only the last character distinguishes the two alphabets. In auto
    # mode this changes the classification of N in the very first column.
    monkeypatch.setattr(_columns, "_MAX_BLOCK_CELLS", 8)
    rows = ["nA-AGtC", "Na?agTc", "aG*CT-C", "AgxGT?" + last]
    aln = _alignment(*rows)
    service = Alignment(sequence_type=mode)
    dna = mode == "dna" or (mode == "auto" and last == "c")
    missing = "-?*XN" if dna else "-?*X"
    expected = []
    for i, column in enumerate(zip(*rows)):
        counts = Counter(c for c in "".join(column).upper() if c not in missing)
        if sum(n >= 2 for n in counts.values()) >= 2:
            label = "parsimony_informative_site_and_variable_site"
        elif len(counts) > 1:
            label = "variable_site"
        elif counts:
            label = "constant_site"
        else:
            label = "Not_pis_vs_cs"
        expected.append([i, label])

    length = aln.get_alignment_length()
    informative = sum("informative" in label for _, label in expected)
    variable = sum("variable" in label for _, label in expected)
    constant = sum(label == "constant_site" for _, label in expected)
    assert service.determine_pis_vs_cs(aln, length) == (informative, variable, constant, expected)
    summary = service._count_sites(aln, length)
    assert (summary.informative, summary.variable, summary.constant) == (informative, variable, constant)
    assert summary.sites == []
    assert summary.frequencies == Counter("".join(rows).upper())


def test_ambiguity_codes_preserve_biokit_auto_detection():
    # In BioKIT, R and Y alone do not make this a protein alignment.
    aln = _alignment("nR", "NY", "Ar", "ay")
    assert Alignment().determine_pis_vs_cs(aln, 2)[:3] == (1, 1, 1)
    assert Alignment(sequence_type="protein").determine_pis_vs_cs(aln, 2)[:3] == (2, 2, 0)


def test_empty_alignment_and_large_counts():
    assert Alignment().determine_pis_vs_cs(_alignment(), 0) == (0, 0, 0, [])
    _, symbols, counts = next(_columns.column_counts([b"a"] * 65537, 1))
    assert symbols.tolist() == [ord("A")]
    assert counts.tolist() == [[65537]]


def test_short_rows_do_not_shift_column_boundaries():
    # Even when the combined byte length divides evenly into rows, a
    # partial row must not shift the letters in all subsequent rows.
    with pytest.raises(IndexError):
        next(_columns.column_counts([b"A", b"C", b"GA"], 2))


def test_recode_custom_codes_and_unknown_symbols():
    service = AlignmentRecoding(Namespace(fasta=None, code=None))
    table = {"A": "AB", "C": "1", "-": "ignored", "X": "ignored"}
    aln = _alignment("a?-xc", "c?-XA")
    assert service.recode_alignment_as_dict(aln, table) == {
        "0": ["AB", "?", "-", "X", "1"], "1": ["1", "?", "-", "X", "AB"]
    }
    assert service._recode_alignment_strings(aln, table) == {"0": "AB?-X1", "1": "1?-XAB"}
    aln[1].id = aln[0].id
    assert service._recode_alignment_strings(aln, table) == {"0": "1?-XAB"}
    for recode in (service.recode_alignment_as_dict, service._recode_alignment_strings):
        with pytest.raises(KeyError) as error:
            recode(_alignment("aZB"), table)
        assert error.value.args == ("Z",)


def test_consensus_case_ties_and_support(monkeypatch):
    monkeypatch.setattr(_columns, "_MAX_BLOCK_COLUMNS", 2)
    aln = _alignment("aA-A?G", "aA.A?G", "AA--.T", "AT..-.")
    assert str(_dumb_consensus(aln, threshold=2 / 3, ambiguous="!")) == "!A!A?G"
    assert str(_dumb_consensus(aln, threshold=0.75, require_multiple=True)) == "XAXA?X"
    assert str(_dumb_consensus(_alignment("A-", ".."), require_multiple=True)) == "XX"


def test_score_matrix_includes_absent_letters_and_respects_weights(monkeypatch):
    monkeypatch.setattr(_columns, "_MAX_BLOCK_COLUMNS", 1)
    aln = _alignment("A-C", "AXG", "G-C")
    fast = _pos_specific_score_matrix(aln, chars_to_ignore="X")
    assert fast[0] == {"A": 2.0, "C": 0, "G": 1.0}
    assert fast[1] == {"A": 0, "C": 0, "G": 0}
    aln[0].annotations["weight"] = 1.0
    assert repr(_pos_specific_score_matrix(aln, chars_to_ignore="X").pssm) == repr(fast.pssm)
    aln[0].annotations["weight"] = 0.25
    assert _pos_specific_score_matrix(aln, chars_to_ignore="X")[2] == {"A": 0, "C": 1.25, "G": 1.0}


def test_transition_counts_match_explicit_pairs():
    for column in combinations_with_replacement("ACGTN-?", 6):
        if "-" in column or "?" in column:
            expected = (0, 0, "gap")
        else:
            pairs = [a + b for a, b in combinations(column, 2) if a != b and "N" not in (a, b)]
            ti = sum(pair in {"AG", "CT"} for pair in pairs)
            tv = len(pairs) - ti
            expected = (ti, tv, "transversion" if tv else "transition" if ti else "constant")
        ti, tv, sites = TransitionTransversionRatio._scan_alignment(_alignment(*column), 1)
        assert (ti, tv, sites) == (expected[0], expected[1], [(1, expected[2])])


def test_pair_counts_above_signed_32_bit_range():
    rows = list(_alignment("A", "G")) * 50000
    assert TransitionTransversionRatio._scan_alignment(rows, 1, include_sites=False) == (2500000000, 0, [])


def test_pair_labels_keep_one_based_positions_across_blocks(monkeypatch):
    monkeypatch.setattr(_columns, "_MAX_BLOCK_COLUMNS", 2)
    aln = _alignment("aA-Cng", "gCAAnt", "aGA?nc", "gTACng")
    assert TransitionTransversionRatio._scan_alignment(aln, 6) == (
        7, 8, [(1, "transition"), (2, "transversion"), (3, "gap"),
               (4, "gap"), (5, "constant"), (6, "transversion")]
    )
