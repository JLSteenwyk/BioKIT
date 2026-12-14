from typing import Any
from Bio.Seq import Seq

from ._columns import column_counts
from .base import Alignment
from .consensus_sequence import _dumb_consensus
from ...helpers.files import read_alignment_alignio


class PSSM:
    def __init__(self, pssm: list[tuple[str, dict[str, float]]]) -> None:
        self.pssm = pssm

    def __getitem__(self, pos: int) -> dict[str, float]:
        return self.pssm[pos][1]

    def __str__(self) -> str:
        out = " "
        all_residues = sorted(self.pssm[0][1])

        for res in all_residues:
            out += "   %s" % res
        out += "\n"

        for item in self.pssm:
            out += "%s " % item[0]
            for res in all_residues:
                out += " %.1f" % item[1][res]

            out += "\n"
        return out


def _get_all_letters(alignment: Any) -> str:
    set_letters: set[str] = set()
    for record in alignment:
        set_letters.update(str(record.seq))
    return "".join(sorted(set_letters))


def _pos_specific_score_matrix(
    alignment: Any,
    axis_seq: Seq | None = None,
    chars_to_ignore: list[str] | str | None = None,
) -> PSSM:
    all_letters = _get_all_letters(alignment)
    if not all_letters:
        raise ValueError("_get_all_letters returned empty string")

    if chars_to_ignore is None:
        chars_to_ignore = []
    elif isinstance(chars_to_ignore, str):
        chars_to_ignore = [chars_to_ignore]
    elif not isinstance(chars_to_ignore, list):
        raise TypeError("chars_to_ignore should be a list.")

    gap_char = "-"
    chars_to_ignore.append(gap_char)

    for char in chars_to_ignore:
        all_letters = all_letters.replace(char, "")

    if axis_seq:
        left_seq = axis_seq
        if len(axis_seq) != alignment.get_alignment_length():
            raise ValueError(
                "Axis sequence length does not equal the get_alignment_length"
            )
    else:
        left_seq = _dumb_consensus(alignment)

    pssm_info: list[tuple[str, dict[str, float]]] = []
    # FASTA rows have unit weight. Count them in blocks while preserving
    # the original dictionary order and integer zeros in the printed table.
    if all(len(char) == 1 for char in chars_to_ignore) and all(
        "weight" not in record.annotations and len(record.seq) == len(left_seq)
        for record in alignment
    ):
        rows = [bytes(record.seq) for record in alignment]
        for start, symbols, counts in column_counts(rows, len(left_seq), uppercase=False):
            indices = {chr(code): i for i, code in enumerate(symbols)}
            selected = [(letter, indices.get(letter)) for letter in all_letters]
            for pos, values in enumerate(counts.tolist(), start):
                scores = {
                    letter: float(values[i]) if i is not None and values[i] else 0
                    for letter, i in selected
                }
                pssm_info.append((left_seq[pos], scores))
        return PSSM(pssm_info)

    for residue_num in range(len(left_seq)):
        score_dict: dict[str, float] = dict.fromkeys(all_letters, 0)
        for record in alignment:
            try:
                this_residue = record.seq[residue_num]
            except IndexError:
                this_residue = None

            if this_residue and this_residue not in chars_to_ignore:
                weight = record.annotations.get("weight", 1.0)
                try:
                    score_dict[this_residue] += weight
                except KeyError:
                    raise ValueError(
                        "Residue %s not found" % this_residue
                    ) from None

        pssm_info.append((left_seq[residue_num], score_dict))

    return PSSM(pssm_info)


class PositionSpecificScoreMatrix(Alignment):
    def __init__(self, args: Any) -> None:
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        alignment = read_alignment_alignio(self.fasta)
        for seqrecord in alignment:
            seqrecord.seq = Seq(str(seqrecord.seq).upper().replace("?", "-"))
        consensus = _dumb_consensus(alignment)
        my_pssm = _pos_specific_score_matrix(
            alignment,
            consensus,
            chars_to_ignore=self.ambiguous_character,
        )
        print(vars(my_pssm))

    def process_args(self, args: Any) -> dict[str, Any]:
        return dict(
            fasta=args.fasta,
            ambiguous_character=args.ambiguous_character,
        )
