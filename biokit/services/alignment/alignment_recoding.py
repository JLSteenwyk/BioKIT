from os import path
from typing import Any

from .base import Alignment
from ...helpers.files import read_alignment_alignio

here = path.dirname(__file__)
_PRESERVED = {"?": "?", "-": "-", "X": "X"}


class AlignmentRecoding(Alignment):
    def __init__(self, args: Any) -> None:
        super().__init__(**self.process_args(args))

    def run(self) -> None:
        if self.fasta is None:
            raise ValueError("fasta cannot be None")
        alignment = read_alignment_alignio(self.fasta)

        recoding_table = self.read_recoding_table(self.code)

        recoded_alignment = self._recode_alignment_strings(alignment, recoding_table)
        for name, sequence in recoded_alignment.items():
            print(f">{name}\n{sequence}")

    @staticmethod
    def _recode_alignment_strings(alignment: Any, recoding_table: dict[str, str]) -> dict[str, str]:
        # Translate each row at once, as in PhyKIT. BioKIT requires a
        # KeyError for unmapped symbols, which str.translate would preserve.
        table = {**recoding_table, **_PRESERVED}
        replacements = {ord(k): v for k, v in table.items() if len(k) == 1}
        allowed = bytes(code for code in replacements if code < 128)
        recoded = {}
        for record in alignment:
            row = bytes(record.seq).upper()
            unknown = row.translate(None, allowed)
            if unknown:
                raise KeyError(chr(unknown[0]))
            recoded[record.id] = row.decode("ascii").translate(replacements)
        return recoded

    def recode_alignment_as_dict(self, alignment: Any, recoding_table: dict[str, str]) -> dict[str, list[str]]:
        # Keep one element per input site, even for multi-character codes.
        table = {**recoding_table, **_PRESERVED}
        return {
            record.id: [table[char] for char in str(record.seq).upper()]
            for record in alignment
        }

    def read_recoding_table(self, recoding: str | None) -> dict[str, str]:
        """
        return translation table with codons as keys and amino acids as values
        """

        recoding_table: dict[str, str] = {}

        if recoding is None:
            print("Please specify a recoding table")
            raise SystemExit(1)
        elif recoding == "RY-nucleotide":
            pathing = path.join(here, "../../recoding_tables/RY-nucleotide.txt")
        elif recoding == "SandR-6":
            pathing = path.join(here, "../../recoding_tables/S_and_R-6.txt")
        elif recoding == "KGB-6":
            pathing = path.join(here, "../../recoding_tables/KGB-6.txt")
        elif recoding == "Dayhoff-6":
            pathing = path.join(here, "../../recoding_tables/Dayhoff-6.txt")
        elif recoding == "Dayhoff-9":
            pathing = path.join(here, "../../recoding_tables/Dayhoff-9.txt")
        elif recoding == "Dayhoff-12":
            pathing = path.join(here, "../../recoding_tables/Dayhoff-12.txt")
        elif recoding == "Dayhoff-15":
            pathing = path.join(here, "../../recoding_tables/Dayhoff-15.txt")
        elif recoding == "Dayhoff-18":
            pathing = path.join(here, "../../recoding_tables/Dayhoff-18.txt")
        # case handling for a custom translation table
        else:
            pathing = str(recoding)

        with open(pathing) as code:
            for line in code:
                parts = line.split()
                recoding_table[parts[1]] = parts[0].upper()

        return recoding_table

    def process_args(self, args: Any) -> dict[str, Any]:
        return dict(
            fasta=args.fasta,
            code=args.code
        )
