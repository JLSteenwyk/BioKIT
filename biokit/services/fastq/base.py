from os import fstat, path
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unicodedata import normalize

from ..base import BaseService

here = path.dirname(__file__)


class FastQ(BaseService):
    def __init__(
        self,
        *args,
        adapters=None,
        fastq=None,
        fastq1=None,
        fastq2=None,
        length=None,
        minimum=None,
        output_file=None,
        reads_stdin=False,
        percent=None,
        seed=None,
        verbose=None,
        **kwargs,
    ):
        self.adapters = adapters
        self.fastq = fastq
        self.fastq1 = fastq1
        self.fastq2 = fastq2
        self.length = length
        self.minimum = minimum
        self.output_file = output_file
        self.percent = percent
        self.seed = seed
        self.verbose = verbose
        self.output_format = kwargs.get("output_format")

        if output_file is not None:
            self.check_output_paths([output_file], reads_stdin=reads_stdin)

    @staticmethod
    def output_name(filename: str, suffix: str) -> str:
        stem, extension = path.splitext(filename)
        return (stem if extension.lower() in {".fq", ".fastq"} else str(filename)) + suffix

    def paired_output_paths(self, *suffixes: str) -> list[str]:
        outputs = [
            self.output_name(mate, suffix)
            for suffix in suffixes for mate in (self.fastq1, self.fastq2)
        ]
        self.check_output_paths(outputs)
        return outputs

    def check_output_paths(self, outputs: list[str], *, reads_stdin: bool = False) -> None:
        """Check the whole set before any file is opened for writing."""
        inputs = [name for name in (self.fastq, self.fastq1, self.fastq2) if name is not None]
        if self.adapters and path.isfile(self.adapters):
            inputs.append(self.adapters)
        stdin_stat = None
        if reads_stdin:
            inputs.remove("-")
            try:
                stdin_stat = fstat(sys.stdin.fileno())
            except (OSError, ValueError):
                pass  # An in-memory stream has no filesystem identity.

        reserved = [Path(name).resolve() for name in inputs]
        for name in outputs:
            dest = Path(name).resolve()
            if stdin_stat is not None and dest.exists() and path.samestat(stdin_stat, dest.stat()):
                raise SystemExit(f"FASTQ output '{name}' conflicts with standard input.")
            if any(self._same_path(dest, other) for other in reserved):
                raise SystemExit(f"FASTQ output '{name}' conflicts with an input or another output. "
                                 "Use distinct file paths.")
            reserved.append(dest)

    @staticmethod
    def _same_path(first: Path, second: Path) -> bool:
        if first == second:
            return True
        if first.exists() and second.exists():
            return first.samefile(second)
        if normalize("NFD", first.name.casefold()) != normalize("NFD", second.name.casefold()):
            return False
        if not first.parent.samefile(second.parent):
            return False
        # Ask the destination filesystem whether two as-yet-uncreated names
        # differing in case or Unicode normalization would denote one file.
        with TemporaryDirectory(dir=first.parent) as probe:
            (Path(probe) / first.name).touch()
            return (Path(probe) / second.name).exists()

    def read_adapter_table(self, adapters: str) -> dict:
        """
        return adapter table with adapter name as key and adapter sequence as value
        """

        adapter_table = dict()

        if adapters is None or adapters == "TruSeq2-SE":
            pathing = path.join(here, "../../adapters/TruSeq2-SE.txt")
        elif adapters == "TruSeq2-PE":
            pathing = path.join(here, "../../adapters/TruSeq2-PE.txt")
        elif adapters == "TruSeq3-PE-2":
            pathing = path.join(here, "../../adapters/TruSeq3-PE-2.txt")
        elif adapters == "TruSeq3-PE":
            pathing = path.join(here, "../../adapters/TruSeq3-PE.txt")
        elif adapters == "TruSeq3-SE":
            pathing = path.join(here, "../../adapters/TruSeq3-SE.txt")
        elif adapters == "NexteraPE-PE":
            pathing = path.join(here, "../../adapters/NexteraPE-PE.txt")
        # case handling for a custom translation table
        else:
            pathing = str(adapters)

        with open(pathing) as code:
            for line in code:
                line = line.split()
                adapter_table[line[0]] = line[1]
        return adapter_table
