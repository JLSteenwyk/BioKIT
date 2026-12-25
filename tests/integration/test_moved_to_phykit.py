import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SAMPLES = Path(__file__).parent.parent / "sample_files"
FASTA = SAMPLES / "simple.fa"


def run(*args):
    return subprocess.run(
        [sys.executable, "-c", "from biokit.biokit import main; main()", *map(str, args)],
        capture_output=True, text=True, timeout=120,
    )


@pytest.mark.integration
@pytest.mark.parametrize(
    "command, alias, options, stdout",
    [
        ("alignment_length", "aln_len", [], "6\n"),
        ("alignment_recoding", "recode", ["-c", "RY-nucleotide"], None),
        ("faidx", "ge", ["-e", "1"], None),
        ("gc_content", "gc", [], None),
        ("parsimony_informative_sites", "pis", [], None),
        ("variable_sites", "vs", [], None),
    ],
)
def test_moved_command_works_and_prints_notice(command, alias, options, stdout):
    for name in (command, alias):
        result = run(name, FASTA, *options)
        assert result.returncode == 0, result.stderr
        assert result.stdout
        assert "Notice" not in result.stdout
        if stdout is not None:
            assert result.stdout == stdout
        assert result.stderr.count("Notice:") == 1
        assert f"Use 'phykit {command}' instead" in result.stderr


@pytest.mark.integration
def test_rename_fasta_entries_works_and_prints_notice(tmp_path):
    fasta = shutil.copy(FASTA, tmp_path / "in.fa")
    idmap = tmp_path / "map.txt"
    idmap.write_text("1\tone\n")
    output = tmp_path / "out.fa"
    result = run("rename_fasta_entries", fasta, "-i", idmap, "-o", output)
    assert result.returncode == 0, result.stderr
    assert "Use 'phykit rename_fasta_entries' instead" in result.stderr
    assert any(">one" in path.read_text() for path in tmp_path.glob("out.fa*"))


@pytest.mark.integration
def test_other_commands_print_no_notice():
    result = run("alignment_summary", FASTA)
    assert result.returncode == 0
    assert result.stderr == ""


@pytest.mark.integration
def test_help_names_replacement():
    result = run("gc_content", "-h")
    assert 'Use "phykit gc_content" instead' in result.stdout
    assert result.stderr == ""
