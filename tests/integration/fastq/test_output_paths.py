import os
import sys

import pytest

from biokit.biokit import Biokit


READS = '@one\nACGT\n+\nIIII\n'


def run(monkeypatch, command, *args):
    monkeypatch.setattr(sys, "argv", ["biokit", command, *map(str, args)])
    Biokit()


@pytest.mark.integration
@pytest.mark.parametrize("command", ["subset_se_fastq", "trim_se_fastq", "trim_se_adapters_fastq", "fastq_to_fasta"])
def test_explicit_output_cannot_replace_input(command, monkeypatch, tmp_path):
    reads = tmp_path / "reads.fastq"
    reads.write_text(READS)
    with pytest.raises(SystemExit, match="conflicts"):
        run(monkeypatch, command, reads, "-o", reads)
    assert reads.read_text() == READS


@pytest.mark.integration
@pytest.mark.parametrize("make_link", [os.link, os.symlink])
def test_output_link_to_input_is_rejected(make_link, monkeypatch, tmp_path):
    reads = tmp_path / "reads.fq"
    reads.write_text(READS)
    link = tmp_path / "alias.fa"
    make_link(reads, link)
    with pytest.raises(SystemExit, match="conflicts"):
        run(monkeypatch, "fq2fa", reads, "-o", link)
    assert reads.read_text() == READS


@pytest.mark.integration
@pytest.mark.parametrize(("name", "output"), [
    ("reads.txt", "reads.txt_trimmed.fq"), ("reads", "reads_trimmed.fq"),
    ("reads.FASTQ", "reads_trimmed.fq"), ("reads.afq", "reads.afq_trimmed.fq"),
])
def test_default_output_names(name, output, monkeypatch, tmp_path):
    reads = tmp_path / name
    reads.write_text(READS)
    run(monkeypatch, "trim_se_fastq", reads)
    assert reads.read_text() == READS
    assert (tmp_path / output).read_text().splitlines()[1] == "ACGT"


@pytest.mark.integration
@pytest.mark.parametrize(("command", "suffix"), [
    ("subset_pe_fastq", "_subset.fq"),
    ("trim_pe_fastq", "_paired_trimmed.fq"),
    ("trim_pe_adapters_fastq", "_paired_adapter_trimmed.fq"),
])
def test_paired_collision_checked_before_first_write(command, suffix, monkeypatch, tmp_path):
    first, second = tmp_path / ("reads" + suffix), tmp_path / "reads.fq"
    for mate in (first, second):
        mate.write_text(READS)
    with pytest.raises(SystemExit, match="conflicts"):
        run(monkeypatch, command, first, second)
    assert sorted(tmp_path.iterdir()) == sorted([first, second])
    assert first.read_text() == second.read_text() == READS


@pytest.mark.integration
def test_overlapping_paired_outputs_are_rejected(monkeypatch, tmp_path):
    for name in ("reads.fq", "reads.fastq"):
        (tmp_path / name).write_text(READS)
    with pytest.raises(SystemExit, match="conflicts"):
        run(monkeypatch, "subset_pe_fastq", tmp_path / "reads.fq", tmp_path / "reads.fastq")
    assert {p.name for p in tmp_path.iterdir()} == {"reads.fq", "reads.fastq"}


@pytest.mark.integration
def test_file_backed_stdin_cannot_be_replaced(monkeypatch, tmp_path):
    reads = tmp_path / "reads.fq"
    reads.write_text(READS)
    with reads.open() as stream:
        monkeypatch.setattr(sys, "stdin", stream)
        with pytest.raises(SystemExit, match="conflicts with standard input"):
            run(monkeypatch, "fq2fa", "-", "-o", reads)
    assert reads.read_text() == READS


@pytest.mark.integration
def test_output_case_follows_destination_filesystem(monkeypatch, tmp_path):
    first, second = tmp_path / "MATE.fq", tmp_path / "mate.fastq"
    first.write_text(READS)
    second.write_text(READS)
    if (tmp_path / "mate.fq").exists():
        with pytest.raises(SystemExit, match="conflicts"):
            run(monkeypatch, "subset_pe_fastq", first, second)
        assert not (tmp_path / "MATE_subset.fq").exists()
    else:
        run(monkeypatch, "subset_pe_fastq", first, second, "-p", "100")
        assert (tmp_path / "MATE_subset.fq").read_text().splitlines()[1] == "ACGT"
        assert (tmp_path / "mate_subset.fq").read_text().splitlines()[1] == "ACGT"
