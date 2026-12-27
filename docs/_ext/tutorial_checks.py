"""Run tutorial shell examples when Sphinx builds with -t check_tutorials."""

import csv
import difflib
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from docutils import nodes
from sphinx import addnodes
from sphinx.errors import SphinxError


def build_fly_example(app):
    """Make a single download from the same inputs used by the tutorial tests."""
    inputs = Path(app.srcdir) / "data/flies"
    out = Path(app.srcdir) / "_build/flies"
    out.mkdir(exist_ok=True, parents=True)
    names = ["README.md", "compare.py", "figures.py", "rebuild.py", "samples.tsv", "orthogroups.tsv"]
    with (inputs / "samples.tsv").open(newline="") as handle:
        fastas = [row["fasta"] for row in csv.DictReader(handle, delimiter="\t")]
    if len(fastas) != 12 or len(set(fastas)) != 12 or any(
        Path(name).name != name or not name.endswith(".fa.gz") for name in fastas
    ):
        raise SphinxError("Expected 12 distinct FASTA filenames in samples.tsv")
    names += sorted(fastas)
    files = {name: (inputs / name).read_bytes() for name in names}
    files["LICENSE.md"] = (Path(app.srcdir).parent / "LICENSE.md").read_bytes()
    files["SHA256SUMS"] = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in files.items()
    ).encode()
    subprocess.run(
        [sys.executable, inputs / "figures.py", inputs / "pairs.tsv", out],
        env={**os.environ, "MPLBACKEND": "Agg"}, check=True, timeout=60,
    )
    with ZipFile(out / "fly-codons.zip", "w") as archive:
        for name, data in files.items():
            archive.writestr(ZipInfo(f"fly-codons/{name}"), data, compress_type=ZIP_DEFLATED)


def lines(text):
    # Tables in the guides are aligned with spaces. The CLI writes tabs.
    return [" ".join(row.split()) for row in text.strip().splitlines()]


def check_examples(app, document):
    page = app.env.docname
    if not page.startswith("tutorials/") or page == "tutorials/index":
        return

    blocks = list(document.findall(nodes.literal_block))
    if not blocks or [block.get("language") for block in blocks] != ["shell", "text"] * (len(blocks) // 2):
        raise SphinxError(f"{page}: pair each shell example with its expected text output")

    with TemporaryDirectory(prefix="biokit-tutorial-") as directory:
        work = Path(directory)
        for link in document.findall(addnodes.download_reference):
            _, source = app.env.relfn2path(link["reftarget"], page)
            shutil.copy(source, work)

        if page == "tutorials/fly-codons":
            with ZipFile(work / "fly-codons.zip") as archive:
                names = archive.namelist()
                if len(set(names)) != len(names) or any(
                    Path(name).parent != Path("fly-codons") or "\\" in name for name in names
                ):
                    raise SphinxError("Unexpected path in fly example")
                checks = archive.read("fly-codons/SHA256SUMS").decode().splitlines()
                payloads = {"fly-codons/" + line.split("  ")[1] for line in checks}
                if len(checks) != len(payloads) or set(names) != payloads | {"fly-codons/SHA256SUMS"}:
                    raise SphinxError("The fly checksum list must cover every payload exactly once")
                for line in checks:
                    digest, name = line.split("  ")
                    if sha256(archive.read(f"fly-codons/{name}")).hexdigest() != digest:
                        raise SphinxError(f"Checksum mismatch for {name}")

        script = ["set -euo pipefail", 'examples="$PWD"']
        examples = list(zip(blocks[::2], blocks[1::2]))
        for number, (command, _) in enumerate(examples, start=1):
            script.extend(["{", command.astext(), f'}} > "$examples/.example-{number}"'])
        result = subprocess.run(
            ["bash", "-c", "\n".join(script)], cwd=work,
            env={**os.environ, "MPLBACKEND": "Agg"}, capture_output=True, text=True, timeout=300,
        )
        if result.returncode:
            raise SphinxError(f"{page}: example exited with {result.returncode}\n{result.stderr}")

        for number, (_, output) in enumerate(examples, start=1):
            expected = lines(output.astext())
            actual = lines((work / f".example-{number}").read_text())
            if "output-excerpt" in output["classes"]:
                actual = actual[:len(expected)]
            if actual != expected:
                diff = "\n".join(difflib.unified_diff(expected, actual, "documented", "actual", lineterm=""))
                raise SphinxError(f"{page}, example {number}:\n{diff}")

        if page == "tutorials/fly-codons":
            results = work / "fly-codons" / "results"
            if (results / "pairs.tsv").read_bytes() != (work / "pairs.tsv").read_bytes():
                raise SphinxError("Fly comparison table differs from the published example")
            for stem in ("pooled", "paired"):
                svg = ElementTree.parse(results / f"{stem}.svg")
                if not svg.findall(".//{http://www.w3.org/2000/svg}path"):
                    raise SphinxError(f"No vector graphics in {stem}.svg")
                if svg.findall(".//{http://www.w3.org/2000/svg}image"):
                    raise SphinxError(f"Unexpected raster image in {stem}.svg")
                if not (results / f"{stem}.pdf").read_bytes().startswith(b"%PDF-"):
                    raise SphinxError(f"Missing PDF for {stem}")
                for fmt in ("pdf", "svg"):
                    name = f"{stem}.{fmt}"
                    if (results / name).read_bytes() != (work / name).read_bytes():
                        raise SphinxError(f"Regenerated {name} differs from the figure download")

        if page == "tutorials/codon-bias":
            from PIL import Image
            for filename in ("enc_plot.png", "pr2_plot.png"):
                with Image.open(work / filename) as plot:
                    if plot.format != "PNG":
                        raise SphinxError(f"{page}: expected PNG in {filename}")
                    plot.verify()
        if page == "tutorials/fastq":
            from Bio import SeqIO
            expected_reads = [("intact", "ACGTTGCA"), ("trimmed", "CGTACG")]
            for filename, fmt in (("retained.fa", "fasta"), ("retained.fq", "fastq")):
                reads = list(SeqIO.parse(work / filename, fmt))
                if [(read.id, str(read.seq)) for read in reads] != expected_reads:
                    raise SphinxError(f"{page}: incorrect retained sequences in {filename}")
                if fmt == "fastq" and any(read.letter_annotations["phred_quality"] != [40] * len(read) for read in reads):
                    raise SphinxError(f"{page}: incorrect retained qualities in {filename}")


def setup(app):
    app.connect("builder-inited", build_fly_example)
    if app.tags.has("check_tutorials"):
        app.connect("doctree-read", check_examples)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
