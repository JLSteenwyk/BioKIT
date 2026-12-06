"""Run tutorial shell examples when Sphinx builds with -t check_tutorials."""

import difflib
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from docutils import nodes
from sphinx import addnodes
from sphinx.errors import SphinxError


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

        script = ["set -euo pipefail"]
        examples = list(zip(blocks[::2], blocks[1::2]))
        for number, (command, _) in enumerate(examples, start=1):
            script.extend(["{", command.astext(), f"}} > .example-{number}"])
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
    if app.tags.has("check_tutorials"):
        app.connect("doctree-read", check_examples)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
