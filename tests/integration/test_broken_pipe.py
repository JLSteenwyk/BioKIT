import subprocess
import sys
from pathlib import Path

import pytest

SAMPLE = (
    Path(__file__).parent.parent
    / "sample_files"
    / "GCF_000146045.2_R64_cds_from_genomic.fna"
)


@pytest.mark.integration
def test_closed_pipe_exits_quietly():
    # Equivalent to `biokit enc cds.fa | head -1`: output is larger than the
    # pipe buffer, so writing continues after the reader has gone.
    proc = subprocess.Popen(
        [sys.executable, "-c", "from biokit.biokit import main; main()",
         "enc", str(SAMPLE)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    assert proc.stdout is not None and proc.stderr is not None
    first = proc.stdout.readline()
    proc.stdout.close()
    stderr = proc.stderr.read().decode()
    proc.wait(timeout=120)
    assert first.startswith(b"lcl|")
    assert "Traceback" not in stderr
    assert "BrokenPipeError" not in stderr
