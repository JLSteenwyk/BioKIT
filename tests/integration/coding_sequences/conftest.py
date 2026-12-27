import sys

import pytest

from biokit.biokit import Biokit


@pytest.fixture
def cli(monkeypatch, capsys):
    def run(*args, error=None):
        monkeypatch.setattr(sys, "argv", ["biokit", *map(str, args)])
        if error:
            with pytest.raises(SystemExit) as exit_info:
                Biokit()
            result = capsys.readouterr()
            assert exit_info.value.code == 2
            assert result.out == ""
            assert error in result.err
            return result.err
        Biokit()
        return capsys.readouterr().out

    return run
