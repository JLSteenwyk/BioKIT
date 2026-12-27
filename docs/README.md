# BioKIT documentation

This directory contains the Sphinx source for the [online documentation](https://jlsteenwyk.com/BioKIT/).

To build the documentation locally:

```shell
python -m venv .venv
source .venv/bin/activate
python -m pip install -r docs/requirements.txt
make -C docs html
```

To preview changes with live reload, run `make -C docs watch`.

To run the tutorial checks locally, install BioKIT in the same environment
and build with the CI options.

```shell
python -m pip install -e .
make -C docs html SPHINXOPTS="-E -a -W -t check_tutorials"
```

Each tutorial runs in its own temporary directory with copies of its
downloads. Follow each shell example with a text block showing its output.
Use ``:class: output-excerpt`` on a text block that shows only the first
lines of a longer report.

The fly tutorial assembles its download and vector figures in
``docs/_build/flies/`` during a normal build. The release wheel and sdist
do not ship the fly example. The example uses public data under CC BY 4.0.
Read [the data notes](data/flies/README.md) before making changes. To refresh
the figure inputs, run ``python compare.py`` on a copy of that folder,
review ``results/pairs.tsv`` against the versioned ``pairs.tsv``, and run
the tests and executable build. The checked build replays the unzipped
example, compares all rows at both thresholds and checks the regenerated
vector files against the four downloads. It requires no network access.
