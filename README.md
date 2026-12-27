# BioKIT — Command-line tools for molecular sequence analysis

BioKIT is a bioinformatics toolkit for analyzing molecular sequences, multiple sequence alignments, sequencing reads, and genome assemblies. The PyPI distribution is [`jlsteenwyk-biokit`](https://pypi.org/project/jlsteenwyk-biokit/).

<p align="center">
  <a href="https://github.com/jlsteenwyk/biokit">
    <img src="https://raw.githubusercontent.com/JLSteenwyk/BioKIT/main/docs/_static/img/biokit_logo.jpg" alt="BioKIT logo" width="400">
  </a>
  <p align="center">
    <a href="https://jlsteenwyk.com/BioKIT/">Docs</a>
    ·
    <a href="https://github.com/jlsteenwyk/biokit/issues">Report Bug</a>
    ·
    <a href="https://github.com/jlsteenwyk/biokit/issues">Request Feature</a>
  </p>
    <p align="center">
        <a href="https://github.com/JLSteenwyk/BioKIT/actions" alt="Build">
            <img src="https://img.shields.io/github/actions/workflow/status/JLSteenwyk/BioKIT/ci.yml?branch=main">
        </a>
        <a href="https://codecov.io/gh/JLSteenwyk/BioKIT" alt="Coverage">
          <img src="https://codecov.io/gh/JLSteenwyk/BioKIT/branch/main/graph/badge.svg?token=5X9C6YAVIG">
        </a>
        <a href="https://github.com/jlsteenwyk/biokit/graphs/contributors" alt="Contributors">
            <img src="https://img.shields.io/github/contributors/jlsteenwyk/biokit">
        </a>
        <a href="https://bsky.app/profile/jlsteenwyk.bsky.social" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/Bluesky-0285FF?logo=bluesky&logoColor=fff">
        </a>
        <a href="https://x.com/jlsteenwyk" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/%40jlsteenwyk-000?logo=x&amp;logoColor=fff" alt="@jlsteenwyk on X">
        </a>
        <br />
        <a href="https://pepy.tech/badge/jlsteenwyk-biokit">
          <img src="https://static.pepy.tech/personalized-badge/jlsteenwyk-biokit?period=total&units=international_system&left_color=grey&right_color=blue&left_text=PyPi%20Downloads">
        </a>
        <a href="https://lbesson.mit-license.org/" alt="License">
            <img src="https://img.shields.io/badge/License-MIT-blue.svg">
        </a>
        <a href="https://github.com/JLSteenwyk/BioKIT/actions/workflows/ci.yml">
            <img src="https://img.shields.io/badge/Python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-blue" alt="Supported Python versions: 3.12, 3.13, 3.14, and 3.15">
        </a>
        <a href="https://academic.oup.com/genetics/advance-article/doi/10.1093/genetics/iyac079/6583183?login=true">
          <img src="https://zenodo.org/badge/DOI/10.1093/genetics/iyac079.svg">
        </a>
    </p>
</p>

[Installation](https://jlsteenwyk.com/BioKIT/getting_started/) · [Command reference](https://jlsteenwyk.com/BioKIT/usage/) · [Tutorials](https://jlsteenwyk.com/BioKIT/tutorials/) · [FAQ](https://jlsteenwyk.com/BioKIT/frequently_asked_questions/)

## Resources for agents

[Agent guide](https://github.com/JLSteenwyk/BioKIT/blob/main/AGENTS.md) · [Documentation index](https://github.com/JLSteenwyk/BioKIT/blob/main/docs/llms.txt) · [Software metadata](https://jlsteenwyk.com/BioKIT/software.jsonld)

## How to cite BioKIT

Steenwyk et al. (2022). [BioKIT: a versatile toolkit for processing and analyzing diverse types of sequence data](https://doi.org/10.1093/genetics/iyac079). *Genetics*.

[Download citation](https://jlsteenwyk.com/BioKIT/CITATION.cff) · [Compare related tools and papers](https://jlsteenwyk.com/BioKIT/other_software/)

## Installation

**If you are having trouble installing BioKIT, please contact the lead developer, Jacob L. Steenwyk, via [email](https://jlsteenwyk.com/contact.html) or [twitter](https://twitter.com/jlsteenwyk) to get help.**

To install using *pip*, we strongly recommend building a virtual environment to avoid software dependency issues. To do so, execute the following commands:
```shell
# create virtual environment
python -m venv .venv
# activate virtual environment
source .venv/bin/activate
# install biokit
pip install jlsteenwyk-biokit
```

**Note, the virtual environment must be activated to use biokit.**

After using biokit, you may wish to deactivate your virtual environment and can do so using the following command:
```shell
# deactivate virtual environment
deactivate
```

<br />

Similarly, to install from source, we strongly recommend using a virtual environment. To do so, use the following commands:
```shell
# download
git clone https://github.com/JLSteenwyk/BioKIT.git
cd BioKIT/
# create virtual environment
python -m venv .venv
# activate virtual environment
source .venv/bin/activate
# install
make install
```
To deactivate your virtual environment, use the following command:
```shell
# deactivate virtual environment
deactivate
```
**Note, the virtual environment must be activated to use biokit.**

<br />

To use BioKIT in a conda environment, create one with Python 3.12 or newer and install BioKIT with pip:
```shell
conda create -n biokit python=3.12
conda activate biokit
pip install jlsteenwyk-biokit
```

<br />

To test biokit installation, launch the help message

```shell
biokit -h
```

## Compare codon usage

[Choose a command by biological question](https://jlsteenwyk.com/BioKIT/codon-guide.html)
or [compare corresponding genes in 12 fruit fly species](https://jlsteenwyk.com/BioKIT/tutorials/fly-codons.html).
The fly tutorial includes the data and scripts to reproduce both figures
with the installed BioKIT package.

Install BioKIT 1.5.0 or later and run these examples from the repository
root. The manifest identifies each sample, its FASTA path and its genetic
code.

```shell
biokit codon_report --manifest docs/data/codon-samples.tsv
biokit codon_matrix --manifest docs/data/codon-samples.tsv --long
biokit codon_profile --manifest docs/data/codon-samples.tsv --groups docs/data/codon-groups.tsv
biokit ortholog_codon_usage --manifest docs/data/codon-samples.tsv --orthogroups docs/data/codon-orthogroups.tsv
```

Each comparison reports the observations supporting it. A missing
family has an undefined RSCU, while an unused codon in an observed
family has RSCU zero. See the [worked examples](https://jlsteenwyk.com/BioKIT/tutorials/codon-comparisons.html)
and [migration notes](https://jlsteenwyk.com/BioKIT/change_log/) for the reference,
coverage and output conventions.

## Development

See the [contributor guide](https://github.com/JLSteenwyk/BioKIT/blob/main/CONTRIBUTING.rst) for local quality checks and profiling commands.
