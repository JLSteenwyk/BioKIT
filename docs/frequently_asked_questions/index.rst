.. _faq:

Frequently asked questions
==========================

How do I troubleshoot installation?
-----------------------------------

Activate the environment where you installed BioKIT, then run these commands
in the same terminal.

.. code-block:: shell

   python --version
   python -m pip show jlsteenwyk-biokit
   biokit version

BioKIT |release| requires Python 3.12 or newer. If pip cannot find the package
or the shell cannot find the command, follow :doc:`the installation guide
</getting_started/index>` to install it in an active environment.

Which file do I need for a tutorial?
------------------------------------

- Use :doc:`FASTQ </tutorials/fastq>` for read trimming. It includes a quality score for each base.
- Use a :doc:`genome assembly in FASTA </tutorials/assembly>` for N50 and L50. Each record represents one contig or scaffold.
- Use an :doc:`aligned FASTA </tutorials/alignment>` for site counts. All records must span the same alignment columns.
- Use :doc:`coding sequences in FASTA </tutorials/codon-usage>` for codon usage. Each record must start in the correct reading frame.
- Use :doc:`DNA sequences in FASTA </tutorials/skew>` for nucleotide skew. Each record gets its own result.

How do I compare codon usage across files?
-------------------------------------------

The :doc:`comparative tutorial </tutorials/codon-comparisons>` starts
with a manifest pairing sample IDs with CDS FASTA paths and genetic
codes. Check ``codon_report`` before comparing the ``codon_matrix``
columns. For per-gene estimates use ``codon_profile``. A group label
defines a set of genes within a sample. It does not define a new
reference or an independent biological replicate.

:doc:`Choose a codon command </codon-guide>` by question, or
:doc:`compare matched genes across 12 fly species </tutorials/fly-codons>`
with a downloadable dataset.

How do I save results for another program?
------------------------------------------

Commands that list ``--format`` in their help can write structured output.
For example, the :doc:`assembly tutorial </tutorials/assembly>` saves JSON
with shell redirection and reads a metric by name. File-producing commands
have their own output options. Run ``biokit <command> --help`` to check how a
specific command writes its results.

.. _how-do-i-request-a-feature:

How do I report a problem or request a feature?
-----------------------------------------------

For a problem, include the BioKIT version, the command you ran, a small
input that reproduces it, and the expected and observed results. For a
feature request, describe the input you have and output you need.
Open a `GitHub issue <https://github.com/JLSteenwyk/BioKIT/issues>`_ or
contact the lead developer by `email <https://jlsteenwyk.com/contact.html>`_.
