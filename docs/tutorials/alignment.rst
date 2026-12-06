Summarize an alignment
======================

Download the :download:`single-gene alignment </data/Steenwyk_etal_mBio_2019_EOG091N44MS.aln.fa>`
from `Steenwyk et al. (2019) <https://doi.org/10.1128/mBio.00925-19>`_.
The input is aligned FASTA, so every record has the same number of columns,
including gaps.

Count taxa and sites
--------------------

.. code-block:: shell

   aln=Steenwyk_etal_mBio_2019_EOG091N44MS.aln.fa
   biokit alignment_summary "$aln"

The first part of the report gives the alignment dimensions and site counts.

.. code-block:: text

   General Characteristics
   =======================
   90   Number of taxa
   624  Alignment length
   517  Parsimony informative sites
   517  Variable sites
   107  Constant sites

The 517 parsimony-informative columns each have at least two distinct
characters that each occur in two or more sequences. BioKIT ignores
``-`` and ``?`` when classifying these columns.

Interpret singleton changes
---------------------------

In **BioKIT 1.4.0**, the variable-site counter uses the same repeated-character
rule as the parsimony-informative counter. A column such as ``A A A G`` is
biologically variable, but BioKIT labels it constant because A is the only
character observed at least twice. If no character occurs twice, BioKIT
leaves the column out of both totals. The single-metric command uses the
same rule.

.. code-block:: shell

   biokit constant_sites "$aln"

.. code-block:: text

   107

Of those 107 columns, 69 are invariant and 38 contain singleton variation.
Counting every column with two or more distinct observed bases gives 555
variable columns in this alignment. Use these distinctions when comparing
site counts across programs.

Inspect individual classifications
----------------------------------

Save the per-column labels to a table and inspect the first three rows.
The first column is a zero-based site index.

.. code-block:: shell

   biokit variable_sites "$aln" -v > site-classes.tsv
   head -n 3 site-classes.tsv

.. code-block:: text

   0  constant_site
   1  constant_site
   2  constant_site

Count all variable columns independently
----------------------------------------

To include singleton changes, count distinct bases in each column.
This alignment contains A, C, G, T and gaps. The following Biopython
example ignores gaps and missing calls. A column with no observed base
contributes to neither count.

.. code-block:: shell

   python - "$aln" <<'PY'
   import sys
   from Bio import AlignIO

   alignment = AlignIO.read(sys.argv[1], "fasta")
   variable = invariant = 0
   for i in range(alignment.get_alignment_length()):
       observed = set(alignment[:, i].upper()) - {"-", "?"}
       if len(observed) > 1:
           variable += 1
       elif len(observed) == 1:
           invariant += 1
   print(f"{variable} variable, {invariant} invariant")
   PY

.. code-block:: text

   555 variable, 69 invariant
