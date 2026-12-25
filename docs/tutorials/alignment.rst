Summarize an alignment
======================

Download the :download:`single-gene alignment </data/Steenwyk_etal_mBio_2019_EOG091N44MS.aln.fa>`
from `Steenwyk et al. (2019) <https://doi.org/10.1128/mBio.00925-19>`_.
The input is aligned FASTA, so every record has the same number of columns,
including gaps.

Some steps use PhyKIT, which replaces several BioKIT commands
(:ref:`see the list <moved-to-phykit>`). Install it with
``pip install "phykit>=2.14.0"``.

Count taxa and sites
--------------------

.. code-block:: shell

   aln=Steenwyk_etal_mBio_2019_EOG091N44MS.aln.fa
   biokit alignment_summary "$aln"

The first part of the report gives the alignment dimensions and site counts.

.. code-block:: text
   :class: output-excerpt

   General Characteristics
   =======================
   90   Number of taxa
   624  Alignment length
   517  Parsimony informative sites
   555  Variable sites
   69   Constant sites

The 517 parsimony-informative columns each have at least two distinct
characters that each occur in two or more sequences. Missing calls are ignored individually when classifying each column.

Interpret singleton changes
---------------------------

Since BioKIT 1.4.1, a column such as ``A A A G`` counts as variable. It has
two observed bases, even though G appears only once. A column with a
single distinct observed character counts as constant. Columns containing
only missing calls contribute to neither count. The single-metric
commands follow these same rules.

.. code-block:: shell

   biokit constant_sites "$aln"

.. code-block:: text

   69

Of the 555 variable columns, 517 are parsimony-informative and 38 vary
only through singleton changes. **BioKIT 1.4.0** classified those 38 as
constant and reported 517 variable and 107 constant sites. Record the
BioKIT version when comparing analyses.

Inspect individual classifications
----------------------------------

Save the per-column labels to a table and inspect the first three rows.
The first column is a zero-based site index.

.. code-block:: shell

   phykit variable_sites "$aln" -v > site-classes.tsv
   head -n 3 site-classes.tsv

.. code-block:: text

   0  variable_site
   1  variable_site
   2  variable_site

Count all variable columns independently
----------------------------------------

To reproduce the totals, count distinct bases in each column.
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
       observed = set(alignment[:, i].upper()) - {"-", "?", "*", "X", "N"}
       if len(observed) > 1:
           variable += 1
       elif len(observed) == 1:
           invariant += 1
   print(f"{variable} variable, {invariant} invariant")
   PY

.. code-block:: text

   555 variable, 69 invariant

Compare missing DNA bases with observed variation
-------------------------------------------------

The four records below share their first two bases. The third column is
``A A N N``. In DNA, the two Ns are unknown, so the only observed base
there is A. If one of the Ns were G, that column would count as variable.

.. code-block:: shell

   printf '>one\nGCA\n>two\nGCA\n>three\nGCN\n>four\nGCN\n' > missing.fa
   phykit variable_sites missing.fa
   phykit parsimony_informative_sites missing.fa
   phykit gc_content missing.fa

.. code-block:: text

   0  3  0.0
   0  3  0.0
   0.8

The two site-count commands print the number of sites, the alignment length and
the percentage of sites.

The file has eight G or C bases among ten called bases. For a protein
alignment with these same letters, pass ``--sequence-type protein`` to the
site-count commands. The two Ns then represent asparagine and the third
column is both variable and parsimony-informative.
