Measure synonymous codon usage
==============================

Do the six codons for arginine occur equally often in budding yeast?
Download the :download:`S. cerevisiae R64 coding sequences </data/GCA_000146045.2_R64_cds_from_genomic.fna>`.
These coding sequences come from the yeast reference assembly
`GCA_000146045.2 <https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000146045.2/>`_.
The file contains 6,003 coding sequences from the 16 nuclear
chromosomes. Use BioKIT's default standard genetic code for these
records. When analyzing another collection, check its translation
table and supply records in their reading frame.

Compare codons for the same amino acid
--------------------------------------

.. code-block:: shell

   cds=GCA_000146045.2_R64_cds_from_genomic.fna
   biokit rscu "$cds" > rscu.tsv
   head -n 3 rscu.tsv
   tail -n 1 rscu.tsv

.. code-block:: text

   AGA  2.8425
   GGU  1.8179
   UUG  1.6747
   CGG  0.2491

Relative synonymous codon usage (RSCU) divides a codon's observed count
by its expected count if all synonymous codons for that amino acid were
used equally. The baseline is 1. AGA appears about 2.84 times as often
as expected for an arginine codon, while CGG appears about one-quarter
as often. BioKIT prints codons using the RNA alphabet.

.. _tutorial-gene-wise-rscu:

Summarize usage per gene
------------------------

The pooled table supplies one value per codon. To ask whether an
individual gene tends to use codons that are common in this collection,
run gene-wise RSCU on the same input.

.. code-block:: shell

   biokit gw_rscu "$cds" > gene-rscu.tsv
   head -n 2 gene-rscu.tsv

.. code-block:: text

   lcl|BK006935.2_cds_DAA06918.1_1  1.1972  1.0     0.4678
   lcl|BK006935.2_cds_DAA06919.1_2  1.0037  0.9515  0.3458

After the FASTA ID come the mean, median, and sample standard deviation.
BioKIT looks up each codon occurrence in the pooled RSCU table and
summarizes those values within the gene. The first gene (PAU8) has a
higher mean than the second (YAL067W-A), so its codons have higher
pooled RSCU on average. Changing
the input collection can change both genes' scores. Expression levels
require independent measurements.

Continue with :doc:`codon-bias` to compare gene-level codon diversity and
third-position base composition.
