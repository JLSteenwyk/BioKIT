Explore codon bias with ENC and PR2
===================================

Use the :download:`S. cerevisiae R64 coding sequences </data/GCA_000146045.2_R64_cds_from_genomic.fna>`
to examine how often a codon occurs, how
evenly a gene uses synonymous codons, and which bases occur at four-fold
degenerate third positions. All three commands below use the standard
genetic code.

Read the codon counts
---------------------

.. code-block:: shell

   cds=GCA_000146045.2_R64_cds_from_genomic.fna
   biokit codon_usage "$cds" > codons.tsv
   awk 'NR == 1 || $1 == "AGA" || $1 == "CGG"' codons.tsv

.. code-block:: text

   codon  amino_acid  count  per_thousand  fraction  rscu
   AGA    R           61651  21.0185       0.4738    2.8425
   CGG    R           5403   1.842         0.0415    0.2491

AGA accounts for 21.0185 per thousand codons in the collection and
47.38% of the arginine codons. These columns use different denominators.
Use ``--per-gene`` for a separate codon table for each gene.

Compare each gene with the expected ENC curve
---------------------------------------------

The effective number of codons (ENC) measures how evenly a gene uses
synonymous codons. Under the standard code its range is 20 to 61. Lower
values indicate stronger bias. The ``-r`` option compares the observed
ENC with Wright's expectation based on synonymous third-position GC
content (GC3s). The ``-p`` option plots the genes against the expected curve
from `Wright (1990) <https://pubmed.ncbi.nlm.nih.gov/2110097/>`_.

.. code-block:: shell

   biokit enc "$cds" -r -p -o enc_plot.png > enc.tsv
   head -n 2 enc.tsv

.. code-block:: text

   lcl|BK006935.2_cds_DAA06918.1_1  27.8242  0.5043  60.5     0.5401
   lcl|BK006935.2_cds_DAA06919.1_2  59.5904  0.4324  59.3923  -0.0033

The columns are gene ID, observed ENC, GC3s, expected ENC, and
(expected − observed) / expected. The first gene's observed ENC is
about 54% below its expectation. The second lies close to the curve.
A departure identifies a gene to investigate. Several processes can
contribute to codon bias.

.. figure:: /_static/img/tutorial_enc_plot.png
   :alt: Gene-level ENC against GC3s in yeast, with Wright's expected curve.
   :width: 70%

   Most genes fall near or below the curve. BioKIT reports ``None`` when
   the sequence lacks the observations needed to estimate ENC. In this
   dataset 5,972 of 6,003 genes yield an estimate.

Compare A with T and G with C
-----------------------------

At a four-fold degenerate site any of the four third bases encodes the
same amino acid. A parity rule 2 (PR2) plot compares A/(A+T) and
G/(G+C) at those positions. Equal use within either pair gives 0.5.
The interpretation of these ratios follows
`Sueoka (1995) <https://pubmed.ncbi.nlm.nih.gov/7723058/>`_.

.. code-block:: shell

   biokit pr2 "$cds" -p -o pr2_plot.png

.. code-block:: text

   0.4435  mean_AT_bias
   0.4262  mean_GC_bias
   6003    n

.. figure:: /_static/img/tutorial_pr2_plot.png
   :alt: Per-gene third-position A and G fractions in yeast, with reference lines at 0.5.
   :width: 70%

   Both mean fractions fall below 0.5. Across the 6,003 genes with both
   ratios defined, the average gene favors T over A and C over G at these
   positions. Run with ``--verbose`` to see each gene's ratios and site count.

For a signed measure of asymmetry over a whole DNA sequence, see :doc:`skew`.
