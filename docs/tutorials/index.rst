.. _tutorials:

Tutorials
=========

Choose a workflow by the file you have or the question you want to answer.
Each page includes the input data, commands, and expected results for
the version of BioKIT documented here. Run each tutorial from top to bottom in a Bash-compatible
shell, starting in the directory containing its downloaded file.
If this is your first session, start with
:doc:`installation </getting_started/index>`.

Reads, assemblies, and alignments
---------------------------------

- :doc:`Check and trim single-end FASTQ reads <fastq>`. Follow three reads
  through quality trimming and check which sequences reach the output.
- .. _summarize-genome-assembly-metrics:

  :doc:`Assess a genome assembly <assembly>`. Read N50 and L50 together
  and see how much of a bacterial assembly lies in long contigs.
- .. _summarize-multiple-sequence-alignment-properties:

  :doc:`Summarize an alignment <alignment>`. Count aligned sites and learn
  how the current release classifies columns with rare variants.
- :doc:`Compare nucleotide skew between strands <skew>`. Distinguish GC
  content from strand asymmetry and read missing values in JSON output.

Coding sequences
----------------

:doc:`Choose a codon command </codon-guide>` by the question you want to answer.

- .. _calculate-relative-synonymous-codon-usage-bias:

  :doc:`Measure synonymous codon usage <codon-usage>`. Compare the use
  of two codons for the same amino acid in budding yeast.
- :doc:`Compare codon usage across samples <codon-comparisons>`. Read a
  manifest and distinguish an absent family from a zero count.
- :doc:`Compare corresponding genes across 12 fruit flies <fly-codons>`.
  See how pooling counts changes the distance between species.
- .. _estimating-codon-optimization:

  :ref:`Summarize codon usage per gene <tutorial-gene-wise-rscu>`.
  Interpret each gene's score against the same set of coding sequences.
- .. _examine-what-shapes-codon-usage-bias:

  :doc:`Explore codon bias with ENC and PR2 <codon-bias>`. Use a codon
  table and two plots to examine how codon usage varies among genes.

.. toctree::
   :hidden:
   :maxdepth: 1

   fastq
   assembly
   alignment
   skew
   codon-usage
   codon-bias
   codon-comparisons
   fly-codons
