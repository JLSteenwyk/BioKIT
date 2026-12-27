.. _biokit:

.. rst-class:: docs-home

Analyze sequences and genome assemblies
=======================================

.. container:: docs-intro

   Use BioKIT to summarize alignments, measure codon usage, trim FASTQ reads,
   and assess genome assemblies from the command line.

   .. container:: docs-home-actions

      :doc:`Browse commands <usage/index>`
      :doc:`Choose a codon command <codon-guide>`

.. container:: docs-fly-feature

   :doc:`Compare codon usage across 12 fly species <tutorials/fly-codons>`

   Use 96 groups of corresponding genes to see how pooling changes
   the distance between species.

.. _biokit-quick-start:

Quick Start
-----------

Download the :download:`example genome assembly <data/GCA_000734955.1_ASM73495v1_genomic.fna>`.
From the directory containing the file, install BioKIT with Python 3.12 or
newer and calculate the assembly's N50.

.. container:: docs-first-command

   .. code-block:: shell

      python -m pip install jlsteenwyk-biokit
      biokit n50 GCA_000734955.1_ASM73495v1_genomic.fna

BioKIT prints ``124187``. At least half of the assembly is in sequences
124,187 bases or longer. Continue with :doc:`the assembly tutorial <tutorials/assembly>`
to find how many contigs make up that half and save the results as JSON.
See :doc:`the installation guide <getting_started/index>` for other ways to install BioKIT.

Explore the docs
----------------

.. container:: docs-paths

   :doc:`Find a command <usage/index>`
      Look up inputs, options, and aliases for each BioKIT command.

   :doc:`Follow a tutorial <tutorials/index>`
      Trim reads, assess an assembly or alignment, compare strand skew, or measure codon usage with downloadable examples.

   :doc:`Get help <frequently_asked_questions/index>`
      Check an installation, choose an input format, or report a problem.

Citation
--------

If you use BioKIT, cite Steenwyk et al. (2022), *BioKIT: a versatile toolkit
for processing and analyzing diverse types of sequence data*, Genetics,
`doi:10.1093/genetics/iyac079 <https://doi.org/10.1093/genetics/iyac079>`_.

The documentation covers BioKIT |release|. Report the version you used.
`Download citation metadata (CFF) <https://jlsteenwyk.com/BioKIT/CITATION.cff>`__
or :doc:`compare related tools and their papers <other_software/index>`.

.. toctree::
   :caption: Get started
   :hidden:

   getting_started/index
   tutorials/index

.. toctree::
   :caption: Use BioKIT
   :hidden:

   usage/index
   codon-guide
   frequently_asked_questions/index

.. toctree::
   :caption: Project
   :hidden:

   about/index
   Release notes <change_log/index>
   Compare tools <other_software/index>
