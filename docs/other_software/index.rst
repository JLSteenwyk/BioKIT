.. _other_software:

BioKIT and PhyKIT compared
==========================

BioKIT covers molecular sequence data, including reads, alignments, and genome
assemblies. PhyKIT also reports alignment statistics, but its scope extends to
evolutionary trees and comparative traits.

.. _moved-to-phykit:

Which commands are moving to PhyKIT?
------------------------------------

Seven BioKIT commands do the same work as PhyKIT commands of the same name.
They still work and give the same results, but print a notice to standard error.
BioKIT 2.0 will remove them, including their aliases and ``bk_`` executables.
Install PhyKIT 2.14.0 or newer and replace ``biokit`` with ``phykit``.

.. code-block:: shell

   pip install "phykit>=2.14.0"

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Command
     - What to change
   * - ``alignment_length``
     - Nothing else.
   * - ``alignment_recoding``
     - Nothing else.
   * - ``faidx``
     - Nothing else.
   * - ``gc_content``
     - Use ``--json`` instead of ``--format json``. With ``--verbose``, a record
       with no called bases gives ``0.0`` instead of ``NA``. Protein sequences
       give an error.
   * - ``parsimony_informative_sites``
     - The summary has three columns: the count, the alignment length and the
       percentage. Use ``--json`` instead of ``--format json``. The short alias is
       ``pis``.
   * - ``rename_fasta_entries``
     - Nothing else.
   * - ``variable_sites``
     - The summary has three columns: the count, the alignment length and the
       percentage. Use ``--json`` instead of ``--format json``. The short alias is
       ``vs``.

PhyKIT has no YAML output. The two site commands also detect DNA differently.
PhyKIT needs at least three bases for every ambiguity code, so pass
``--sequence-type`` if an alignment has many ambiguity codes.

Which BioKIT does the Genetics paper describe?
----------------------------------------------

The 2022 Genetics paper describes the JLSteenwyk/BioKIT project. Its Python
distribution is named ``jlsteenwyk-biokit``. The shorter name ``biokit`` appears
in the command line and in Python imports.

Which paper should I cite?
--------------------------

Cite the paper for each tool you used and report its software version.
The links below lead to the project documentation and original articles.

.. _related-biokit:

:doc:`BioKIT </index>`
   Molecular sequences, reads, and genome assemblies.
   `Steenwyk et al. (2022), Genetics <https://doi.org/10.1093/genetics/iyac079>`__

.. _related-phykit:

`PhyKIT <https://jlsteenwyk.com/PhyKIT/>`__
   Alignment statistics, phylogenetic trees, and trait evolution.
   `Steenwyk et al. (2021), Bioinformatics <https://doi.org/10.1093/bioinformatics/btab096>`__

.. _related-clipkit:

`ClipKIT <https://jlsteenwyk.com/ClipKIT/>`__
   Multiple sequence alignment trimming.
   `Steenwyk et al. (2020), PLOS Biology <https://doi.org/10.1371/journal.pbio.3001007>`__

.. _related-orthofisher:

`orthofisher <https://jlsteenwyk.com/orthofisher/>`__
   Gene identification and family copy number across proteomes.
   `Steenwyk and Rokas (2021), G3 Genes|Genomes|Genetics <https://doi.org/10.1093/g3journal/jkab250>`__

.. _related-orthosnap:

`OrthoSNAP <https://jlsteenwyk.com/orthosnap/>`__
   Single-copy subgroups within gene family trees.
   `Steenwyk et al. (2022), PLOS Biology <https://doi.org/10.1371/journal.pbio.3001827>`__

Browse the `full software directory <https://jlsteenwyk.com/software.html>`__.
