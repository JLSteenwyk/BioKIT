Assess a genome assembly
========================

How many contigs contain half of an assembly, and how long are they?
Download the :download:`E. coli ATCC 11775 assembly </data/GCA_000734955.1_ASM73495v1_genomic.fna>`
to follow along. Each FASTA record represents one contig from
`NCBI assembly GCA_000734955.1 <https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000734955.1/>`_.

Read the assembly summary
-------------------------

.. code-block:: shell

   assembly=GCA_000734955.1_ASM73495v1_genomic.fna
   biokit genome_assembly_metrics "$assembly"

The first ten rows describe the size, contiguity, and composition of the assembly.

.. code-block:: text
   :class: output-excerpt

   4980585  Assembly size
   14       L50
   40       L90
   124187   N50
   33720    N90
   0.5062   GC content
   135      Number of scaffolds
   93       Number of large scaffolds
   4968723  Sum length of large scaffolds
   382114   Longest scaffold

The assembly spans 4,980,585 bases across 135 records. Sort the contigs
from longest to shortest. The first 14 together reach at least half the
assembly (L50), and the 14th is 124,187 bases long (N50). The count of
93 large scaffolds uses BioKIT's default threshold of **more than 500 bases**.
N50 and L50 use all records.

Extract a single metric
-----------------------

.. code-block:: shell

   biokit n50 "$assembly"

.. code-block:: text

   124187

For a report that a script can read by field name, save the summary as JSON.

.. code-block:: shell

   biokit genome_assembly_metrics "$assembly" -f json > assembly.json
   python - <<'PY'
   import json
   with open("assembly.json") as report:
       print(json.load(report)["number_of_scaffolds"])
   PY

.. code-block:: text

   135
