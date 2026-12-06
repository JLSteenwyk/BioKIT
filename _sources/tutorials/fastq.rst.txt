Check and trim single-end FASTQ reads
=====================================

Download the :download:`three example reads </data/example-reads.fastq>`.
Each read has a sequence and a Phred+33 quality string of the same length.
Here ``I`` means Q40 and ``!`` means Q0. One read has high quality
throughout, one has a low-quality base near its end, and one has an early
low-quality base.

Measure the input
-----------------

.. code-block:: shell

   biokit fastq_read_lengths example-reads.fastq -v

.. code-block:: text

   8
   10
   6

These are the lengths in input order. Omitting ``-v`` reports the mean
and sample standard deviation when there are at least two reads.

Trim at the first low-quality base
----------------------------------

.. code-block:: shell

   biokit trim_se_fastq example-reads.fastq -m 20 -l 4 -o retained.fq

.. code-block:: text

   Reads processed: 3
   Reads kept: 2
   Reads removed: 1

BioKIT copies the first read intact. For the second read, the first base
below Q20 is at position seven, so its six-base prefix passes the length
threshold. The third read has only two bases before the first low-quality
base and is discarded. The ``-l`` threshold applies to trimmed prefixes.
In 1.4.0 a read whose bases all pass the quality threshold is kept intact.

Verify the retained reads by name
---------------------------------

.. code-block:: shell

   biokit fastq_to_fasta retained.fq -o retained.fa
   biokit sequence_length retained.fa

.. code-block:: text

   intact   8
   trimmed  6

Use ``retained.fq`` for work that needs quality scores. The FASTA copy
contains the retained sequences and their identifiers.
