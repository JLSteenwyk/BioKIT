Compare codon usage across samples
==================================

Download :download:`codon-samples.tsv </data/codon-samples.tsv>`,
:download:`codon-a.fa </data/codon-a.fa>` and
:download:`codon-b.fa </data/codon-b.fa>` to the same directory.
These tiny counting examples each have two records. The labels A and B
identify files, and the same gene ID can appear in both.

New to comparison workflows? :doc:`Choose a command </codon-guide>`
or :doc:`apply these comparisons to 12 fly species <fly-codons>`.

Read the manifest
-----------------

.. code-block:: shell

   cat codon-samples.tsv

.. code-block:: text

   sample_id   fasta        genetic_code
   B           codon-b.fa   1
   A           codon-a.fa   1

This tab-separated file declares the standard genetic code for both
samples. Paths start in the manifest's directory. The command sorts
samples by ID, so switching the lines in this file leaves the matrix unchanged.

Compare like with like
----------------------

The full matrix has 64 RNA codon columns after the sample ID and code.
View just the first four codons.

.. code-block:: shell

   biokit codon_matrix --manifest codon-samples.tsv | cut -f1-6

.. code-block:: text

   sample_id  genetic_code  AAA     AAC  AAG     AAU
   A          1             1.3333  2.0  0.6667  0.0
   B          1             1.0     NA   1.0     NA

AAA and AAG both encode lysine. Sample A contains two AAA and one AAG.
Their equal-use expectation is 1.5 each, so AAA has relative synonymous
codon usage (RSCU) of 2 / 1.5, or 1.3333. Each sample gets its own
denominator. To compare counts instead, add ``--metric count``.

Distinguish zero from missing
-----------------------------

Inspect the asparagine family. The long table includes a denominator
for each codon.

.. code-block:: shell

   biokit codon_matrix --manifest codon-samples.tsv --long |
     awk 'NR == 1 || $3 == "AAC" || $3 == "AAU"'

.. code-block:: text

   sample_id  genetic_code  codon  amino_acid  count  family_total  rscu
   A          1             AAC    N           1      1             2.0
   A          1             AAU    N           0      1             0.0
   B          1             AAC    N           0      0             NA
   B          1             AAU    N           0      0             NA

Sample A contains AAC but no AAU. Its AAU value is zero. B has no
asparagine codons, so both ratios are undefined. Avoid replacing them
with zero when comparing samples. When combining historical
``biokit rscu`` results, join by codon because that command sorts by value.

Join genes to labels
--------------------

Download :download:`codon-groups.tsv </data/codon-groups.tsv>`.
This file labels the first and second genes in each sample. The rows
are deliberately out of order. The join uses both IDs.

.. code-block:: shell

   biokit codon_profile --manifest codon-samples.tsv --groups codon-groups.tsv |
     cut -f1,2,4,5,19,20,21

.. code-block:: text

   sample_id  gene_id  group   reference_id  mean_grscu  enc  flags
   A          g1       first   sample:A      1.1111      NA   insufficient_enc
   A          g2       second  sample:A      2.0         NA   insufficient_enc
   B          g1       first   sample:B      1.0         NA   insufficient_enc
   B          g2       second  sample:B      1.0         NA   insufficient_enc

Each gene's mean is the average of the sample's RSCU values at its
recognized codons. Gene g1 in A has mean (1.3333 + 1.3333 + 0.6667) / 3.
The short examples lack enough observations to estimate the effective
number of codons (ENC). The genes still appear in the output.

Compare against a common reference
----------------------------------

Use a separate reference to answer a different question. Here we
measure the usage in A relative to B. Both samples use the same code.

.. code-block:: shell

   biokit grscu codon-a.fa --reference codon-b.fa

.. code-block:: text

   gene_id  mean_rscu  median_rscu  stddev_rscu  recognized_codons  scored_codons  reference_id
   g1       1.0        1.0          0.0          3                  3              file:codon-b.fa
   g2       1.0        1.0          0.0          2                  1              file:codon-b.fa

B has no asparagine codons. Only one of the two triplets in g2 has a
defined reference value. Check coverage before comparing genes. Passing
``--reference codon-b.fa`` to ``codon_profile`` applies the same reference to
every sample. A group label never changes which pool supplies the scores.

Check support before comparing
-------------------------------

The two samples share lysine and phenylalanine. Asparagine is present
only in A. These commands compare synonymous fractions within each
shared family.

.. code-block:: shell

   biokit codon_usage_distance --manifest codon-samples.tsv |
     cut -f1,2,5-9,13

.. code-block:: text

   sample_a  sample_b  synonymous_a  synonymous_b  used_a  used_b  families_used  distance
   A         B         5             4             4       4       2              0.40743034

Each family has the same weight. Raising the minimum family count to
two removes phenylalanine. Only lysine supports the new comparison.

.. code-block:: shell

   biokit codon_usage_distance --manifest codon-samples.tsv --min-family 2 |
     cut -f1,2,7-9,13

.. code-block:: text

   sample_a  sample_b  used_a  used_b  families_used  distance
   A         B         3       2       1              0.14394735

Within each sample, only the first group contains lysine. The group
contrast therefore returns a missing effect for AAA.

.. code-block:: shell

   biokit codon_contrast --manifest codon-samples.tsv --groups codon-groups.tsv \
     --left first --right second | awk 'NR == 1 || $6 == "AAA"' | cut -f1,6,14,15,18,20

.. code-block:: text

   sample_id  codon  family_left  family_right  difference  status
   A          AAA    3            0             NA          insufficient_family
   B          AAA    2            0             NA          insufficient_family

Compare matching genes
-----------------------

Download :download:`codon-orthogroups.tsv </data/codon-orthogroups.tsv>`.
Use the orthogroup column to link the two records in each example pair.

.. code-block:: shell

   biokit ortholog_codon_usage --manifest codon-samples.tsv \
     --orthogroups codon-orthogroups.tsv | cut -f1,6-9,17,21,22

.. code-block:: text

   orthogroup  gene_a  gene_b  copies_a  copies_b  families_used  distance    status
   OG1         g1      g1      1         1         1              0.14394735  ok
   OG2         g2      g2      1         1         1              0.55792305  ok

Only one family supports each distance. With so few triplets a single
observation has a large effect. Keep the coverage columns when filtering
or plotting these results.

Check input quality
-------------------

The counting examples are short fragments. Both files have two in-frame
records. Neither contains a complete CDS under the standard code.

.. code-block:: shell

   biokit codon_report --manifest codon-samples.tsv | cut -f1,5,8,13,17,21

.. code-block:: text

   sample_id  records  in_frame  complete_cds  sense_codons  gc3s
   A          2        2         0             5             0.4
   B          2        2         0             4             0.5

Use ``--per-gene`` to see which checks failed. To inspect amino acid
composition, select phenylalanine, lysine and asparagine counts.

.. code-block:: shell

   biokit codon_matrix --manifest codon-samples.tsv --metric aa-count | cut -f1,7,11,14

.. code-block:: text

   sample_id  aa_F  aa_K  aa_N
   A          1     3     1
   B          2     2     0

Measure synonymous diversity
-----------------------------

Lysine has two possible codons. Sample B uses both equally, giving one
bit of entropy. The two-to-one split in A gives slightly less.

.. code-block:: shell

   biokit codon_entropy --manifest codon-samples.tsv |
     awk 'NR == 1 || $3 == "K"' | cut -f1,3-6,8

.. code-block:: text

   sample_id  amino_acid  family_size  family_total  observed_codons  entropy_bits
   A          K           2            3             2                0.91829583
   B          K           2            2             2                1.0

Check ``family_total`` before comparing diversity. A family with a single
observation always has zero observed entropy, even if usage in a larger
sample would be diverse.

Separate two sources of variation
----------------------------------

The two files differ in amino acid composition and in codon fractions
within amino acids. Use correspondence analysis of their counts to
separate these components. Print the first sample's axis summary.

.. code-block:: shell

   biokit codon_correspondence --manifest codon-samples.tsv |
     awk 'NR == 1 {print $1, $2, $5, $6} NR == 2 {printf "%s %d %.2f %.2f\n", $1, $2, $5, $6}'

.. code-block:: text

   analysis  axis  total_inertia  ordinary_inertia
   within    1     0.09           0.25

Only one axis is possible for two samples. Of the ordinary inertia
of 0.25, the within-amino-acid component is 0.09. Asparagine contributes
no within-family variation here because only one asparagine codon
occurs across the two files. The ``kind`` field distinguishes the sample
and codon coordinates in the full output.

Require evidence for adjusted ENC
-----------------------------------

Download :download:`codon-backgrounds.tsv </data/codon-backgrounds.tsv>`.
The two illustrative background rows specify positive A, C, G and T
counts for each sample. Real analyses need a biologically justified
background for each sample.

.. code-block:: shell

   biokit enc_prime --manifest codon-samples.tsv --backgrounds codon-backgrounds.tsv \
     --pooled | cut -f1,9-11,14,15

.. code-block:: text

   sample_id  sense_codons  used_codons  families_used  enc_prime  status
   A          5             0            0              NA         no_supported_family
   B          4             0            0              NA         no_supported_family

Neither pool contains an amino acid observed at least six times.
The command still reports both samples. Increasing the number of
observations can change an estimate as well as its availability.
