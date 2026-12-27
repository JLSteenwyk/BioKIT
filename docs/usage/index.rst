.. _usage:

Command reference
=================

Choose a category to find commands for your input. Each entry lists the
command names, standalone executables, arguments, and options. In the
usage lines, angle brackets denote values you supply and square brackets
enclose optional arguments. For commands you can run on example files,
see the :doc:`tutorials </tutorials/index>`.
For coding sequences, :doc:`choose a command by question </codon-guide>`.

.. contents::
   :local:
   :depth: 1
   :backlinks: none

General usage
-------------

Calling functions
#################

.. code-block:: text

   biokit <command> [optional command arguments]

Add ``-h`` or ``--help`` after a command to see its arguments and options.
For example, either form displays help for ``alignment_summary``.

.. code-block:: shell

   biokit alignment_summary -h
   # or
   biokit alignment_summary --help

Function aliases
################

Many commands also have shorter names. For example, ``aln_summary`` is an
alias for ``alignment_summary``.

.. code-block:: shell

   biokit aln_summary -h

Command line interfaces
#######################

BioKIT also installs standalone commands with the ``bk_`` prefix. Both of
these commands display the same alignment summary help.

.. code-block:: shell

   bk_alignment_summary -h
   # or
   bk_aln_summary -h

Each command entry lists its aliases and standalone commands.

Alignment-based functions
-------------------------

Alignment length
################
Function names: alignment_length; aln_len |br|
Command line interface: bk_alignment_length; bk_aln_len

.. deprecated:: 1.5.0
   This command will be removed in BioKIT 2.0. Use ``phykit alignment_length``.
   See :ref:`how to switch <moved-to-phykit>`.

Calculate the length of an alignment.

.. code-block:: text

	biokit alignment_length <fasta>

Options: |br|
*<alignment>*: first argument after function name should be an alignment file

Alignment recoding
##################
Function names: alignment_recoding; aln_recoding; recode |br|
Command line interface: bk_alignment_recoding; bk_aln_recoding; bk_recode

.. deprecated:: 1.5.0
   This command will be removed in BioKIT 2.0. Use ``phykit alignment_recoding``.
   See :ref:`how to switch <moved-to-phykit>`.

Recode alignments using reduced character states.

Alignments can be recoded using established or
custom recoding schemes. Recoding schemes are
specified using the -c/--code argument. Custom
recoding schemes can be used and should be formatted
as a two column file wherein the first column is the
recoded character and the second column is the character
in the alignment.

.. code-block:: text

	biokit alignment_recoding <fasta> --code <code>

Codes for which recoding scheme to use: |br|
**RY-nucleotide** |br|
R = purines (i.e., A and G) |br|
Y = pyrimidines (i.e., T and C) |br|

**SandR-6** |br|
0 = A, P, S, and T |br|
1 = D, E, N, and G |br|
2 = Q, K, and R |br|
3 = M, I, V, and L |br|
4 = W and C |br|
5 = F, Y, and H |br|

**KGB-6** |br|
0 = A, G, P, and S |br|
1 = D, E, N, Q, H, K, R, and T |br|
2 = M, I, and L |br|
3 = W |br|
4 = F and Y |br|
5 = C and V |br|

**Dayhoff-6** |br|
0 = A, G, P, S, and T |br|
1 = D, E, N, and Q |br|
2 = H, K, and R |br|
3 = I, L, M, and V |br|
4 = F, W, and Y |br|
5 = C |br|

**Dayhoff-9** |br|
0 = D, E, H, N, and Q |br|
1 = I, L, M, and V |br|
2 = F and Y |br|
3 = A, S, and T |br|
4 = K and R |br|
5 = G |br|
6 = P |br|
7 = C |br|
8 = W |br|

**Dayhoff-12** |br|
0 = D, E, and Q |br|
1 = M, L, I, and V |br|
2 = F and Y |br|
3 = K, H, and R |br|
4 = G |br|
5 = A |br|
6 = P |br|
7 = S |br|
8 = T |br|
9 = N |br|
A = W |br|
B = C |br|

**Dayhoff-15** |br|
0 = D, E, and Q |br|
1 = M and L |br|
2 = I and V |br|
3 = F and Y |br|
4 = G |br|
5 = A |br|
6 = P |br|
7 = S |br|
8 = T |br|
9 = N |br|
A = K |br|
B = H |br|
C = R |br|
D = W |br|
E = C |br|

**Dayhoff-18** |br|
0 = F and Y |br|
1 = M and L |br|
2 = I |br|
3 = V |br|
4 = G |br|
5 = A |br|
6 = P |br|
7 = S |br|
8 = T |br|
9 = D |br|
A = E |br|
B = Q |br|
C = N |br|
D = K |br|
E = H |br|
F = R |br|
G = W |br|
H = C |br|

Options: |br|
*<alignment>*: first argument after function name should be an alignment file |br|
*-c/\-\-code*: argument to specify the recoding scheme to use

Alignment summary
#################
Function names: alignment_summary; aln_summary |br|
Command line interface: bk_alignment_summary; bk_aln_summary

Report alignment length, record count, site classifications, and character
counts. Raw character counts include missing symbols. Variable sites include
both parsimony-informative columns and columns with singleton variation.
See :doc:`the alignment example </tutorials/alignment>`.

.. _alignment-sequence-type:

The four site-count commands ignore ``-``, ``?``, ``*`` and ``X`` in each
column, case-insensitively. They also ignore nucleotide ``N`` and retain
protein ``N`` as asparagine. Other symbols, including partial ambiguity
codes such as ``R``, are compared literally. A column with no observations
still contributes to alignment length.

By default, BioKIT treats an alignment as nucleotide if every record uses
only IUPAC nucleotide letters (including U) and the ignored symbols above.
Any other letter implies protein. If you know the molecule type, set
``--sequence-type dna`` (also for RNA) or ``--sequence-type protein``.
This matters for short protein alignments composed entirely of letters
that also occur in nucleotide sequences.

.. code-block:: text

	biokit alignment_summary <fasta> [--sequence-type <auto|dna|protein>] [--format <tsv|json|yaml>]

Options: |br|
*<alignment>*: first argument after function name should be an alignment file |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Consensus sequence
##################
Function names: consensus_sequence; con_seq |br|
Command line interface: bk_consensus_sequence; bk_con_seq

Generate a consensus sequence from a multiple sequence alignment in FASTA format.

.. code-block:: text

	biokit consensus_sequence <fasta> [--threshold <threshold>] [--ambiguous_character <character>]

Options: |br|
*<fasta>*: aligned FASTA input |br|
``--threshold`` sets the minimum fraction of non-gap residues supporting the consensus (default 0.7). |br|
``--ambiguous_character`` sets the symbol for ties or insufficient support (default ``N``).

Constant sites
##############
Function names: constant_sites; con_sites |br|
Command line interface: bk_constant_sites; bk_con_sites

Count columns with exactly one distinct observed character. A single
observation is sufficient. A column made entirely of missing calls
contributes to neither the constant nor the variable total.
See :ref:`how missing characters are handled <alignment-sequence-type>`.

.. code-block:: text

	biokit constant_sites <fasta> [--sequence-type <auto|dna|protein>] [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<alignment>*: first argument after function name should be an alignment file |br|
*-v/\-\-verbose*: optional argument to print site-by-site categorization |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Parsimony informative sites
###########################
Function names: parsimony_informative_sites; pi_sites; pis |br|
Command line interface: bk_parsimony_informative_sites; bk_pi_sites; bk_pis

.. deprecated:: 1.5.0
   This command will be removed in BioKIT 2.0. Use ``phykit parsimony_informative_sites``.
   See :ref:`how to switch <moved-to-phykit>`.

Calculate the number of parsimony informative
sites in an alignment. A column is parsimony-informative if it contains
at least two different observed characters that each occur twice or more.
See :ref:`how missing characters are handled <alignment-sequence-type>`.

.. code-block:: text

	biokit parsimony_informative_sites <fasta> [--sequence-type <auto|dna|protein>] [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<alignment>*: first argument after function name should be an alignment file |br|
*-v/\-\-verbose*: optional argument to print site-by-site categorization |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Position specific score matrix
##############################
Function names: position_specific_score_matrix; pssm |br|
Command line interface: bk_position_specific_score_matrix; bk_pssm

Generates a position specific score matrix for an alignment.

.. code-block:: text

	biokit position_specific_score_matrix <fasta> [--ambiguous_character <ambiguous character>]

Options: |br|
*<fasta>*: aligned FASTA input |br|
``--ambiguous_character`` specifies one additional character to ignore. By default BioKIT excludes ``-`` and ``?``.

Transition/transversion ratio (Ti/Tv)
#####################################
Function names: transition_transversion_ratio; ti_tv |br|
Command line interface: bk_transition_transversion_ratio; bk_ti_tv

Calculate the transition/transversion ratio (Ti/Tv) from a
nucleotide alignment.

Transitions are purine<->purine (A<->G) or pyrimidine<->pyrimidine
(C<->T) substitutions. All other substitutions are transversions.
Pairwise substitutions are counted across all alignment columns;
columns containing any gap or ``?`` are skipped entirely.

Default output (tsv): ``transitions\ttransversions\tratio``.
With ``-v/--verbose``, one row per alignment column is emitted
with a per-site classification (``transition``, ``transversion``,
``constant``, ``gap``). A site is labeled ``transversion`` if any
pairwise transversion is present, even when transitions are also
present.

.. code-block:: text

	biokit transition_transversion_ratio <fasta> [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a nucleotide alignment fasta file |br|
*-v/\-\-verbose*: emit per-site classification instead of summary counts |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Variable sites
##############
Function names: variable_sites; var_sites; vs |br|
Command line interface: bk_variable_sites; bk_var_sites; bk_vs

.. deprecated:: 1.5.0
   This command will be removed in BioKIT 2.0. Use ``phykit variable_sites``.
   See :ref:`how to switch <moved-to-phykit>`.

Count columns with at least two distinct observed characters, including
singleton changes. See :ref:`how missing characters are handled <alignment-sequence-type>`.
See :doc:`the alignment tutorial </tutorials/alignment>`.

.. code-block:: text

	biokit variable_sites <fasta> [--sequence-type <auto|dna|protein>] [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<alignment>*: first argument after function name should be an alignment file |br|
*-v/\-\-verbose*: optional argument to print site-by-site categorization |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Coding sequence-based functions
-------------------------------

GC content first codon position
###############################
Function names: gc_content_first_position; gc1 |br|
Command line interface: bk_gc_content_first_position; bk_gc1

Calculate GC content of the first codon position.
The input must be the coding sequence of a gene or
genes. All genes are assumed to have sequence lengths
divisible by three.

.. code-block:: text

   biokit gc_content_first_position <fasta> [--verbose]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-v/\-\-verbose*: optional argument to print the GC content of each fasta entry

GC content second codon position
################################
Function names: gc_content_second_position; gc2 |br|
Command line interface: bk_gc_content_second_position; bk_gc2

Calculate GC content of the second codon position.
The input must be the coding sequence of a gene or
genes. All genes are assumed to have sequence lengths
divisible by three.

.. code-block:: text

   biokit gc_content_second_position <fasta> [--verbose]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-v/\-\-verbose*: optional argument to print the GC content of each fasta entry

GC content third codon position
###############################
Function names: gc_content_third_position; gc3 |br|
Command line interface: bk_gc_content_third_position; bk_gc3

Calculate GC content of the third codon position.
The input must be the coding sequence of a gene or
genes. All genes are assumed to have sequence lengths
divisible by three.

.. code-block:: text

   biokit gc_content_third_position <fasta> [--verbose]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-v/\-\-verbose*: optional argument to print the GC content of each fasta entry

GC content four-fold degenerate sites
#####################################
Function names: gc_content_four_fold_degenerate_sites; gc4 |br|
Command line interface: bk_gc_content_four_fold_degenerate_sites; bk_gc4

Calculate GC content of four-fold degenerate sites.
Four-fold degenerate sites are the third codon position
of codons where any nucleotide substitution is synonymous.
The input must be the coding sequence of a gene or
genes. All genes are assumed to have sequence lengths
divisible by three.

.. code-block:: text

   biokit gc_content_four_fold_degenerate_sites <fasta> [--translation_table <code>] [--verbose]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-tt/\-\-translation_table*: code for the translation table to be used. Default: 1 (standard code) |br|
*-v/\-\-verbose*: optional argument to print the GC content of each fasta entry

.. _cmd-codon-matrix:

Codon matrix
############
Function names: codon_matrix |br|
Command line interface: bk_codon_matrix

Compare pooled RSCU or observed codon counts across CDS FASTA files.
See the :doc:`worked example </tutorials/codon-comparisons>`
or :doc:`choose a different comparison </codon-guide>`.

.. code-block:: text

   biokit codon_matrix --manifest samples.tsv [--metric rscu|count|aa-count|aa-fraction | --long] [-f tsv|json|yaml]

Use a tab-separated manifest with the exact headers ``sample_id``, ``fasta``
and ``genetic_code`` in any order. Use unique sample IDs and BioKIT's
built-in numeric translation table IDs. Every input must have the same
codon assignments. Split incompatible codes into separate manifests.
BioKIT uses the fixed assignments in its bundled tables, including the
stop convention for context-dependent codes. Supply plain or gzip-compressed
(``.gz``) FASTA paths relative to the manifest or as absolute paths. IDs
are the first words of FASTA headers and must be unique within each file.
Comparative commands remove sequence whitespace, convert T to U and
accept lowercase input. Use printable identifiers. A missing result
uses the literal ``NA`` in TSV. Select JSON or YAML if identifiers such as
``NA`` or ``001`` could be misinterpreted by the next program.

The default matrix has one row per sample (sorted by ID) and one column
per RNA codon (alphabetical order). ``--metric count`` switches to raw counts.
``--long`` returns one row per sample and codon with the encoded amino acid,
observed count, family total and RSCU. RSCU equals count times family size
divided by family total. An unobserved family gives ``NA`` in TSV or
``null`` in JSON and YAML. The older single-file commands retain their
historical zero for that case.

To compare amino acid composition, use ``--metric aa-count`` or
``--metric aa-fraction``. Columns such as ``aa_K`` use one-letter codes.
Fractions divide by all recognized sense codons in the sample and are
undefined without sense codons. These modes use fixed assignments at
every position. They exclude stops and do not recode alternative starts.

Records with incomplete triplets or empty sequences are excluded from
counts. Other records contribute all recognized codons, including stops
as the ``*`` family. BioKIT reports exclusions on standard error.
Sample labels and genetic codes are strings in structured output.

.. _cmd-codon-profile:

Codon profile
#############
Function names: codon_profile |br|
Command line interface: bk_codon_profile

Report one row per sample and gene, ordered by their identifiers.
Use the same manifest as ``codon_matrix``. See the
:doc:`comparison tutorial </tutorials/codon-comparisons>`.

.. code-block:: text

   biokit codon_profile --manifest samples.tsv [--groups groups.tsv]
     [--reference reference.fa] [--summary] [-f tsv|json|yaml]

Each sample supplies a pooled reference by default. To use one pool for
all samples, pass a CDS FASTA file as ``--reference`` (``-r``). It must use
the manifest's genetic code. Reference labels identify the sample ID
or external filename. Keep filenames distinct when combining runs.
A groups file is a TSV with columns ``sample_id``, ``gene_id`` and ``group``.
Use unique keys from the manifest and FASTA files. Omit a row to leave a
gene unassigned. BioKIT reports its group as missing and reserves the
label ``NA`` for this case.

- ``length_nt`` counts input characters. ``gc1``, ``gc2`` and ``gc3_all``
  use all characters in the corresponding positions, including ambiguous
  symbols and stops, as in ``gc1``, ``gc2`` and ``gc3``.
- ``recognized_codons`` counts triplets found in the table, including stops.
  ``unknown_triplets`` counts other triplets. ``internal_stops`` excludes the
  final triplet, which has its own ``terminal_stop`` indicator (1 or 0).
  An empty or incomplete record retains its position statistics where
  defined but contributes no codons.
- ``gc3_sense`` uses the ``sense_codons`` recognized as non-stop.
  ``gc3s`` uses the subset ``synonymous_codons`` whose amino acids have
  multiple codons. ``enc`` uses the same estimator as ``biokit enc``.
- ``mean_grscu`` averages reference RSCU values across ``scored_codons``.
  An absent family has no defined score. Individual absent codons in
  observed families contribute zero. As in legacy gRSCU, recognized
  stops and single-codon families contribute if the reference covers them.
  ``codon_usage --per-gene`` instead computes separate codon frequencies
  within each gene.
- ``flags`` identifies incomplete frames, missing reference families,
  unknown triplets, internal stops and insufficient data. Zero
  denominators give ``NA`` in TSV and ``null`` in JSON and YAML.

Use ``--summary`` for one row per sample, group and metric. Each gene has
equal weight. ``n_genes`` counts all rows and ``n_valid`` counts available
values. Quartiles interpolate linearly at fractional indices of the
sorted reported values, with minimum and maximum at probabilities 0
and 1. A singleton supplies all three quartiles. Unassigned records
form a separate group. No grouping pools genes across samples.

.. _cmd-codon-contrast:

Codon contrast
##############
Function names: codon_contrast |br|
Command line interface: bk_codon_contrast

Compare two gene sets separately within each sample. Use the manifest
from ``codon_matrix`` and group assignments from ``codon_profile``.

.. code-block:: text

   biokit codon_contrast --manifest samples.tsv --groups groups.tsv
     --left L --right R [--min-family N] [-f tsv|json|yaml]

For each multi-codon sense family, pool counts on each side. Divide each
codon's count by the corresponding family total. The effect is the left
fraction minus the right fraction, bounded by −1 and 1. Counts weight
longer genes more heavily. ``genes_left`` and ``genes_right`` include
all assigned members, even those with no usable counts. Check the numbers
of genes with the family on each side. ``other_genes`` counts records
outside the comparison, including unassigned genes.

Both labels must occur somewhere in the assignments. An absent group
within a sample gives ``missing_group``. Fewer than ``--min-family``
observations of the amino acid on either side (default 1) gives
``insufficient_family``. Both cases leave the effect undefined. A
fraction with a positive denominator is still shown. Genes and codons
within a sample are not independent sample replicates. This command
makes no significance tests.

.. _codon-distance:

Codon usage distance
####################
Function names: codon_usage_distance |br|
Command line interface: bk_codon_usage_distance

Compare all unordered pairs of samples in a ``codon_matrix`` manifest.
See :doc:`pooled and matched distances in fruit flies </tutorials/fly-codons>`.

.. code-block:: text

   biokit codon_usage_distance --manifest samples.tsv
     [--min-family N] [--weight equal|coverage] [-f tsv|json|yaml]

Within each sense family with at least two codons, compute codon
fractions separately in each sample. Require at least ``--min-family``
counts of the amino acid in each (default 1). For fractions P and Q
let M = (P + Q) / 2. The Jensen–Shannon divergence in bits is the mean
of the two relative entropies to M, summing P log2(P / M) or Q log2(Q / M)
over positive terms only. BioKIT reports the square root of the weighted
mean divergence over retained families. Zero denotes identical fractions
on this support and one denotes disjoint use in every retained family.
See `Lin (1991) <https://doi.org/10.1109/18.61115>`_ for the divergence.

With complete coverage, equal weights and no smoothing, this distance
is proportional to synonymous codon usage frequency similarity
(`Diament et al., 2014 <https://doi.org/10.1038/ncomms6876>`_).
For the `codon-bias implementation <https://codon-bias.readthedocs.io/en/latest/codonbias.html>`_
with stops excluded and pseudocount zero, the conversion is
``synCUFS / sqrt(2 × ln(2) × K)``, where K is the number of multi-codon
sense families. This converts natural-log sums into a mean in bits.
Check the support before applying this conversion.

The default weights families equally. ``--weight coverage`` uses the
harmonic mean 2nm / (n + m) of the two family counts. It emphasizes
frequently observed families. ``synonymous_a`` and ``synonymous_b``
count all multi-codon sense observations. ``used_a`` and ``used_b``
count the subset in retained families. Compare ``families_used`` with
``families_possible``. No shared support yields ``no_shared_support``
and an undefined distance. Rare families can inflate the distance by
sampling noise. Pair-specific support or weights can break the triangle
inequality. Avoid interpreting these values as evolutionary branch lengths.

.. _cmd-ortholog-codon-usage:

Ortholog codon usage
####################
Function names: ortholog_codon_usage |br|
Command line interface: bk_ortholog_codon_usage

Use user-supplied orthogroups to compare codon fractions. BioKIT does
not infer homology, align sequences or test conservation. The
:doc:`fruit fly tutorial </tutorials/fly-codons>` supplies a working
assignment table and shows how to summarize the resulting distances.

.. code-block:: text

   biokit ortholog_codon_usage --manifest samples.tsv --orthogroups assignments.tsv
     [--paralogs exclude|pool] [--min-family N] [--weight equal|coverage] [-f tsv|json|yaml]

The assignments TSV has the columns ``sample_id``, ``gene_id`` and
``orthogroup`` with a unique sample and gene key. Unassigned genes
are ignored. Every listed group has one row per unordered sample pair.
A gene ID is shown only for a single member. ``copies_a`` and ``copies_b``
include all assigned genes. ``usable_a`` and ``usable_b`` count those
with at least one recognized sense codon in a complete frame.

Missing members give ``missing_member``. The default excludes multicopy
pairs (``multiple_copies``). ``--paralogs pool`` combines their observed
counts, changing the unit to a set of copies. If a represented side has
no usable genes, the status is ``no_usable_member``. Other pairs use the
``codon_usage_distance`` formula and coverage fields. All comparisons
require identical codon assignments across the manifest. Analyze other
codes separately. Audit input records with ``codon_profile``.

All three commands use the same frame and ambiguity rules as ``codon_matrix``.
They return ``NA`` for undefined values in TSV and ``null`` in JSON and YAML.
Pairs sharing taxa or genes are dependent. Consider ancestry, sequence
length and background usage before interpreting similarities.

.. _cmd-codon-entropy:

Codon entropy
#############
Function names: codon_entropy |br|
Command line interface: bk_codon_entropy

Report the distribution of synonymous counts within each sense family.

.. code-block:: text

   biokit codon_entropy --manifest samples.tsv [--min-family N] [-f tsv|json|yaml]

The input and counting conventions match ``codon_matrix``. For each amino
acid, ``family_size`` is the number of synonyms k and ``observed_codons``
counts distinct synonyms in the sample. ``family_total`` counts all their
occurrences. ``fourfold_sites`` counts occurrences for which all four
third bases encode the same amino acid. For example, only the CUN part of
the six-codon leucine family qualifies under code 1.

Shannon entropy is the sum of p log2(1/p) over positive fractions p
within a family. Divide by log2(k) for normalized entropy. A single
observed codon type gives zero and equal use of all k types gives one.
Absent families, single-codon families and counts below ``--min-family``
(default 1) have no diversity estimate. The ``status`` field distinguishes
these cases. Sparse families tend to underestimate diversity.

.. _cmd-codon-report:

Codon report
############
Function names: codon_report |br|
Command line interface: bk_codon_report

Audit the contents of a ``codon_matrix`` manifest without changing any
records. See the :doc:`fragment audit </tutorials/fly-codons>`. The sample
report includes BioKIT's version and the SHA-256 digest of the file
bytes, including compression where applicable.

.. code-block:: text

   biokit codon_report --manifest samples.tsv [--per-gene] [-f tsv|json|yaml]

``records`` partitions into ``empty``, ``incomplete_frame`` and
``in_frame``. The remaining counts use nonempty, in-frame records.
The ``with_`` columns count records and may overlap. ``with_start``
uses the allowed start set for the declared
`NCBI code <https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/taxonomy-processing/genetic-codes/>`_
as provided by Biopython. ``with_stop`` counts terminal stops under
BioKIT's fixed mapping. ``complete_cds`` requires an allowed start, a
terminal stop, sense sequence, no internal stops and no unknown triplets.
Codes 27, 28 and 31 have context-dependent stops. Code 50 has no NCBI
start set here. Their start and completeness checks are undefined.

Counts and pooled GC fractions include recognized codons from all
in-frame records, including those that fail the complete-CDS check.
GC fractions use recognized sense third positions, third positions of
multi-codon sense families, or fourfold third sites, respectively.
Ambiguous triplets are excluded from these denominators.

Use ``--per-gene`` for the first and last triplets (RNA alphabet),
boundary indicators and flags in sample and gene order. Missing starts
or stops can be expected for fragments or trimmed alignments. A flag is
a reason to inspect the annotation. These checks cannot establish the
correct frame, genetic code, transcript boundaries or biological function.

.. _cmd-codon-correspondence:

Codon correspondence analysis
#############################
Function names: codon_correspondence |br|
Command line interface: bk_codon_correspondence

Ordinate pooled sense codon counts from at least two samples in a
``codon_matrix`` manifest. Zero-total codon columns are omitted. A sample
without sense codons is an error. If no positive-inertia axis remains,
the command reports no variation and exits with status 2.

.. code-block:: text

   biokit codon_correspondence --manifest samples.tsv
     [--analysis within|ordinary] [--axes N] [-f tsv|json|yaml]

Let P be the sample-by-codon matrix divided by its grand total. The
row and column sums r and c are the masses. Ordinary correspondence
analysis uses expected values r(i)c(j), so differences in amino acid
composition and in synonymous usage can both contribute. The default
``within`` replaces this expectation with the sample's mass for the amino
acid times the pooled fraction of that codon within the family. This
projects out between-amino-acid variation. In both cases divide each
residual by the square root of r(i)c(j) before singular value decomposition.

Each axis reports its squared singular value and its fraction of the
total inertia of the selected analysis. ``ordinary_inertia`` gives the
total before removing the between-family component. The fraction uses
all positive axes even when ``--axes`` limits the output (default 2).
For each sample or active codon, ``coordinate`` is the corresponding
singular vector entry times the singular value divided by the square
root of its mass. ``contribution`` is mass times squared coordinate
divided by the eigenvalue. Contributions sum to one separately for
samples and codons on each axis.

The first largest absolute codon loading fixes the positive direction.
Axis orientation is conventional, and equal eigenvalues allow rotations
of their subspace. Larger samples have more mass. Rare codons can be
influential. Use the contribution columns and inspect the underlying
counts. These are descriptive axes, with no significance or causal
interpretation. See `Perrière and Thioulouse (2002)
<https://pmc.ncbi.nlm.nih.gov/articles/PMC137129/>`_ and the
`within-group analysis in ade4 and seqinR
<https://academic.oup.com/bioinformatics/article/21/4/545/203393>`_.

.. _cmd-enc-prime:

Composition-adjusted effective number of codons
###############################################
Function names: enc_prime |br|
Command line interface: bk_enc_prime

Estimate composition-adjusted ENC (Nc′) per gene or for a whole sample.
Supply a ``codon_matrix`` manifest and a separate tab-separated table
with the exact headers ``sample_id``, ``A``, ``C``, ``G`` and ``T``. Provide
one row per sample. Use positive finite counts or frequencies from a
justified background, for example a documented set of noncoding regions.
The command normalizes each row and returns the frequencies it used.
The choice of background is part of the model. Coding sequence
composition can itself reflect the bias being measured.

.. code-block:: text

   biokit enc_prime --manifest samples.tsv --backgrounds backgrounds.tsv [--pooled] [-f tsv|json|yaml]

``--pooled`` sums observed counts within samples before scoring. Otherwise
the output retains each gene even if no estimate is possible. The frame
and ambiguity rules match ``codon_matrix``. The expected frequency of a
codon is proportional to the product of its three base frequencies,
normalized within its sense family. This assumes independent positions
and the same background at each position. For k synonyms and n observations
compute Pearson's chi-square X² against those expectations. The adjusted
homozygosity is (X² + n − k) / [k(n − 1)].

The calculation follows `Novembre (2002)
<https://doi.org/10.1093/oxfordjournals.molbev.a004201>`_ and the
`ENCprime implementation
<https://github.com/NovembreLab/ENCprime/tree/446f3f3f47a09e2ee665e143a0bf7d7b362ae810>`_ with explicit coverage reporting.

- Use multi-codon families with at least six observations. Report
  ``used_codons``, ``families_used`` and ``families_possible``.
- Average homozygosity equally within each degeneracy class. Interpolate
  an unsupported three-codon class from the two- and four-codon means if
  both are available. Use equal usage (1/k) for other missing classes.
  Bound each mean below by 1/k. The result sums the number of families
  per class divided by that mean, plus the single-codon families.
- Inspect ``imputed_classes``. ``imputed`` indicates that at least one
  class used an assumption. With no eligible family BioKIT returns
  ``no_supported_family`` and a missing value instead of a score
  entirely determined by imputation. Extreme backgrounds can yield
  adjusted homozygosity above one. The upper bound on the reported
  score is the number of sense codons. Do not assume a lower bound of 20.

This command differs from the GC3s expected-curve ratio of ``enc --ratio``.
Even a uniform background can give a different result from ``enc`` because
the two commands have different rules for sparse observations and bounds.
The class calculation generalizes to the declared fixed mapping. Use
particular caution for unusual genetic codes and small samples.

Codon usage table
#################
Function names: codon_usage; cu |br|
Command line interface: bk_codon_usage; bk_cu

Create a codon usage table. For each codon, report the encoded
amino acid, the count, the frequency per thousand codons, the
fraction of the amino acid's codons that it accounts for, and its
relative synonymous codon usage (RSCU).

By default, counts are pooled across all sequences. With
``-g/--per-gene``, a table is reported for each sequence, with the
gene identifier in the first column. Sequences whose length is not
divisible by 3 are skipped, as are codons with ambiguous characters.
Stop codons are reported with the amino acid ``*``. Codons are
written with U, matching ``relative_synonymous_codon_usage``.

.. code-block:: text

   biokit codon_usage <fasta> [--per-gene] [--translation_table <code>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a CDS fasta file |br|
*-g/\-\-per-gene*: report a codon usage table for each sequence |br|
*-tt/\-\-translation_table*: code for the translation table to be used. Default: 1 (standard code) |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Effective number of codons (ENC)
################################
Function names: effective_number_of_codons; enc |br|
Command line interface: bk_effective_number_of_codons; bk_enc

Calculate Wright's (1990) effective number of codons (ENC) for
each coding sequence. ENC ranges from 20 (extreme bias — one codon
per amino acid) to 61 (no bias — synonymous codons used equally).

Sequences whose length is not divisible by 3 are skipped. Stop
codons are not counted.

ENC follows Wright (1990) and matches codonW. Homozygosity (F) is
averaged within each class of amino acids with the same number of
codons. Amino acids seen fewer than twice are left out. If isoleucine
is missing, its F is the mean of the two- and four-fold averages. If
any other class is missing, ENC is reported as None, which is common
for very short genes.

Default output is one row per gene with gene_id and ENC. With
``-v/--verbose``, GC3 is also included. With ``-p/--plot``, a
scatter of ENC vs. GC3s per gene plus the expected curve under
mutation-only bias is saved as a PNG. The expected curve uses
Wright's formulation ``ENC = 2 + s + 29 / (s² + (1-s)²)`` where
s = GC3s.

With ``-r/--ratio``, three columns are added: GC3s (GC content at
third positions of synonymous codons, which excludes stop codons and
single-codon amino acids such as Met and Trp), the expected ENC given
GC3s, and the ENC ratio, (expected − observed) / expected. Ratios near
0 place a gene close to the expected curve. Positive ratios place it
below the curve. See :doc:`the yeast example </tutorials/codon-bias>`
for an interpretation of the output.
``--ratio-plot`` saves a histogram of the ENC ratio.

.. code-block:: text

   biokit effective_number_of_codons <fasta> [--translation_table <code>] [--verbose] [--plot] [--output <file>] [--ratio] [--ratio-plot [<file>]] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a CDS fasta file |br|
*-tt/\-\-translation_table*: code for the translation table to be used. Default: 1 (standard code) |br|
*-v/\-\-verbose*: include per-gene GC3 alongside ENC |br|
*-p/\-\-plot*: generate ENC vs. GC3s scatter with expected curve (saved as PNG) |br|
*-o/\-\-output*: output file path for the plot (default: enc_plot.png) |br|
*-r/\-\-ratio*: add GC3s, expected ENC, and ENC ratio columns |br|
*\-\-ratio-plot*: save a histogram of the ENC ratio (default: enc_ratio_plot.png); implies ``-r/--ratio`` |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Codon adaptation index (CAI)
############################
Function names: codon_adaptation_index; cai |br|
Command line interface: bk_codon_adaptation_index; bk_cai

Calculate Sharp & Li's (1987) Codon Adaptation Index (CAI) for
each coding sequence using a user-supplied reference set of
highly expressed CDS (typically ribosomal proteins). Relative
adaptiveness values (w_i) are derived from the reference, and
each query gene is scored as the geometric mean of w_i across
its synonymous codons.

CAI ranges from 0 to 1. Values near 1 indicate that the gene favors
codons common in the reference set. Sequences whose length is not
divisible by 3 are skipped. Single-codon families (Met, Trp
under the standard code) and stop codons do not contribute. A
pseudocount of 0.5 is added to reference codons with zero
observations so that CAI remains defined for query genes that
contain them.

.. code-block:: text

   biokit codon_adaptation_index <fasta> --reference <reference_fasta> [--translation_table <code>] [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a query CDS fasta file |br|
*-r/\-\-reference*: FASTA of reference highly expressed CDS (required) |br|
*-tt/\-\-translation_table*: code for the translation table to be used. Default: 1 (standard code) |br|
*-v/\-\-verbose*: include the number of scored codons per gene |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Neutrality plot
###############
Function names: neutrality_plot |br|
Command line interface: bk_neutrality_plot

Fit a linear regression across genes with third-position GC content
(GC3) as the predictor and mean GC content at the first two codon
positions (GC12) as the response. A slope near 1 indicates that GC12
changes about as much as GC3 across genes. A slope near 0 indicates
little linear change in GC12 as GC3 varies. Inferring a cause such as
selection or mutation bias requires additional evidence.

Default output is the regression summary (slope, intercept,
r-squared, n). With ``-v/--verbose``, the per-gene GC12 and
GC3 values are also included. With ``-p/--plot``, a scatter
plot with the regression line is saved as a PNG.

.. code-block:: text

   biokit neutrality_plot <fasta> [--verbose] [--plot] [--output <file>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a CDS fasta file |br|
*-v/\-\-verbose*: include per-gene GC12 and GC3 values |br|
*-p/\-\-plot*: generate a scatter plot with the regression line (saved as PNG) |br|
*-o/\-\-output*: output file path for the plot (default: neutrality_plot.png) |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Parity rule 2 (PR2) plot
########################
Function names: parity_rule_2_plot; pr2; pr2_plot |br|
Command line interface: bk_parity_rule_2_plot; bk_pr2; bk_pr2_plot

Parity rule 2 analysis (Sueoka 1995). For each gene, calculate the
AT-bias, A3/(A3+T3), and the GC-bias, G3/(G3+C3), at the third
positions of four-fold degenerate codons. A value of 0.5 marks equal
use of the two bases in that pair. Deviations describe the direction
and magnitude of base-use asymmetry. See
:doc:`the worked PR2 example </tutorials/codon-bias>`.

Default output is the mean AT-bias and GC-bias across genes and the
number of genes scored. With ``-v/--verbose``, per-gene values and the
number of four-fold degenerate sites are also included. A gene
contributes to the means only when both A3+T3 and G3+C3 are positive.
With ``-p/--plot``, a scatter of AT-bias against GC-bias is
saved as a PNG.

.. code-block:: text

   biokit parity_rule_2_plot <fasta> [--translation_table <code>] [--verbose] [--plot] [--output <file>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a CDS fasta file |br|
*-tt/\-\-translation_table*: code for the translation table to be used. Default: 1 (standard code) |br|
*-v/\-\-verbose*: include per-gene AT-bias, GC-bias, and four-fold degenerate site counts |br|
*-p/\-\-plot*: generate a scatter plot of AT-bias against GC-bias (saved as PNG) |br|
*-o/\-\-output*: output file path for the plot (default: pr2_plot.png) |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

.. _cmd-grscu:

Gene-wise relative synonymous codon usage (gRSCU)
#################################################
Function names: gene_wise_relative_synonymous_codon_usage; gene_wise_rscu; gw_rscu; grscu |br|
Command line interface: bk_gene_wise_relative_synonymous_codon_usage; bk_gene_wise_rscu; bk_gw_rscu; bk_grscu

Calculate pooled RSCU across the input coding sequences, then look up the
value for every recognized codon occurrence in each gene. The four output
columns are FASTA ID, mean, median, and sample standard deviation of those
values. Use the same input collection when comparing gene scores.

With ``--reference`` (``-r``), supply a separate CDS FASTA pool using the
same genetic code. This mode takes named files with unique record IDs
and adds a TSV header, recognized and scored codon counts and a reference
label. It retains all query records in gene ID order. Missing reference families contribute
no scores. A gene with no scored triplets has missing statistics. A single
scored triplet has standard deviation zero under the historical convention.
The default output without this option is unchanged.
See :ref:`the yeast example <tutorial-gene-wise-rscu>`.

Custom genetic codes can be used as input and should
be formatted with the codon in the first column and the
resulting amino acid in the second column.

.. code-block:: text

   biokit gene_wise_relative_synonymous_codon_usage <fasta> [--reference reference.fa]
   [--translation_table <code>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-tt/\-\-translation_table*: optional argument of the code for the translation
table to be used. Default: 1, which is the standard code. |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Relative synonymous codon usage
###############################
Function names: relative_synonymous_codon_usage; rscu |br|
Command line interface: bk_relative_synonymous_codon_usage; bk_rscu

Calculate relative synonymous codon usage.

Relative synonymous codon usage is the ratio
of the observed frequency of codons over the
expected frequency given that all the synonymous
codons for the same amino acids are used equally. See the
:doc:`yeast codon-usage tutorial </tutorials/codon-usage>` for an example.

Custom genetic codes can be used as input and should
be formatted with the codon in the first column and the
resulting amino acid in the second column.

.. code-block:: text

   biokit relative_synonymous_codon_usage <fasta>
   [--translation_table <code>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-tt/\-\-translation_table*: optional argument of the code for the translation
table to be used. Default: 1, which is the standard code. |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Translate sequence
##################
Function names: translate_sequence; translate_seq; trans_seq |br|
Command line interface: bk_translate_sequence; bk_translate_seq; bk_trans_seq

Translates coding sequences to amino acid
sequences. Sequences can be translated using
diverse genetic codes. For codons that can
encode two amino acids (e.g., TAG encodes
Glu or STOP in the Blastocrithidia Nuclear Code),
the standard genetic code is used.

Custom genetic codes can be used as input and should
be formatted with the codon in the first column and the
resulting amino acid in the second column.

.. code-block:: text

   biokit translate_sequence <fasta> [--translation_table <code>] [--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-tt/\-\-translation_table*: optional argument of the code for the translation
table to be used. Default: 1, which is the standard code.
*-o/\-\-output*: optional argument to write the translated fasta file to.
Default output has the same name as the input file with the suffix ".translated.fa" added
to it.

FASTQ file functions
--------------------

Supply uncompressed FASTQ for subsetting and trimming. BioKIT replaces
a final ``.fastq`` or ``.fq`` (case-insensitive) with the output suffix.
For other names it appends the suffix, so trimming ``reads.txt`` creates
``reads.txt_trimmed.fq``. Output paths must differ from all inputs and
from one another, including paths that refer to the same file through links.
For a step-by-step example with explicit output names, see
:doc:`the single-end trimming tutorial </tutorials/fastq>`.

FASTQ read lengths
##################
Function names: fastq_read_lengths; fastq_read_lens |br|
Command line interface: bk_fastq_read_lengths; bk_fastq_read_lens

Determine lengths of FASTQ reads.

Using default arguments, the average and
standard deviation of read lengths in a
FASTQ file will be reported. To obtain
the lengths of all FASTQ reads, use the
verbose option.

.. code-block:: text

   biokit fastq_read_lengths <fastq> [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<fastq>*: first argument after function name should be a FASTQ file |br|
*-v/\-\-verbose*: print length of each FASTQ read |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

FASTQ to FASTA
##############
Function names: fastq_to_fasta; fq2fa |br|
Command line interface: bk_fastq_to_fasta; bk_fq2fa

Convert a FASTQ file to FASTA by stripping quality scores.

Pass ``-`` as the input to read from stdin. By default the FASTA
output is written to stdout; use ``-o/--output`` to write to a file
instead.

.. code-block:: text

   biokit fastq_to_fasta <fastq> [--output <file>]

Options: |br|
*<fastq>*: first argument after function name should be a FASTQ file (or ``-`` for stdin) |br|
*-o/\-\-output*: output file path (default: stdout)

Subset PE FASTQ reads
#####################
Function names: subset_pe_fastq_reads; subset_pe_fastq |br|
Command line interface: bk_subset_pe_fastq_reads; bk_subset_pe_fastq

Subset paired-end FASTQ data.

Subsetting FASTQ data may be helpful for
running test scripts or achieving equal
coverage between samples. A percentage of
total reads in paired-end FASTQ data can
be obtained with this function. Random
subsamples are obtained using seeds for
reproducibility. If no seed is specified,
a seed is generated based off of the date
and time. During subsampling, paired-end
information is maintained.

Files are output with the suffix "_subset.fq"

.. code-block:: text

   biokit subset_pe_fastq_reads <fastq1> <fastq2> [--percent <percent>] [--seed <seed>]

Options: |br|
*<fastq1>*: first argument after function name should be the name of one of the fastq files |br|
*<fastq2>*: first argument after function name should be the name of the other fastq file |br|
*-p/\-\-percent*: percentage of reads to maintain in subsetted data |br|
*-s/\-\-seed*: seed for random sampling

Subset SE FASTQ reads
#####################
Function names: subset_se_fastq_reads; subset_se_fastq |br|
Command line interface: bk_subset_se_fastq_reads; bk_subset_se_fastq

Subset single-end FASTQ data.

Subsetting FASTQ data may be helpful for
running test scripts or achieving equal
coverage between samples. A percentage of
total reads in single-end FASTQ data can
be obtained with this function. Random
subsamples are obtained using seeds for
reproducibility. If no seed is specified,
a seed is generated based off of the date
and time.

Output files will have the suffix "_subset.fq"

.. code-block:: text

   biokit subset_se_fastq_reads <fastq> [--percent <percent>] [--seed <seed>] [--output_file <output_file>]

Options: |br|
*<fastq>*: first argument after function name should be the name of one of the fastq files |br|
*-p/\-\-percent*: percentage of reads to maintain in subsetted data |br|
*-s/\-\-seed*: seed for random sampling |br|
*-o/\-\-output_file*: specify the name of the output file

Trim PE adapters FASTQ reads
############################
Function names: trim_pe_adapters_fastq_reads; trim_pe_adapters_fastq |br|
Command line interface: bk_trim_pe_adapters_fastq_reads; bk_trim_pe_adapters_fastq

Trim adapters from paired-end FASTQ data.

FASTQ data will be trimmed according to
exact match to known adapter sequences.

With ``.fq`` or ``.fastq`` inputs, paired reads have the output suffix
``_paired_adapter_trimmed.fq``. Surviving reads whose mate was removed
have the suffix ``_unpaired_adapter_trimmed.fq``.

.. code-block:: text

   biokit trim_pe_adapters_fastq <fastq1> <fastq2> [--adapters <name>] [--length <length>]
   [--format <tsv|json|yaml>]


Adapters available: |br|
NexteraPE-PE |br|
TruSeq2-PE |br|
TruSeq2-SE |br|
TruSeq3-PE-2 |br|
TruSeq3-PE |br|
TruSeq3-SE

Options: |br|
*<fastq1>*: first argument after function name should be the name of one of the fastq files |br|
*<fastq2>*: first argument after function name should be the name of the other fastq file |br|
*-a/\-\-adapters*: adapter sequences to trim. Default: TruSeq2-PE |br|
*-l/\-\-length*: minimum length of read to be kept. Default: 20 |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Trim PE FASTQ reads
###################
Function names: trim_pe_fastq_reads; trim_pe_fastq |br|
Command line interface: bk_trim_pe_fastq_reads; bk_trim_pe_fastq

Quality trim paired-end FASTQ data.

FASTQ data will be trimmed according to
quality score and length of the reads.
Users can specify quality and length
thresholds. Paired reads that are
maintained and saved to files with the
suffix "_paired_trimmed.fq." Single
reads that passed quality thresholds are
saved to files with the suffix
"_unpaired_trimmed.fq."

.. code-block:: text

   biokit trim_pe_fastq <fastq1> <fastq2> [--minimum <quality>] [--length <length>]
   [--format <tsv|json|yaml>]

Options: |br|
*<fastq1>*: first argument after function name should be the name of one of the fastq files |br|
*<fastq2>*: first argument after function name should be the name of the other fastq file |br|
*-m/\-\-minimum*: minimum quality of read to be kept. Default: 20 |br|
*-l/\-\-length*: minimum length of read to be kept. Default: 20 |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Trim SE adapters FASTQ reads
############################
Function names: trim_se_adapters_fastq_reads; trim_se_adapters_fastq |br|
Command line interface: bk_trim_se_adapters_fastq_reads; bk_trim_se_adapters_fastq

Trim adapters from single-end FASTQ data.

FASTQ data will be trimmed according to
exact match to known adapter sequences.

With a ``.fq`` or ``.fastq`` input, the default output suffix is
``_adapter_trimmed.fq``. Use ``--output_file`` to choose another path.

.. code-block:: text

   biokit trim_se_adapters_fastq <fastq> [--adapters <name>] [--length <length>] [--output_file <file>]
   [--format <tsv|json|yaml>]

Options: |br|
*<fastq>*: first argument after function name should be the fastq file |br|
*-a/\-\-adapters*: adapter sequences to trim. Default: TruSeq2-SE |br|
*-l/\-\-length*: minimum length of read to be kept. Default: 20 |br|
*-o/\-\-output_file*: name of the output file of trimmed reads |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Trim SE FASTQ reads
###################
Function names: trim_se_fastq_reads; trim_se_fastq |br|
Command line interface: bk_trim_se_fastq_reads; bk_trim_se_fastq

Trim at the first base below the Phred+33 quality cutoff. Keep a trimmed
prefix if it meets the length threshold. Reads with all bases above or
equal to the quality cutoff pass through intact. The default output
suffix is ``_trimmed.fq`` for inputs ending in ``.fastq`` or ``.fq``.
See :doc:`the single-end FASTQ tutorial </tutorials/fastq>`.

.. code-block:: text

   biokit trim_se_fastq <fastq> [--minimum <quality>] [--length <length>] [--output_file <file>]
   [--format <tsv|json|yaml>]

Options: |br|
*<fastq>*: first argument after function name should be the fastq file |br|
*-m/\-\-minimum*: minimum quality of read to be kept. Default: 20 |br|
*-l/\-\-length*: minimum length of read to be kept. Default: 20 |br|
*-o/\-\-output_file*: name of the output file of trimmed reads |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Genome functions
----------------

Assembly curve
##############
Function names: assembly_curve; asm_curve |br|
Command line interface: bk_assembly_curve; bk_asm_curve

Output cumulative length vs. contig rank (sorted by descending length).
Researchers plot this to visually compare assemblies.

.. code-block:: text

   biokit assembly_curve <fasta> [--plot] [--output <file>]
   [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-p/\-\-plot*: optional flag to generate a PNG plot of the assembly curve |br|
*-o/\-\-output*: output file path for the plot (default: assembly_curve.png) |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

GC content
##########
Function names: gc_content; gc |br|
Command line interface: bk_gc_content; bk_gc

.. deprecated:: 1.5.0
   This command will be removed in BioKIT 2.0. Use ``phykit gc_content``.
   See :ref:`how to switch <moved-to-phykit>`.

Calculate the fraction of called bases that are G or C in nucleotide FASTA.
The denominator counts A, C, G, T and U, ignoring case. Gaps and
ambiguity codes such as N are excluded. The default pools base counts
from every record, including repeated FASTA identifiers.
``--verbose`` emits one result per record in input order for every output
format. With no called bases, the GC fraction is undefined and appears as
``NA`` in TSV and ``null`` in JSON and YAML. An A/T-only record has GC 0.

.. code-block:: text

   biokit gc_content <fasta> [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-v/\-\-verbose*: optional argument to print the GC content of each fasta entry |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Genome assembly metrics
#######################
Function names: genome_assembly_metrics; assembly_metrics |br|
Command line interface: bk_genome_assembly_metrics; bk_assembly_metrics

Summarize the lengths and composition of FASTA records in an assembly.
For a worked example with both text and JSON output, follow
:doc:`the assembly tutorial </tutorials/assembly>`.

- **N50 and N90** are contig lengths. Sort the records from longest to
  shortest and add their lengths. N50 is the length of the contig that
  first brings the total to at least 50% of the assembly. N90 uses 90%.
- **L50 and L90** are the numbers of contigs needed to reach those totals.
- **Assembly size** is the sum of all record lengths. BioKIT also reports
  the total number of records and the length of the longest.
- **Large scaffolds** are records longer than the selected threshold.
  BioKIT reports their count and combined length.
- **Base composition** includes overall GC content and the fraction of the
  assembly occupied by each of A, T, C, and G. GC uses called bases as
  its denominator. The individual base frequencies use total assembly length.

.. code-block:: text

   biokit genome_assembly_metrics <fasta> [--threshold <int>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-t/\-\-threshold*: threshold for what is considered a large scaffold.
Only scaffolds with a length greater than this value will be counted. Default: 500 |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

L50
###
Function names: l50 |br|
Command line interface: bk_l50

Calculates L50 for a genome assembly.

Sort contigs from longest to shortest. L50 is the number of contigs
needed for their cumulative length to reach at least 50% of the assembly.

.. code-block:: text

   biokit l50 <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

L90
###
Function names: l90 |br|
Command line interface: bk_l90

Calculates L90 for a genome assembly.

Sort contigs from longest to shortest. L90 is the number of contigs
needed for their cumulative length to reach at least 90% of the assembly.

.. code-block:: text

   biokit l90 <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

Longest scaffold
################
Function names: longest_scaffold; longest_scaff; longest_contig; longest_cont |br|
Command line interface: bk_longest_scaffold; bk_longest_scaff; bk_longest_contig; bk_longest_cont

Determine the length of the longest scaffold in a genome assembly.

.. code-block:: text

   biokit longest_scaffold <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

N50
###
Function names: n50 |br|
Command line interface: bk_n50

Calculates N50 for a genome assembly.

Sort contigs from longest to shortest. N50 is the length of the contig
that brings their cumulative length to at least 50% of the assembly.

.. code-block:: text

   biokit n50 <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

N90
###
Function names: n90 |br|
Command line interface: bk_n90

Calculates N90 for a genome assembly.

Sort contigs from longest to shortest. N90 is the length of the contig
that brings their cumulative length to at least 90% of the assembly.

.. code-block:: text

   biokit n90 <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

Number of large scaffolds
#########################
Function names: number_of_large_scaffolds; num_of_lrg_scaffolds; number_of_large_contigs; num_of_lrg_cont |br|
Command line interface: bk_number_of_large_scaffolds; bk_num_of_lrg_scaffolds; bk_number_of_large_contigs; bk_num_of_lrg_cont

Calculate number and total sequence length of
large scaffolds. Each value is represented as
column 1 and column 2 in the output, respectively.

.. code-block:: text

   biokit number_of_large_scaffolds <fasta> [--threshold <int>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file
*-t/\-\-threshold*: threshold for what is considered
a large scaffold. Only scaffolds with a length greater than this
value will be counted. Default: 500

Number of scaffolds
###################
Function names: number_of_scaffolds; num_of_scaffolds; number_of_contigs; num_of_cont |br|
Command line interface: bk_number_of_scaffolds; bk_num_of_scaffolds; bk_number_of_contigs; bk_num_of_cont

Calculate the number of scaffolds or entries
in a FASTA file. In this way, a user can also
determine the number of predicted genes in a
coding sequence or protein FASTA file with this
function.

.. code-block:: text

   biokit number_of_scaffolds <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

Sum of scaffold lengths
#######################
Function names: sum_of_scaffold_lengths; sum_of_contig_lengths |br|
Command line interface: bk_sum_of_scaffold_lengths; bk_sum_of_contig_lengths

Determine the sum of scaffold lengths.

The intended use of this function is to determine
the length of a genome assembly, but can also be
used, for example, to determine the sum length
of all coding sequences.

.. code-block:: text

   biokit sum_of_scaffold_lengths <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

Sequence summary and processing functions
-----------------------------------------

Character frequency
###################
Function names: character_frequency; char_freq |br|
Command line interface: bk_character_frequency; bk_char_freq

Calculate the frequency of characters in a FASTA file.

This can be used to determine the frequency of A, T, C, and G
in a genome or the frequency of amino acids in a proteome.

.. code-block:: text

   biokit character_frequency <fasta> [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Dinucleotide odds
#################
Function names: dinucleotide_odds; dno |br|
Command line interface: bk_dinucleotide_odds; bk_dno

Calculate observed/expected (O/E) ratios for all 16
dinucleotides in a FASTA file.

O/E for dinucleotide XY is computed as
``f(XY) / (f(X) * f(Y))``, where ``f(XY)`` is the observed
dinucleotide frequency and ``f(X)``, ``f(Y)`` are the
mononucleotide frequencies. CpG O/E is heavily used in
methylation studies and viral genomics — CpG suppression is a
hallmark of vertebrate-adapted viruses. Only A, C, G, T are
counted; ambiguous bases (e.g., N) are ignored.

Default output reports aggregated O/E across all sequences.
With ``-v/--verbose``, reports O/E per sequence (one row per
sequence, one column per dinucleotide).

.. code-block:: text

   biokit dinucleotide_odds <fasta> [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-v/\-\-verbose*: report per-sequence O/E instead of aggregated |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

.. _nucleotide-skew-command:

Nucleotide skew
###############

Run ``biokit nucleotide_skew`` or ``biokit nt_skew`` to measure strand
asymmetry for each DNA FASTA record. The standalone commands are
``bk_nucleotide_skew`` and ``bk_nt_skew``. Use ``-`` to read FASTA from
standard input.

AT skew is (A − T) / (A + T). GC skew is (G − C) / (G + C). Both range
from −1 to +1. Positive values indicate excess A or G on the input strand.
Reverse-complementing a sequence reverses the sign of each defined skew.
A whole-record value summarizes composition across the record. Local
changes in skew can cancel across a chromosome.
See `Perna and Kocher (1995) <https://pubmed.ncbi.nlm.nih.gov/7563121/>`_.

For example, save these two records as ``example.fa``.

.. code-block:: text

   >fragment
   AAATGCCC
   >balanced_AT
   ATN-

.. code-block:: shell

   biokit nt_skew example.fa --verbose

.. code-block:: text

   seq_id       AT_skew  GC_skew  A  C  G  T
   fragment     0.5      -0.5     3  3  1  1
   balanced_AT  0.0      NA       1  0  0  1

BioKIT counts A, C, G, and T regardless of case. Gaps, ambiguity codes, and
all other symbols (including U) are excluded. A skew of zero means equal
counts for a pair of observed bases. If both counts are zero, the skew is
undefined and appears as ``NA`` in TSV and ``null`` in JSON and YAML.

- ``-t``, ``--type`` selects ``at``, ``gc``, or ``both`` (default).
- ``-v``, ``--verbose`` appends all four base counts for each record.
- ``-f``, ``--format`` selects ``tsv`` (default), ``json``, or ``yaml``.
  TSV includes a header. All formats retain input order and repeated FASTA IDs.

Compare forward and reverse-complement records in the :doc:`strand skew tutorial </tutorials/skew>`.

Get FASTA entry (faidx)
#######################
Function names: faidx; get_entry; ge |br|
Command line interface: bk_faidx; bk_get_entry; bk_ge

.. deprecated:: 1.5.0
   This command will be removed in BioKIT 2.0. Use ``phykit faidx``.
   See :ref:`how to switch <moved-to-phykit>`.

Extracts sequence entry from fasta file.

This function works similarly to the faidx function
in samtools, but does not require indexing the
sequence file.

.. code-block:: text

   biokit faidx <fasta> --entry <entry>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-e/\-\-entry*: entry name to be extracted from the input fasta file

File format converter
#####################
Function names: file_format_converter; format_converter; ffc |br|
Command line interface: bk_file_format_converter; bk_format_converter; bk_ffc

Converts a multiple sequence file from one format to another.

Acceptable file formats include FASTA, Clustal, MAF, Mauve,
Phylip, Phylip-sequential, Phylip-relaxed, and Stockholm.
Input and output file formats are specified with the
\-\-input_file_format and \-\-output_file_format arguments;
input and output files are specified with the \-\-input_file
and \-\-output_file arguments.

.. code-block:: text

   biokit file_format_converter --input_file <input_file> --input_file_format <input_file_format>  --output_file <output_file> --output_file_format <output_file_format>

Options: |br|
*-i/\-\-input_file*: input file name
*-iff/\-\-input_file_format*: input file format
*-o/\-\-output_file*: output file name
*-off/\-\-output_file_format*: output file format

GenBank to FASTA
################
Function names: genbank_to_fasta; gb2fa |br|
Command line interface: bk_genbank_to_fasta; bk_gb2fa

Extract sequences from GenBank flat files and write them as FASTA.

Without a feature type, the entire record sequence is written.
With a feature type (e.g., CDS, rRNA, tRNA, gene), each matching
feature is extracted as its own FASTA entry. Multiple feature types
can be specified as a comma-separated list. For CDS features, the
``--translate`` option outputs the protein translation instead of
the nucleotide sequence.

.. code-block:: text

   biokit genbank_to_fasta <genbank> [--feature_type <type>] [--translate] [--output <file>]

Options: |br|
*<genbank>*: first argument after function name should be a GenBank flat file |br|
*-t/\-\-feature_type*: optional feature type filter (e.g., CDS, rRNA, tRNA, gene); comma-separated for multiple |br|
*\-\-translate*: for CDS features, output protein translation instead of nucleotide |br|
*-o/\-\-output*: output file path (default: stdout)

K-mer frequency
###############
Function names: kmer_frequency; kmer_freq |br|
Command line interface: bk_kmer_frequency; bk_kmer_freq

Count all k-mers of a given size in sequences.

Broadly useful for genomic signatures, metagenomics binning prep,
and alignment-free sequence comparison. By default, counts are
aggregated across all sequences in the FASTA file. Use
``-v/--verbose`` to report per-sequence counts. K-mers containing
non-ACGT characters (e.g., N) are skipped. With ``--canonical``,
each k-mer and its reverse complement are collapsed into the
lexicographically smaller one.

.. code-block:: text

   biokit kmer_frequency <fasta> --kmer_size <int> [--canonical] [--verbose] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-k/\-\-kmer_size*: k-mer length (required) |br|
*\-\-canonical*: collapse each k-mer with its reverse complement |br|
*-v/\-\-verbose*: report per-sequence k-mer counts |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Find ORFs
#########
Function names: find_orfs; orfs |br|
Command line interface: bk_find_orfs; bk_orfs

Identify all open reading frames (ORFs) above a minimum length in
nucleotide sequences, searching all 6 reading frames (3 forward, 3
reverse). Reports one row per ORF with coordinates and lengths.

An ORF is defined as a run from an ATG start codon to the next in-frame
stop codon (or end of sequence if no stop is found). Positions are
1-based and inclusive; coordinates on the reverse strand are reported
in the original (forward-strand) coordinate system. ``length_aa``
excludes the stop codon.

With ``--extract``, outputs the ORF sequences as FASTA instead of a
tabular report. Combine with ``--protein`` to output protein
translations rather than nucleotide sequences.

.. code-block:: text

   biokit find_orfs <fasta> [--min_length <int>] [--translation_table <int>] [--extract] [--protein] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-m/\-\-min_length*: minimum ORF length in amino acids (default: 100) |br|
*-tt/\-\-translation_table*: NCBI genetic code table number (default: 1) |br|
*\-\-extract*: output ORF sequences as FASTA instead of a report |br|
*\-\-protein*: with ``--extract``, output protein translations instead of nucleotide sequences |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Homopolymer runs
################
Function names: homopolymer_runs; homopolymer |br|
Command line interface: bk_homopolymer_runs; bk_homopolymer

Find the longest homopolymer run per sequence in a FASTA file.

Relevant for nanopore/PacBio QC where homopolymer errors are
the dominant error mode. Default output reports one row per
sequence with the longest run length, base, and 1-based start
position. With ``--per-base``, reports the longest run length
for each of A, C, G, T per sequence.

.. code-block:: text

   biokit homopolymer_runs <fasta> [--per-base] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*\-\-per-base*: report the longest run for each of A, C, G, T per sequence |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Multiple line to single line FASTA
##################################
Function names: multiple_line_to_single_line_fasta; ml2sl |br|
Command line interface: bk_multiple_line_to_single_line_fasta; bk_ml2sl

Write each record as its FASTA ID and one line of sequence. Redirect
standard output to save the result. Use a different filename for the output.

.. code-block:: shell

   biokit multiple_line_to_single_line_fasta sequences.fa > unwrapped.fa

FASTA deduplication
###################
Function names: fasta_deduplication; dedup |br|
Command line interface: bk_fasta_deduplication; bk_dedup

Remove duplicate sequences from a multi-FASTA file.

Sequences are compared case-insensitively.
The first occurrence of each unique sequence is kept.

Output will have the suffix ".dedup.fa" unless
the user specifies a different output file name.

.. code-block:: text

   biokit fasta_deduplication <fasta> [--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-o/\-\-output*: optional argument to write the deduplicated fasta file to.
Default output has the same name as the input file with the suffix ".dedup.fa"
added to it.

Protein charge
##############
Function names: protein_charge; prot_charge |br|
Command line interface: bk_protein_charge; bk_prot_charge

Calculate the net charge of protein sequences at a given pH.

Uses BioPython's ProteinAnalysis to compute the charge
of each protein sequence in a FASTA file at the specified
pH (default 7.0).

.. code-block:: text

   biokit protein_charge <fasta> [--pH <pH_value>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a protein fasta file |br|
*-p/\-\-pH*: pH value at which to calculate charge. Default: 7.0 |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Protein properties
##################
Function names: protein_properties; prot_prop |br|
Command line interface: bk_protein_properties; bk_prot_prop

Compute per-sequence protein properties for a protein FASTA file:
molecular weight, isoelectric point (pI), GRAVY (Grand Average of
Hydropathy / hydrophobicity), aromaticity (relative frequency of
F, W, Y), and instability index.

Uses BioPython's ProtParam for the computations. Stop characters
(``*``) and gaps (``-``) are stripped before analysis. Sequences
containing other non-standard residues may produce null values
for some properties.

.. code-block:: text

   biokit protein_properties <fasta> [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a protein fasta file |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Restriction sites
#################
Function names: restriction_sites; re_sites |br|
Command line interface: bk_restriction_sites; bk_re_sites

Find restriction enzyme recognition sites in sequences.
Specify one or more enzymes and get cut positions and
fragment sizes for each sequence in a FASTA file.

Output columns (tab-separated):
seq_id, enzyme, num_sites, positions, fragment_sizes.

.. code-block:: text

   biokit restriction_sites <fasta> --enzymes <enzyme1,enzyme2,...>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-e/\-\-enzymes*: one or more restriction enzyme names, comma-separated
or specified multiple times (e.g., ``-e EcoRI,BamHI`` or ``-e EcoRI -e BamHI``)

Melting temperature
###################
Function names: melting_temperature; tm |br|
Command line interface: bk_melting_temperature; bk_tm

Calculate melting temperature (Tm) for nucleotide sequences
using nearest-neighbor thermodynamics. Designed for short
sequences such as primers and oligos.

.. code-block:: text

   biokit melting_temperature <fasta> [--na <mM>] [--oligo_conc <nM>] [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*\-\-na*: monovalent cation (Na+) concentration in mM. Default: 50 |br|
*\-\-oligo_conc*: oligo concentration in nM. Default: 250 |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Sample sequences
################
Function names: sample_sequences; sample_seqs |br|
Command line interface: bk_sample_sequences; bk_sample_seqs

Randomly draw N sequences (or a percentage) from a FASTA file
with an optional seed for reproducibility.

Sampling is without replacement. Use ``-n/--number`` for an
absolute count or ``-p/--percent`` for a percentage. If neither
is specified, 10 percent is drawn by default. Output is written
to stdout unless ``-o/--output`` is provided.

.. code-block:: text

   biokit sample_sequences <fasta> [--number <int>] [--percent <float>] [--seed <int>] [--output <file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file (or ``-`` for stdin) |br|
*-n/\-\-number*: absolute number of sequences to sample (mutually exclusive with ``--percent``) |br|
*-p/\-\-percent*: percentage of sequences to sample, 0-100 (default: 10) |br|
*-s/\-\-seed*: optional random seed for reproducible sampling |br|
*-o/\-\-output*: output file path (default: stdout)

Shuffle sequences
#################
Function names: shuffle_sequences; shuffle_seqs |br|
Command line interface: bk_shuffle_sequences; bk_shuffle_seqs

Randomly shuffle nucleotide or amino acid order within each
sequence while preserving composition. Useful for generating
null distributions in motif finding, structure prediction,
and statistical tests.

Output will have the suffix ".shuffled.fa" unless
the user specifies a different output file name.

.. code-block:: text

   biokit shuffle_sequences <fasta> [--output <output_file>] [--seed <seed>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-o/\-\-output*: optional argument to write the shuffled fasta file to.
Default output has the same name as the input file with the suffix ".shuffled.fa"
added to it. |br|
*-s/\-\-seed*: optional random seed for reproducible shuffling

Remove FASTA entry
##################
Function names: remove_fasta_entry |br|
Command line interface: bk_remove_fasta_entry

Remove FASTA entry from multi-FASTA file.

Output will have the suffix "pruned.fa" unless
the user specifies a different output file name.

.. code-block:: text

   biokit remove_fasta_entry <fasta> --entry <entry> [--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-e/\-\-entry*: entry name to be removed from the input fasta file |br|
*-o/\-\-output*: optional argument to write the renamed fasta file to.
Default output has the same name as the input file with the suffix "pruned.fa"
added to it.

Remove short sequences
######################
Function names: remove_short_sequences; remove_short_seqs |br|
Command line interface: bk_remove_short_sequences; bk_remove_short_seqs

Remove short sequences from a multi-FASTA file.

Short sequences are defined as having a length
less than 500. Users can specify their own threshold.
All sequences greater than the threshold will be
kept in the resulting file.

Output will have the suffix "long_seqs.fa" unless
the user specifies a different output file name.

.. code-block:: text

   biokit remove_short_sequences <fasta> --threshold <threshold> [--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-t/\-\-threshold*: threshold for short sequences. Sequences greater
than this value will be kept |br|
*-o/\-\-output*: optional argument to write the renamed fasta file to.
Default output has the same name as the input file with the suffix "long_seqs.fa"
added to it.

Rename FASTA entries
####################
Function names: rename_fasta_entries; rename_fasta |br|
Command line interface: bk_rename_fasta_entries; bk_rename_fasta

.. deprecated:: 1.5.0
   This command will be removed in BioKIT 2.0. Use ``phykit rename_fasta_entries``.
   See :ref:`how to switch <moved-to-phykit>`.

Renames FASTA entries.

Renaming fasta entries will follow the scheme of a tab-delimited
file wherein the first column is the current FASTA entry name and
the second column is the new FASTA entry name in the resulting
output FASTA file.

.. code-block:: text

   biokit rename_fasta_entries <fasta> --idmap <idmap> [--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-i/\-\-idmap*: identifier map of current FASTA names (col1) and desired FASTA names (col2) |br|
*-o/\-\-output*: optional argument to name the output file

Reorder by sequence length
##########################
Function names: reorder_by_sequence_length; reorder_by_seq_len |br|
Command line interface: bk_reorder_by_sequence_length; bk_reorder_by_seq_len

Reorder FASTA file entries from the longest entry
to the shortest entry.

.. code-block:: text

   biokit reorder_by_sequence_length <fasta> [--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-o/\-\-output*: optional argument to write the reordered fasta file to.
Default output has the same name as the input file with the suffix
".reordered.fa" added to it.

Sequence complement
###################
Function names: sequence_complement; seq_comp |br|
Command line interface: bk_sequence_complement; bk_seq_comp

Generates the sequence complement for all entries
in a multi-FASTA file. To generate a reverse sequence
complement, add the -r/--reverse argument.

.. code-block:: text

   biokit sequence_complement <fasta> [--reverse]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-r/\-\-reverse*: if used, the reverse complement sequence will be generated

Sequence length
###############
Function names: sequence_length; seq_len |br|
Command line interface: bk_sequence_length; bk_seq_len

Calculate sequence length of each FASTA entry.

.. code-block:: text

   biokit sequence_length <fasta> [--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Single line to multiple line FASTA
##################################
Function names: single_line_to_multiple_line_fasta; sl2ml |br|
Command line interface: bk_single_line_to_multiple_line_fasta; bk_sl2ml

Convert a single-line FASTA file to 60-character wrapped sequence lines.

.. code-block:: text

   biokit single_line_to_multiple_line_fasta <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|

.. |br| raw:: html

  <br/>
