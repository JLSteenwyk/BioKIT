.. _usage:

Command reference
=================

Choose a category to find commands for your input. Each entry lists the
command names, standalone executables, arguments, and options.

.. contents::
   :local:
   :depth: 1
   :backlinks: none

General usage
-------------

Calling functions
#################

.. code-block:: shell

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

Calculate the length of an alignment.

.. code-block:: shell

	biokit alignment_length <fasta>

Options: |br|
*<alignment>*: first argument after function name should be an alignment file

Alignment recoding
##################
Function names: alignment_recoding; aln_recoding; recode |br|
Command line interface: bk_alignment_recoding; bk_aln_recoding; bk_recode

Recode alignments using reduced character states.

Alignments can be recoded using established or
custom recoding schemes. Recoding schemes are
specified using the -c/--code argument. Custom
recoding schemes can be used and should be formatted
as a two column file wherein the first column is the
recoded character and the second column is the character
in the alignment.

.. code-block:: shell

	biokit alignment_recoding <fasta> [-c/--code <code>]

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

Summary statistics for an alignment. Reported
statistics include alignment length, number of taxa,
number of parsimony sites, number of variable sites,
number of constant sites, frequency of each character
(including gaps, which are considered to be '-' or '?').

.. code-block:: shell

	biokit alignment_summary <fasta> [-f/--format <tsv|json|yaml>]

Options: |br|
*<alignment>*: first argument after function name should be an alignment file |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Consensus sequence
##################
Function names: consensus_sequence; con_seq |br|
Command line interface: bk_consensus_sequence; bk_con_seq

Generates a consequence from a multiple sequence alignment file in FASTA format.

.. code-block:: shell

	biokit consensus_sequence <fasta> -t/--threshold <threshold> -ac/--ambiguous_character <ambiguous character>

Options: |br|
*<fasta>*: first argument after function name should be an alignment fasta file
*<threshold>*: threshold for how common a residue must be to be represented
*<ambiguous character>*: the ambiguity character to use. Default is 'N'

Constant sites
##############
Function names: constant_sites; con_sites |br|
Command line interface: bk_constant_sites; bk_con_sites

Calculate the number of constant sites in an alignment.

Constant sites are defined as a site in an
alignment with the same nucleotide or amino
acid sequence (excluding gaps) among all taxa.

.. code-block:: shell

	biokit constant_sites <fasta> [-v/\-\-verbose] [-f/--format <tsv|json|yaml>]

Options: |br|
*<alignment>*: first argument after function name should be an alignment file
*-v/\-\-verbose*: optional argument to print site-by-site categorization |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Parsimony informative sites
###########################
Function names: parsimony_informative_sites; pi_sites; pis |br|
Command line interface: bk_parsimony_informative_sites; bk_pi_sites; bk_pis

Calculate the number of parsimony informative
sites in an alignment.

Parsimony informative sites are defined as a
site in an alignment with at least two nucleotides
or amino acids that occur at least twice.

.. code-block:: shell

	biokit parsimony_informative_sites <fasta> [-v/\-\-verbose] [-f/--format <tsv|json|yaml>]

Options: |br|
*<alignment>*: first argument after function name should be an alignment file |br|
*-v/\-\-verbose*: optional argument to print site-by-site categorization |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Position specific score matrix
##############################
Function names: position_specific_score_matrix; pssm |br|
Command line interface: bk_position_specific_score_matrix; bk_pssm

Generates a position specific score matrix for an alignment.

.. code-block:: shell

	biokit position_specific_score_matrix <fasta> [-ac/--ambiguous_character <ambiguous character>]

Options: |br|
*<fasta>*: first argument after function name should be an alignment fasta file
*<ambiguous character>*: the ambiguity character to use. Default is 'N'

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

.. code-block:: shell

	biokit transition_transversion_ratio <fasta> [-v/--verbose] [-f/--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a nucleotide alignment fasta file |br|
*-v/\-\-verbose*: emit per-site classification instead of summary counts |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Variable sites
##############
Function names: variable_sites; var_sites; vs |br|
Command line interface: bk_variable_sites; bk_var_sites; bk_vs

Calculate the number of variable sites in an
alignment.

Variable sites are defined as a site in an
alignment with at least two nucleotide or amino
acid characters among all taxa.

.. code-block:: shell

	biokit variable_sites <fasta> [-v/\-\-verbose] [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit gc_content_first_position <fasta> [-v/--verbose]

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

.. code-block:: shell

   biokit gc_content_second_position <fasta> [-v/--verbose]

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

.. code-block:: shell

   biokit gc_content_third_position <fasta> [-v/--verbose]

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

.. code-block:: shell

   biokit gc_content_four_fold_degenerate_sites <fasta> [-tt/--translation_table <code>] [-v/--verbose]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-tt/\-\-translation_table*: code for the translation table to be used. Default: 1 (standard code) |br|
*-v/\-\-verbose*: optional argument to print the GC content of each fasta entry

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

.. code-block:: shell

   biokit codon_usage <fasta> [-g/--per-gene] [-tt/--translation_table <code>] [-f/--format <tsv|json|yaml>]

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
0 fit mutation bias alone; larger positive ratios suggest that other
factors, such as selection, also shape codon usage.
``--ratio-plot`` saves a histogram of the ENC ratio.

.. code-block:: shell

   biokit effective_number_of_codons <fasta> [-tt/--translation_table <code>] [-v/--verbose] [-p/--plot] [-o/--output <file>] [-r/--ratio] [--ratio-plot [<file>]] [-f/--format <tsv|json|yaml>]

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

CAI ranges from 0 to 1; a value near 1 means the query gene's
codon usage closely matches the reference (often interpreted as
high expression potential). Sequences whose length is not
divisible by 3 are skipped. Single-codon families (Met, Trp
under the standard code) and stop codons do not contribute. A
pseudocount of 0.5 is added to reference codons with zero
observations so that CAI remains defined for query genes that
contain them.

.. code-block:: shell

   biokit codon_adaptation_index <fasta> -r/--reference <reference_fasta> [-tt/--translation_table <code>] [-v/--verbose] [-f/--format <tsv|json|yaml>]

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

Generate a neutrality plot: per-gene GC12 vs. GC3 with linear
regression.

The regression slope is a classical codon usage diagnostic.
A slope near 1 indicates that codon usage is largely driven
by mutation (similar pressure on all three codon positions),
while a slope near 0 indicates that GC12 is constrained by
selection while GC3 drifts.

Default output is the regression summary (slope, intercept,
r-squared, n). With ``-v/--verbose``, the per-gene GC12 and
GC3 values are also included. With ``-p/--plot``, a scatter
plot with the regression line is saved as a PNG.

.. code-block:: shell

   biokit neutrality_plot <fasta> [-v/--verbose] [-p/--plot] [-o/--output <file>] [-f/--format <tsv|json|yaml>]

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
positions of four-fold degenerate codons. Without mutation or
selection biases between the two DNA strands, both values are 0.5.
Deviations from 0.5 indicate that mutation bias, selection, or both
shape codon usage. PR2 plots are often read alongside the neutrality
plot and the ENC vs. GC3s plot.

Default output is the mean AT-bias and GC-bias across genes and the
number of genes scored. With ``-v/--verbose``, per-gene values and the
number of four-fold degenerate sites are also included. Genes without
both A/T and G/C at four-fold degenerate sites are listed but not
scored. With ``-p/--plot``, a scatter of AT-bias against GC-bias is
saved as a PNG.

.. code-block:: shell

   biokit parity_rule_2_plot <fasta> [-tt/--translation_table <code>] [-v/--verbose] [-p/--plot] [-o/--output <file>] [-f/--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a CDS fasta file |br|
*-tt/\-\-translation_table*: code for the translation table to be used. Default: 1 (standard code) |br|
*-v/\-\-verbose*: include per-gene AT-bias, GC-bias, and four-fold degenerate site counts |br|
*-p/\-\-plot*: generate a scatter plot of AT-bias against GC-bias (saved as PNG) |br|
*-o/\-\-output*: output file path for the plot (default: pr2_plot.png) |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Gene-wise relative synonymous codon usage (gRSCU)
#################################################
Function names: gene_wise_relative_synonymous_codon_usage; gene_wise_rscu; gw_rscu; grscu |br|
Command line interface: bk_gene_wise_relative_synonymous_codon_usage; bk_gene_wise_rscu; bk_gw_rscu; bk_grscu

Calculate gene-wise relative synonymous codon usage (gRSCU).

Codon usage bias examines biases for codon usage of
a particular gene. We adapted RSCU to be applied to
individual genes rather than only codons. Specifically,
gRSCU is the mean (or median) RSCU value observed
in a particular gene. This provides insight into how
codon usage bias influences codon usage for a particular
gene. This function also outputs the standard deviation
of RSCU values for a given gene.

The output is col 1: the gene identifier; col 2: the
gRSCU based on the mean RSCU value observed in a gene;
col 3: the gRSCU based on the median RSCU value observed
in a gene; and the col 4: the standard deviation of
RSCU values observed in a gene.

Custom genetic codes can be used as input and should
be formatted with the codon in the first column and the
resulting amino acid in the second column.

.. code-block:: shell

   biokit gene_wise_relative_synonymous_codon_usage <fasta>
   [-tt/--translation_table <code>] [-f/--format <tsv|json|yaml>]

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
codons for the same amino acids are used equally.

Custom genetic codes can be used as input and should
be formatted with the codon in the first column and the
resulting amino acid in the second column.

.. code-block:: shell

   biokit relative_synonymous_codon_usage <fasta>
   [-tt/--translation_table <code>] [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit translate_sequence <fasta> [-tt/--translation_table <code> -o/--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-tt/\-\-translation_table*: optional argument of the code for the translation
table to be used. Default: 1, which is the standard code.
*-o/\-\-output*: optional argument to write the translated fasta file to.
Default output has the same name as the input file with the suffix ".translated.fa" added
to it.

FASTQ file functions
--------------------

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

.. code-block:: shell

   biokit fastq_read_lengths <fastq> [-v/--verbose] [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit fastq_to_fasta <fastq> [-o/--output <file>]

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

.. code-block:: shell

   biokit subset_pe_fastq_reads <fastq1> <fastq2> [-p/--percent <percent> -s/--seed <seed> -o/--output_file <output_file>]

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

.. code-block:: shell

   biokit subset_se_fastq_reads <fastq> [-p/--percent <percent> -s/--seed <seed> -o/--output_file <output_file>]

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

Output file has the suffix "_adapter_removed.fq"
or can be named by the user with the
output_file argument.

.. code-block:: shell

   biokit trim_pe_adapters_fastq <fastq1> <fastq2> [-a/--adapters TruSeq2-PE -l/--length 20]
   [-f/--format <tsv|json|yaml>]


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

.. code-block:: shell

   biokit trim_pe_fastq <fastq1> <fastq2> [-m/--minimum 20 -l/--length 20]
   [-f/--format <tsv|json|yaml>]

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

Output file has the suffix "_adapter_removed.fq"
or can be named by the user with the
output_file argument.

.. code-block:: shell

   biokit trim_se_adapters_fastq <fastq> [-a/--adapters TruSeq2-SE -l/--length 20]
   [-f/--format <tsv|json|yaml>]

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

Quality trim single-end FASTQ data.

FASTQ data will be trimmed according to
quality score and length of the reads.
Users can specify quality and length
thresholds. Output file has the suffix
"_trimmed.fq" or can be named by the user
with the output_file argument.

.. code-block:: shell

   biokit trim_se_fastq <fastq> [-m/--minimum 20 -l/--length 20]
   [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit assembly_curve <fasta> [-p/--plot] [-o/--output <file>]
   [-f/--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-p/\-\-plot*: optional flag to generate a PNG plot of the assembly curve |br|
*-o/\-\-output*: output file path for the plot (default: assembly_curve.png) |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

GC content
##########
Function names: gc_content; gc |br|
Command line interface: bk_gc_content; bk_gc

Calculate GC content of a fasta file.

GC content is the fraction of bases that are
either guanines or cytosines. To obtain
GC content per FASTA entry, use the verbose
option.

.. code-block:: shell

   biokit gc_content <fasta> [-v/--verbose] [-f/--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-v/\-\-verbose*: optional argument to print the GC content of each fasta entry |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Genome assembly metrics
#######################
Function names: genome_assembly_metrics; assembly_metrics |br|
Command line interface: bk_genome_assembly_metrics; bk_assembly_metrics

Calculate L50, L90, N50, N90, GC content, assembly size,
number of scaffolds, number and sum length
of large scaffolds, frequency of A, T, C, and G.

L50: The smallest number of contigs whose length sum makes up half of the genome size. |br|
L90: The smallest number of contigs whose length sum makes up 90% of the genome size. |br|
N50: The sequence length of the shortest contig at half of the genome size. |br|
N90: The sequence length of the shortest contig at 90% of the genome size. |br|
GC content: The fraction of bases that are either guanines or cytosines. |br|
Assembly size: The sum length of all contigs in an assembly. |br|
Number of scaffolds: The total number of scaffolds in an assembly. |br|
Number of large scaffolds: The total number of scaffolds that are greater than the threshold for small scaffolds. |br|
Sum length of large scaffolds: The sum length of all large scaffolds. |br|
Frequency of A: The number of occurrences of A corrected by assembly size. |br|
Frequency of T: The number of occurrences of T corrected by assembly size. |br|
Frequency of C: The number of occurrences of C corrected by assembly size. |br|
Frequency of G: The number of occurrences of G corrected by assembly size.

.. code-block:: shell

   biokit genome_assembly_metrics <fasta> [-t/--threshold <int>] [-f/--format <tsv|json|yaml>]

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

L50 is the smallest number of contigs whose length sum
makes up half of the genome size.

.. code-block:: shell

   biokit l50 <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

L90
###
Function names: l90 |br|
Command line interface: bk_l90

Calculates L90 for a genome assembly.

L90 is the smallest number of contigs whose length sum
makes up 90% of the genome size.

.. code-block:: shell

   biokit l90 <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

Longest scaffold
################
Function names: longest_scaffold; longest_scaff; longest_contig; longest_cont |br|
Command line interface: bk_longest_scaffold; bk_longest_scaff; bk_longest_contig; bk_longest_cont

Determine the length of the longest scaffold in a genome assembly.

.. code-block:: shell

   biokit longest_scaffold <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

N50
###
Function names: n50 |br|
Command line interface: bk_n50

Calculates N50 for a genome assembly.

N50 is the sequence length of the shortest contig at 50% of the genome size.

.. code-block:: shell

   biokit n50 <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file

N90
###
Function names: n90 |br|
Command line interface: bk_n90

Calculates N90 for a genome assembly.

N90 is the sequence length of the shortest contig at 90% of the genome size.

.. code-block:: shell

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

.. code-block:: shell

   biokit number_of_large_scaffolds <fasta> [-t/--threshold <int>]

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

.. code-block:: shell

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

.. code-block:: shell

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

.. code-block:: shell

   biokit character_frequency <fasta> [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit dinucleotide_odds <fasta> [-v/--verbose] [-f/--format <tsv|json|yaml>]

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

Get FASTA entry (faidx)
#######################
Function names: faidx; get_entry; ge |br|
Command line interface: bk_faidx; bk_get_entry; bk_ge

Extracts sequence entry from fasta file.

This function works similarly to the faidx function
in samtools, but does not require indexing the
sequence file.

.. code-block:: shell

   biokit faidx <fasta> -e/--entry <entry>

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

.. code-block:: shell

   biokit file_format_converter -i/--input_file <input_file> -iff/--input_file_format <input_file_format>  -o/--output_file <output_file> -off/--output_file_format <output_file_format>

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

.. code-block:: shell

   biokit genbank_to_fasta <genbank> [-t/--feature_type <type>] [--translate] [-o/--output <file>]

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

.. code-block:: shell

   biokit kmer_frequency <fasta> -k/--kmer_size <int> [--canonical] [-v/--verbose] [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit find_orfs <fasta> [-m/--min_length <int>] [-tt/--translation_table <int>] [--extract] [--protein] [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit homopolymer_runs <fasta> [--per-base] [-f/--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*\-\-per-base*: report the longest run for each of A, C, G, T per sequence |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Multiple line to single line FASTA
##################################
Function names: multiple_line_to_single_line_fasta; ml2sl |br|
Command line interface: bk_multiple_line_to_single_line_fasta; bk_ml2sl

Converts FASTA files with multiple lines
per sequence to a FASTA file with the sequence
represented on one line.

.. code-block:: shell

   biokit multiple_line_to_single_line_fasta <fasta> [-o/--output <output_file>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-o/\-\-output*: optional argument to name the output file

FASTA deduplication
###################
Function names: fasta_deduplication; dedup |br|
Command line interface: bk_fasta_deduplication; bk_dedup

Remove duplicate sequences from a multi-FASTA file.

Sequences are compared case-insensitively.
The first occurrence of each unique sequence is kept.

Output will have the suffix ".dedup.fa" unless
the user specifies a different output file name.

.. code-block:: shell

   biokit fasta_deduplication <fasta> [-o/--output <output_file>]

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

.. code-block:: shell

   biokit protein_charge <fasta> [-p/--pH <pH_value>] [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit protein_properties <fasta> [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit restriction_sites <fasta> -e/--enzymes <enzyme1,enzyme2,...>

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

.. code-block:: shell

   biokit melting_temperature <fasta> [--na <mM>] [--oligo_conc <nM>] [-f/--format <tsv|json|yaml>]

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

.. code-block:: shell

   biokit sample_sequences <fasta> [-n/--number <int>] [-p/--percent <float>] [-s/--seed <int>] [-o/--output <file>]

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

.. code-block:: shell

   biokit shuffle_sequences <fasta> [-o/--output <output_file>] [-s/--seed <seed>]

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

.. code-block:: shell

   biokit remove_fasta_entry <fasta> -e/--entry <entry> [-o/--output <output_file>]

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

.. code-block:: shell

   biokit remove_short_sequences <fasta> -t/--threshold <threshold> [-o/--output <output_file>]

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

Renames FASTA entries.

Renaming fasta entries will follow the scheme of a tab-delimited
file wherein the first column is the current FASTA entry name and
the second column is the new FASTA entry name in the resulting
output FASTA file.

.. code-block:: shell

   biokit rename_fasta_entries <fasta> -i/--idmap <idmap> [-o/--output <output_file>]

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

.. code-block:: shell

   biokit reorder_by_sequence_length <fasta> [-o/--output <output_file>]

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

.. code-block:: shell

   biokit sequence_complement <fasta> [-r/--reverse]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-r/\-\-reverse*: if used, the reverse complement sequence will be generated

Sequence length
###############
Function names: sequence_length; seq_len |br|
Command line interface: bk_sequence_length; bk_seq_len

Calculate sequence length of each FASTA entry.

.. code-block:: shell

   biokit sequence_length <fasta> [-f/--format <tsv|json|yaml>]

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|
*-f/\-\-format*: output format (tsv, json, yaml). Default: tsv

Single line to multiple line FASTA
##################################
Function names: single_line_to_multiple_line_fasta; sl2ml |br|
Command line interface: bk_single_line_to_multiple_line_fasta; bk_sl2ml

Convert a single-line FASTA file to 60-character wrapped sequence lines.

.. code-block:: shell

   biokit single_line_to_multiple_line_fasta <fasta>

Options: |br|
*<fasta>*: first argument after function name should be a fasta file |br|

.. |br| raw:: html

  <br/>
