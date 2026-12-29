.. _change_log:


Change log
==========

Major changes to BioKIT are summarized here.

Unreleased
----------

- Faster codon counting and gRSCU summaries, with the same results.
  ``grscu`` and ``codon_profile`` gain the most.

1.5.0
-----

BioKIT 1.5.0 introduces nine comparative commands and extends ``grscu``.
No additional runtime dependencies are required. The
:doc:`comparison tutorial </tutorials/codon-comparisons>` contains sample
files and runnable commands.

- ``codon_matrix`` returns counts, RSCU or amino acid composition for
  each sample. Its long form includes family totals.
- ``codon_report`` audits the input. ``codon_profile`` keeps each gene
  with its reference, QC flags, counts, GC fractions, gRSCU and ENC.
  ``grscu --reference`` and ``codon_profile --reference`` accept a
  separate CDS pool.
- ``codon_contrast`` compares two sets of genes within samples.
  ``codon_usage_distance`` and ``ortholog_codon_usage`` compare samples
  or genes in supplied groups, with coverage and copy counts.
- ``codon_entropy`` summarizes synonymous diversity and degeneracy.
  ``codon_correspondence`` ordinates sense counts overall or within amino
  acids. ``enc_prime`` estimates composition-adjusted ENC using a table of
  background nucleotide frequencies.

Migrating codon workflows
^^^^^^^^^^^^^^^^^^^^^^^^^^

Existing single-file invocations retain their output conventions. To
adopt the new commands, prepare a TSV with ``sample_id``, ``fasta`` and
``genetic_code``. Keep files with differing codon assignments in separate
manifests. The new commands expect unique sample IDs and unique FASTA IDs
within each file. All nine have a ``bk_`` executable and support TSV, JSON
and YAML.

- When replacing loops over ``rscu``, join on sample and codon. The
  historical command sorts by value. The new matrix sorts by ID and
  codon. Undefined RSCU now appears as ``NA`` or structured ``null``
  in the matrix. A zero in an observed family remains zero.
- Replace positional joins of ``gc3 -v``, ``enc -v`` and ``grscu`` with
  ``codon_profile``. Compare ``gc3_all`` with the first command,
  ``gc3_sense`` with the second, and ``gc3s`` with ``enc --ratio``.
  Check denominators and flags, especially when no observations qualify.
- Adding ``--reference`` to ``grscu`` opts into a header, additional
  coverage columns, retained missing records and gene ID ordering.
  Otherwise its original four-column TSV remains unchanged.

Planned changes for 2.0
^^^^^^^^^^^^^^^^^^^^^^^^

Seven commands that PhyKIT also provides are deprecated and will be
removed in BioKIT 2.0: ``alignment_length``, ``alignment_recoding``, ``faidx``,
``gc_content``, ``parsimony_informative_sites``, ``rename_fasta_entries`` and
``variable_sites``. Their results are unchanged, but each now prints a notice to
standard error. See :ref:`how to switch to PhyKIT <moved-to-phykit>`.

Earlier releases
----------------

*1.4.3* speeds up eight alignment commands without changing their
options or output formats. ``alignment_summary``, ``constant_sites``,
``variable_sites``, ``parsimony_informative_sites``, ``consensus_sequence``
and ``position_specific_score_matrix`` count characters in blocks.
``transition_transversion_ratio`` calculates pair counts from base
frequencies, and ``alignment_recoding`` translates entire rows at once.
The largest gains occur on large alignments. Small files may show
little change because Python startup accounts for much of the runtime.

*1.4.2* Alignment site counts now ignore missing nucleotide N
and retain protein N as asparagine. Use ``--sequence-type protein`` when
a protein alignment contains only DNA-compatible letters. Gaps, question
marks, stop symbols and X are excluded from site classifications.
GC content uses called bases and pools every FASTA record. Verbose GC
output preserves repeated IDs and input order. With no called bases,
standalone and assembly GC return ``NA`` in text or ``null`` in JSON and YAML.

*1.4.1* corrects the classification of alignment sites. After excluding
``-`` and ``?``, columns with two or more distinct characters are variable,
including singleton changes. Columns with one distinct character are
constant. Parsimony-informative sites still require two distinct characters
observed at least twice each. On the :doc:`tutorial alignment
</tutorials/alignment>`, variable sites change from 517 to 555 and constant
sites from 107 to 69. The parsimony-informative count stays at 517.

FASTQ trimming and subsetting append the output suffix for input filenames
without a FASTQ extension. FASTQ file writers check for overlapping input
and output paths before writing, including paired reads and linked files.
The documentation build now tests tutorial outputs on pull requests.

*1.4.0*: Added :ref:`nucleotide skew <nucleotide-skew-command>` (alias
``nt_skew``) to report AT and GC skew per DNA FASTA record, with optional
base counts and TSV, JSON, or YAML output. Removed the unused ``cython``
runtime dependency. Fixed ``biokit version`` to display the same version
information as ``biokit v``.

*1.3.1*: ``effective_number_of_codons`` now follows Wright (1990) and
matches codonW. Amino acids seen once no longer count as fully biased, a
missing three-fold class (Ile) is filled with the mean of the two- and
four-fold classes, and ENC is reported as None when any other class is
missing. ENC is capped at the number of sense codons in the translation
table. The ENC plot now uses GC3s, as in Wright's expected curve. ENC values
differ from earlier releases for most genes.
Piping output into a command that stops reading early, such as ``head``, no
longer prints a ``BrokenPipeError`` traceback.

*1.3.0*: Added ``codon_usage`` (alias: ``cu``), a codon usage table with
counts, frequency per thousand codons, fraction within each amino acid, and RSCU,
pooled or per gene (``-g/--per-gene``). Added ``parity_rule_2_plot`` (aliases:
``pr2``, ``pr2_plot``) for parity rule 2 analysis at four-fold degenerate sites.
``effective_number_of_codons`` gains ``-r/--ratio``, which adds GC3s, the expected
ENC, and the ENC ratio, and ``--ratio-plot``, which saves a histogram of the ratio.

*1.2.0*: BioKIT now requires Python 3.12 or newer and is tested on Python 3.12–3.15.
1.1.24 was not published to PyPI, so this release also brings
``transition_transversion_ratio`` (alias: ``ti_tv``) to PyPI.

*1.1.24*: Added ``transition_transversion_ratio`` (alias: ``ti_tv``) command
to calculate the transition/transversion ratio from a nucleotide
alignment. Counts pairwise substitutions across all alignment columns;
columns containing any gap or ``?`` are skipped. With ``-v/--verbose``,
prints per-site classification (transition, transversion, constant, gap)
where a site is labeled ``transversion`` if any pairwise transversion is
present.

*1.1.23*: Added ``codon_adaptation_index`` (alias: ``cai``) command to
compute Sharp & Li's (1987) CAI for each coding sequence using a
user-supplied reference set of highly expressed CDS (e.g. ribosomal
proteins). Relative adaptiveness values (w_i) are derived from the
reference; each query gene is scored as the geometric mean of w_i
across its synonymous codons. CAI ranges from 0 to 1. A pseudocount
of 0.5 is added to reference codons with zero observations.

*1.1.22*: Added ``effective_number_of_codons`` (alias: ``enc``) command to
compute Wright's (1990) effective number of codons for each coding
sequence. ENC ranges from 20 (extreme bias) to 61 (no bias). Sequences
whose length is not divisible by 3 are skipped. Reuses the existing
translation table machinery (29 built-in tables plus custom). With
``-v/--verbose`` adds per-gene GC3; with ``-p/--plot`` saves an ENC
vs. GC3 scatter plus the expected curve under mutation-only bias as PNG.

*1.1.21*: Added ``protein_properties`` (alias: ``prot_prop``) command to
report per-sequence protein properties for a protein FASTA: length,
molecular weight, isoelectric point (pI), GRAVY (Grand Average of
Hydropathy), aromaticity, and instability index. Uses BioPython's
ProtParam for the computations. Stop characters and gaps are stripped
before analysis.

*1.1.20*: Added ``dinucleotide_odds`` (alias: ``dno``) command to compute
observed/expected (O/E) ratios for all 16 dinucleotides in a FASTA file.
CpG O/E is heavily used in methylation studies and viral genomics — CpG
suppression is a hallmark of vertebrate-adapted viruses. With
``-v/--verbose``, reports per-sequence ratios instead of aggregated.

*1.1.19*: Added ``neutrality_plot`` command for GC12 vs. GC3 regression
analysis of coding sequences. The regression slope is a classical codon
usage diagnostic — a slope near 1 indicates that codon usage is largely
mutation-driven, while a slope near 0 indicates that GC12 is constrained
by selection while GC3 drifts. Reports slope, intercept, r-squared, and
n; with ``-v/--verbose`` includes per-gene GC12 and GC3 values; with
``-p/--plot`` saves a scatter plot with the regression line as PNG.

*1.1.18*: Added ``sample_sequences`` (alias: ``sample_seqs``) command to
randomly draw N sequences (``-n/--number``) or a percentage
(``-p/--percent``, default 10%) from a FASTA file without replacement.
Supports reproducible sampling via ``-s/--seed`` and optional output
file via ``-o/--output``.

*1.1.17*: Added ``find_orfs`` (alias: ``orfs``) command to identify all open
reading frames above a minimum length in nucleotide sequences, searching
all 6 reading frames (3 forward, 3 reverse). Reports id, frame, start,
stop, and length in nucleotides and amino acids. With ``--extract``,
outputs the ORF sequences as FASTA; with ``--protein``, outputs protein
translations instead of nucleotides. Supports custom genetic codes via
``-tt/--translation_table``.

*1.1.16*: Added ``kmer_frequency`` (alias: ``kmer_freq``) command to count
all k-mers of a given size in sequences. Useful for genomic signatures,
metagenomics binning prep, and alignment-free sequence comparison.
Supports ``--canonical`` to collapse each k-mer with its reverse complement
and ``-v/--verbose`` for per-sequence counts. K-mers containing non-ACGT
characters are skipped.

*1.1.15*: Added ``homopolymer_runs`` (alias: ``homopolymer``) command to
find the longest homopolymer run per sequence in a FASTA file. Reports
length, base, and 1-based start position. Relevant for nanopore/PacBio
QC where homopolymer errors are the dominant error mode. Use
``--per-base`` to report the longest run for each of A, C, G, T.

*1.1.14*: Added ``fastq_to_fasta`` (alias: ``fq2fa``) command to convert
FASTQ files to FASTA by stripping quality scores. Supports stdin input
via ``-`` and optional output file via ``-o/--output``.

*1.1.13*: Added ``genbank_to_fasta`` (alias: ``gb2fa``) command to extract
sequences from GenBank flat files. Optionally filters by feature type
(e.g., CDS, rRNA, tRNA, gene) via ``-t/--feature_type`` and can output
protein translations for CDS features via ``--translate``.

*1.1.12*: Added ``assembly_curve`` (alias: ``asm_curve``) command to output
cumulative length vs. contig rank (sorted by descending length). Supports
optional plotting via ``-p/--plot`` to generate a PNG assembly curve figure.

*1.1.11*: Added ``melting_temperature`` (alias: ``tm``) command to calculate melting
temperature of nucleotide sequences using nearest-neighbor thermodynamics. Supports
custom Na+ and oligo concentrations.

*1.1.10*: Added ``shuffle_sequences`` (alias: ``shuffle_seqs``) command to randomly
shuffle nucleotide or amino acid order within each sequence while preserving
composition. Supports reproducible shuffling via ``-s/--seed``.

*1.1.9*: Added ``restriction_sites`` (alias: ``re_sites``) command to find restriction
enzyme recognition sites in sequences. Reports cut positions and fragment sizes
for one or more enzymes per sequence. Uses BioPython's Restriction module.

*1.1.8*: Added ``gc_content_four_fold_degenerate_sites`` (alias: ``gc4``) command to
calculate GC content at four-fold degenerate sites in coding sequences. Supports
custom translation tables via ``-tt`` and per-sequence output via ``-v``.

*1.1.7*: Added ``protein_charge`` (alias: ``prot_charge``) command to calculate the
net charge of protein sequences at a given pH (default 7.0). Uses BioPython's
ProteinAnalysis for the calculation. Supports tsv, json, and yaml output.

*1.1.6*: Added ``fasta_deduplication`` (alias: ``dedup``) command to remove duplicate
sequences from multi-FASTA files. Sequences are compared case-insensitively
and the first occurrence of each unique sequence is kept.

*1.1.5*: Updated dependency pinning to fix installation failures and moved supported
Python versions to 3.11, 3.12, and 3.13 only.

*1.1.4*: Added structured output support (tsv/json/yaml) to additional commands and
expanded integration coverage with output format consistency and CLI output
contract tests.

*1.1.3*: Fixed bug in RSCU calculations

*1.1.0*: Added Dayhoff-9, -12, -15, and -18 recoding schemes

*1.0.1*: Added "X" as a gap character during alignment recoding

*0.1.0*: Functions that remove adapters from FASTQ files (trim_se_adapters_fastq
and trim_pe_adapters_fastq) are now part of BioKIT. Note, these identify
exact matches of adapters.

Parsimony informative sites, constant sites, and variable sites functions
now have a verbose option that allows users to examine the characterization
of each site in an alignment.

The name gw-RSCU has been shortened to gRSCU.

*0.0.9*: Functions that look at codons (e.g., RSCU and gw-RSCU) now can account for ambiguous codons.
For example, codons that have ambiguous characters like the codon "CNN." These codons
are skipped during analysis of RSCU and gw-RSCU.
