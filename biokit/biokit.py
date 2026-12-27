#!/usr/bin/env python

import os
import sys
import textwrap
import importlib
from .version import __version__

from argparse import (
    ArgumentParser,
    SUPPRESS,
    RawDescriptionHelpFormatter,
)

PARSER_KWARGS = {
    "add_help": True,
    "usage": SUPPRESS,
    "formatter_class": RawDescriptionHelpFormatter,
}


def _run_service(service_module, service_class, args):
    module = importlib.import_module(f".services.{service_module}", package=__package__)
    service = getattr(module, service_class)
    try:
        service(args).run()
    except BrokenPipeError:
        # The reader closed the pipe early (e.g. ``biokit enc cds.fa | head``).
        # Point stdout at devnull so the flush at exit does not raise again.
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
        sys.exit(1)


def _comparative_parser(command, description):
    parser = ArgumentParser(
        prog=f"biokit {command}", description=description, allow_abbrev=False,
        epilog=f"Also available as bk_{command}.",
    )
    parser.add_argument("--manifest", required=True, metavar="TSV",
                        help="table with sample_id, fasta and genetic_code columns. "
                             "Relative paths start at the manifest directory.")
    parser.add_argument("-f", "--format", choices=("tsv", "json", "yaml"), default="tsv",
                        help="output format (default: tsv)")
    return parser


def _family_options(parser, distance=False):
    parser.add_argument("--min-family", type=int, default=1, metavar="N",
                        help="minimum family count on each side to compare (default: 1)")
    if distance:
        parser.add_argument("--weight", choices=("equal", "coverage"), default="equal",
                            help="equal family weights or harmonic mean of the two counts (default: equal)")


def _run_comparison(parser, argv, command, service):
    from csv import Error as TabularError

    args = parser.parse_args(argv)
    if getattr(args, "min_family", 1) < 1:
        parser.error("--min-family must be positive")
    try:
        _run_service(f"coding_sequences.{command}", service, args)
    except (ValueError, OSError, EOFError, TabularError) as error:
        parser.error(str(error))


def _notify_moved_to_phykit(command):
    """Print a removal notice to stderr, so that results on stdout stay unchanged."""
    sys.stderr.write(
        f"Notice: 'biokit {command}' will be removed in BioKIT 2.0. "
        f"Use 'phykit {command}' instead (PhyKIT 2.14.0 or newer). "
        "See https://jlsteenwyk.com/BioKIT/other_software/\n"
    )


help_header = fr"""
                 ____  _       _  _______ _______
                |  _ \(_)     | |/ /_   _|__   __|
                | |_) |_  ___ | ' /  | |    | |
                |  _ <| |/ _ \|  <   | |    | |
                | |_) | | (_) | . \ _| |_   | |
                |____/|_|\___/|_|\_\_____|  |_|

                Version: {__version__}
                Citation: Steenwyk et al. 2022, GENETICS. DOI: 10.1093/genetics/iyac079
                https://academic.oup.com/genetics/article/221/3/iyac079/6583183

"""  # noqa

translation_table_codes = f"""
                Codes for which translation table to use
                =====================================================
                1. The Standard Code
                2. The Vertebrate Mitochondrial Code
                3. The Yeast Mitochondrial Code
                4. The Mold, Protozoan, and Coelenterate Mitochondrial
                   Code and the Mycoplasma/Spiroplasma Code
                5. The Invertebrate Mitochondrial Code
                6. The Ciliate, Dasycladacean and Hexamita Nuclear Code
                9. The Echinoderm and Flatworm Mitochondrial Code
                10. The Euplotid Nuclear Code
                11. The Bacterial, Archaeal and Plant Plastid Code
                12. The Alternative Yeast Nuclear Code
                13. The Ascidian Mitochondrial Code
                14. The Alternative Flatworm Mitochondrial Code
                16. Chlorophycean Mitochondrial Code
                21. Trematode Mitochondrial Code
                22. Scenedesmus obliquus Mitochondrial Code
                23. Thraustochytrium Mitochondrial Code
                24. Rhabdopleuridae Mitochondrial Code
                25. Candidate Division SR1 and Gracilibacteria Code
                26. Pachysolen tannophilus Nuclear Code
                27. Karyorelict Nuclear Code
                28. Condylostoma Nuclear Code
                29. Mesodinium Nuclear Code
                30. Peritrich Nuclear Code
                31. Blastocrithidia Nuclear Code
                33. Cephalodiscidae Mitochondrial UAA-Tyr Code
                50. CUG-Ala Code

                More information about genetic codes can be obtained from NCBI:
                https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes.
                The only codon table not described by NCBI is 50, CUG-Ala wherein CUG encodes
                for alanine.
"""  # noqa

adapters_available = f"""
                Adapters available
                =====================================================
                NexteraPE-PE
                TruSeq2-PE
                TruSeq2-SE
                TruSeq3-PE-2
                TruSeq3-PE
                TruSeq3-SE
"""  # noqa


class Biokit(object):
    # Reuse module-level banner to avoid duplicated and inconsistent citation text.
    help_header = help_header

    def __init__(self):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {self.help_header}

                BioKIT is a broadly applicable command-line toolkit for bioinformatics research.

                Usage: biokit <command> [optional command arguments]

                Command specific help messages can be viewed by adding a
                -h/--help argument after the command. For example, to see the
                help message for the command 'get_entry', execute
                "biokit get_entry -h" or "biokit get_entry --help".

                Lastly, each function comes with aliases to save the user some
                key strokes. For example, to get the help message for the 'get_entry'
                function, you can type "biokit ge -h". All aliases are specified
                in parentheses after the long form of the function name.

                Commands for alignments
                =======================
                alignment_length (alias: aln_len)
                    - calculates the length of an alignment

                alignment_recoding (alias: aln_recoding, recode)
                    - recode alignments using reduced character schemes

                alignment_summary (alias: aln_summary)
                    - calculate summary statistics for an alignment

                consensus_sequence (alias: con_seq)
                    - create a consensus sequence from an alignment

                constant_sites (alias: con_sites)
                    - calculate the number of constant sites in an alignment

                parsimony_informative_sites (alias: pi_sites, pis)
                    - calculate the number of parsimony informative sites in an alignment

                position_specific_score_matrix (alias: pssm)
                    - create a position specific score matrix for an alignment

                transition_transversion_ratio (alias: ti_tv)
                    - calculate the transition/transversion ratio
                      from a nucleotide alignment

                variable_sites (alias: var_sites, vs)
                    - calculate the number of variable sites in an alignment

                Commands for coding sequences
                =============================
                gc_content_first_position (alias: gc1)
                    - calculate the GC content of the first position
                      among coding sequences

                gc_content_second_position (alias: gc2)
                    - calculate the GC content of the second position
                      among coding sequences

                gc_content_third_position (alias: gc3)
                    - calculate the GC content of the third position
                      among coding sequences

                gc_content_four_fold_degenerate_sites (alias: gc4)
                    - calculate the GC content of four-fold degenerate
                      sites among coding sequences

                codon_matrix
                    - compare observed counts or RSCU across samples

                codon_profile
                    - summarize gene composition, gRSCU, ENC and data quality

                codon_contrast
                    - compare two labeled gene sets within each sample

                codon_usage_distance
                    - compare synonymous codon fractions between samples

                ortholog_codon_usage
                    - compare codon frequencies within supplied orthogroups

                codon_entropy
                    - measure diversity within each sense family and report degeneracy

                codon_report
                    - audit CDS boundaries, reading frames and usable coverage

                codon_correspondence
                    - ordinate sample and sense codon counts within amino acids or overall

                enc_prime
                    - estimate composition-adjusted ENC against declared base frequencies

                codon_usage (alias: cu)
                    - codon usage table with counts, frequency per
                      thousand, fraction, and RSCU, pooled or per gene

                effective_number_of_codons (alias: enc)
                    - Wright's (1990) ENC for each coding sequence,
                      optionally with the ENC ratio

                codon_adaptation_index (alias: cai)
                    - Sharp & Li (1987) CAI for each coding sequence
                      using a user-provided reference set

                neutrality_plot
                    - GC12 vs. GC3 regression to diagnose mutation
                      vs. selection pressure on codon usage

                parity_rule_2_plot (alias: pr2, pr2_plot)
                    - parity rule 2 (PR2) analysis of A/T and G/C
                      balance at four-fold degenerate sites

                gene_wise_relative_synonymous_codon_usage (alias: gene_wise_rscu; gw_rscu; grscu)
                    - calculates relative synonymous codon usage
                      that has been adapted for single genes to
                      assess codon usage bias on individual genes

                relative_synonymous_codon_usage (alias: rscu)
                    - calculate relative synonymous codon usage
                      to evaluate potential codon usage biases

                translate_sequence (alias: translate_seq, trans_seq)
                    - translate coding sequences to amino acids

                Commands for fastq files
                ========================
                fastq_read_lengths (alias: fastq_read_lens)
                    - determine the lengths of fastq reads

                fastq_to_fasta (alias: fq2fa)
                    - convert FASTQ to FASTA, stripping quality scores

                subset_pe_fastq_reads (alias: subset_pe_fastq)
                    - subset paired-end fastq reads and
                      maintain pairing information

                subset_se_fastq_reads (alias: subset_se_fastq)
                    - subset single-end fastq reads

                trim_pe_adapters_fastq
                    - trim adapters from paired-end fastq reads

                trim_pe_fastq
                    - quality trim paired-end fastq reads
                      and maintain pairing information

                trim_se_adapters_fastq
                    - trim adapters from single-end fastq reads

                trim_se_fastq
                    - quality trim single-end fastq reads

                Commands for genomes
                ====================
                assembly_curve (alias: asm_curve)
                    - output cumulative length vs. contig rank curve

                gc_content (alias: gc)
                    - calculate the GC content of a FASTA file

                genome_assembly_metrics (alias: assembly_metrics)
                    - calculate various genome assembly metrics

                l50
                    - calculate the L50 of a genome assembly

                l90
                    - calculate the L90 of a genome assembly

                longest_scaffold (alias: longest_scaff, longest_contig, longest_cont)
                    - determine the length of the longest
                      scaffold of a genome assembly

                n50
                    - calculate the N50 of a genome assembly

                n90
                    - calculate the N90 of a genome assembly

                number_of_scaffolds (alias: num_of_scaffolds, number_of_contigs, num_of_cont)
                    - calculate the number of scaffolds in a
                      genome assembly

                number_of_large_scaffolds (alias: num_of_lrg_scaffolds, number_of_large_contigs, num_of_lrg_cont)
                    - calculate the number of large scaffolds

                sum_of_scaffold_lengths (alias: sum_of_contig_lengths)
                    - calculate sum of scaffold/contig lengths

                Commands for sequence files
                ===========================
                character_frequency (alias: char_freq)
                    - determine the frequency of all observed characters

                dinucleotide_odds (alias: dno)
                    - observed/expected ratios for all 16 dinucleotides

                nucleotide_skew (alias: nt_skew)
                    - measure AT and GC skew per DNA sequence

                faidx (alias: get_entry; ge)
                    - extract query fasta entry from multi-fasta file

                file_format_converter (alias: format_converter; ffc)
                    - convert a multiple sequence file from one format
                      to another

                genbank_to_fasta (alias: gb2fa)
                    - extract sequences from GenBank flat files,
                      optionally filtering by feature type

                homopolymer_runs (alias: homopolymer)
                    - find the longest homopolymer run per sequence

                kmer_frequency (alias: kmer_freq)
                    - count all k-mers of a given size in sequences

                find_orfs (alias: orfs)
                    - identify open reading frames across all 6 frames

                multiple_line_to_single_line_fasta (alias: ml2sl)
                    - reformats sequences that occur on multiple
                      lines to be represented in a single line

                remove_short_sequences (alias: remove_short_seqs)
                    - remove short sequences from a FASTA file

                fasta_deduplication (alias: dedup)
                    - remove duplicate sequences from a FASTA file

                melting_temperature (alias: tm)
                    - calculate melting temperature of nucleotide sequences

                protein_charge (alias: prot_charge)
                    - calculate the net charge of protein sequences at a given pH

                protein_properties (alias: prot_prop)
                    - molecular weight, pI, GRAVY, aromaticity,
                      instability index per protein sequence

                remove_fasta_entry
                    - remove entry in a FASTA file

                rename_fasta_entries (alias: rename_fasta)
                    - rename entries in a FASTA file

                restriction_sites (alias: re_sites)
                    - find restriction enzyme recognition sites in sequences

                sample_sequences (alias: sample_seqs)
                    - randomly sample N or % of sequences from a FASTA file

                shuffle_sequences (alias: shuffle_seqs)
                    - randomly shuffle sequences while preserving composition

                reorder_by_sequence_length (alias: reorder_by_seq_len)
                    - reorder sequences from longest to shortest in a FASTA file

                sequence_complement (alias: seq_comp)
                    - generate the complementary sequence for an alignment

                sequence_length (alias: seq_len)
                    - calculate the length of each FASTA entry

                single_line_to_multiple_line_fasta (alias: sl2ml)
                    - reformats sequences so that there are 60
                      characters per sequence line
                """  # noqa
            ),
        )
        parser.add_argument("command", help=SUPPRESS)
        args = parser.parse_args(sys.argv[1:2])

        # if command is part of the possible commands (i.e., the long form
        # commands, run). Otherwise, assume it is an alias and look to the
        # run_alias function
        try:
            if hasattr(self, args.command):
                getattr(self, args.command)(sys.argv[2:])
            else:
                self.run_alias(args.command, sys.argv[2:], parser)
        except NameError as e:
            print(e)
            sys.exit()

    # aliases # noqa
    def run_alias(self, command, argv, parser):
        if command == "v":
            return self.version()

        alias_to_handler = {
            "aln_len": self.alignment_length,
            "aln_recoding": self.alignment_recoding,
            "recode": self.alignment_recoding,
            "aln_summary": self.alignment_summary,
            "con_seq": self.consensus_sequence,
            "con_sites": self.constant_sites,
            "parsimony_informative_sites": self.parsimony_informative_sites,
            "pi_sites": self.parsimony_informative_sites,
            "pis": self.parsimony_informative_sites,
            "pssm": self.position_specific_score_matrix,
            "ti_tv": self.transition_transversion_ratio,
            "var_sites": self.variable_sites,
            "vs": self.variable_sites,
            "gc1": self.gc_content_first_position,
            "gc2": self.gc_content_second_position,
            "gc3": self.gc_content_third_position,
            "gc4": self.gc_content_four_fold_degenerate_sites,
            "cu": self.codon_usage,
            "enc": self.effective_number_of_codons,
            "pr2": self.parity_rule_2_plot,
            "pr2_plot": self.parity_rule_2_plot,
            "cai": self.codon_adaptation_index,
            "gene_wise_rscu": self.gene_wise_relative_synonymous_codon_usage,
            "gw_rscu": self.gene_wise_relative_synonymous_codon_usage,
            "grscu": self.gene_wise_relative_synonymous_codon_usage,
            "rscu": self.relative_synonymous_codon_usage,
            "translate_seq": self.translate_sequence,
            "trans_seq": self.translate_sequence,
            "fastq_read_lens": self.fastq_read_lengths,
            "fq2fa": self.fastq_to_fasta,
            "subset_pe_fastq": self.subset_pe_fastq_reads,
            "subset_se_fastq": self.subset_se_fastq_reads,
            "trim_pe_adapters_fastq_reads": self.trim_pe_adapters_fastq,
            "trim_pe_fastq_reads": self.trim_pe_fastq,
            "trim_se_adapters_fastq_reads": self.trim_se_adapters_fastq,
            "trim_se_fastq_reads": self.trim_se_fastq,
            "gc": self.gc_content,
            "asm_curve": self.assembly_curve,
            "assembly_metrics": self.genome_assembly_metrics,
            "longest_scaff": self.longest_scaffold,
            "longest_contig": self.longest_scaffold,
            "longest_cont": self.longest_scaffold,
            "num_of_lrg_scaffolds": self.number_of_large_scaffolds,
            "number_of_large_contigs": self.number_of_large_scaffolds,
            "num_of_lrg_cont": self.number_of_large_scaffolds,
            "num_of_scaffolds": self.number_of_scaffolds,
            "number_of_contigs": self.number_of_scaffolds,
            "num_of_cont": self.number_of_scaffolds,
            "sum_of_contig_lengths": self.sum_of_scaffold_lengths,
            "char_freq": self.character_frequency,
            "nt_skew": self.nucleotide_skew,
            "dno": self.dinucleotide_odds,
            "get_entry": self.faidx,
            "ge": self.faidx,
            "format_converter": self.file_format_converter,
            "ffc": self.file_format_converter,
            "gb2fa": self.genbank_to_fasta,
            "homopolymer": self.homopolymer_runs,
            "kmer_freq": self.kmer_frequency,
            "orfs": self.find_orfs,
            "ml2sl": self.multiple_line_to_single_line_fasta,
            "dedup": self.fasta_deduplication,
            "tm": self.melting_temperature,
            "prot_charge": self.protein_charge,
            "prot_prop": self.protein_properties,
            "remove_short_seqs": self.remove_short_sequences,
            "rename_fasta": self.rename_fasta_entries,
            "re_sites": self.restriction_sites,
            "sample_seqs": self.sample_sequences,
            "shuffle_seqs": self.shuffle_sequences,
            "reorder_by_seq_len": self.reorder_by_sequence_length,
            "seq_comp": self.sequence_complement,
            "seq_len": self.sequence_length,
            "sl2ml": self.single_line_to_multiple_line_fasta,
        }

        handler = alias_to_handler.get(command)
        if handler is not None:
            return handler(argv)

        print("Invalid command option. See help for a complete list of commands and aliases.")
        parser.print_help()
        sys.exit(1)

    # print version
    def version(self, argv=None):
        print(
            textwrap.dedent(
                f"""\
            {self.help_header}
            """
            )
        )

    # alignment functions
    @staticmethod
    def alignment_length(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate the length of an alignment.

                This command will be removed in BioKIT 2.0.
                Use "phykit alignment_length" instead.

                Aliases:
                  alignment_length, aln_len
                Command line interfaces:
                  bk_alignment_length, bk_aln_len

                Usage:
                biokit alignment_length <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _notify_moved_to_phykit("alignment_length")
        _run_service("alignment.alignment_length", "AlignmentLength", args)

    @staticmethod
    def alignment_recoding(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Recode alignments using reduced character states.

                Alignments can be recoded using established or
                custom recoding schemes. Recoding schemes are
                specified using the -c/--code argument. Custom
                recoding schemes can be used and should be formatted
                as a two column file wherein the first column is the
                recoded character and the second column is the character
                in the alignment.

                This command will be removed in BioKIT 2.0.
                Use "phykit alignment_recoding" instead.

                Aliases:
                  alignment_recoding, aln_recoding, recode
                Command line interfaces:
                  bk_alignment_recoding, bk_aln_recoding, bk_recode

                Usage:
                biokit alignment_recoding <fasta> -c/--code <code>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -c/--code                   recoding scheme to use

                Codes for which recoding scheme to use
                =====================================================
                RY-nucleotide
                    R = purines (i.e., A and G)
                    Y = pyrimidines (i.e., T and C)

                SandR-6
                    0 = A, P, S, and T
                    1 = D, E, N, and G
                    2 = Q, K, and R
                    3 = M, I, V, and L
                    4 = W and C
                    5 = F, Y, and H

                KGB-6
                    0 = A, G, P, and S
                    1 = D, E, N, Q, H, K, R, and T
                    2 = M, I, and L
                    3 = W
                    4 = F and Y
                    5 = C and V

                Dayhoff-6
                    0 = A, G, P, S, and T
                    1 = D, E, N, and Q
                    2 = H, K, and R
                    3 = I, L, M, and V
                    4 = F, W, and Y
                    5 = C

                Dayhoff-9
                    0 = D, E, H, N, and Q
                    1 = I, L, M, and V
                    2 = F and Y
                    3 = A, S, and T
                    4 = K and R
                    5 = G
                    6 = P
                    7 = C
                    8 = W

                Dayhoff-12
                    0 = D, E, and Q
                    1 = M, L, I, and V
                    2 = F and Y
                    3 = K, H, and R
                    4 = G
                    5 = A
                    6 = P
                    7 = S
                    8 = T
                    9 = N
                    A = W
                    B = C

                Dayhoff-15
                    0 = D, E, and Q
                    1 = M and L
                    2 = I and V
                    3 = F and Y
                    4 = G
                    5 = A
                    6 = P
                    7 = S
                    8 = T
                    9 = N
                    A = K
                    B = H
                    C = R
                    D = W
                    E = C

                Dayhoff-18
                    0 = F and Y
                    1 = M and L
                    2 = I
                    3 = V
                    4 = G
                    5 = A
                    6 = P
                    7 = S
                    8 = T
                    9 = D
                    A = E
                    B = Q
                    C = N
                    D = K
                    E = H
                    F = R
                    G = W
                    H = C
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-c", "--code", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _notify_moved_to_phykit("alignment_recoding")
        _run_service("alignment.alignment_recoding", "AlignmentRecoding", args)

    @staticmethod
    def alignment_summary(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Report alignment length, number of taxa, and counts of
                parsimony-informative, variable, and constant sites.
                Character frequencies include missing symbols and gaps.

                Site counts ignore "-", "?", "*", and "X". They also ignore
                nucleotide N and retain protein N as asparagine.

                Aliases:
                  alignment_summary, aln_summary
                Command line interfaces:
                  bk_alignment_summary, bk_aln_summary

                Usage:
                biokit alignment_summary <fasta> [-f/--format <tsv|json|yaml>]
                [--sequence-type <auto|dna|protein>]

                Options
                =====================================================
                --sequence-type             auto detects the alignment alphabet (default).
                                            Set protein to retain N in short protein
                                            alignments with DNA-compatible letters.

                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        parser.add_argument("--sequence-type", choices=("auto", "dna", "protein"), default="auto", help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("alignment.alignment_summary", "AlignmentSummary", args)

    @staticmethod
    def consensus_sequence(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Generates a consequence from a multiple sequence alignment
                file in FASTA format.

                Aliases:
                  consensus_sequence, con_seq
                Command line interfaces:
                  bk_consensus_sequence, bk_con_seq

                Usage:
                biokit consensus_sequence <fasta> [-t/--threshold <threshold>
                -ac/--ambiguous_character <ambiguous character>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -t/--threshold              threshold for how common
                                            a residue must be to be
                                            represented

                -ac/--ambiguous_character   the ambiguity character to
                                            use. Default is 'N'
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-t", "--threshold", type=str, help=SUPPRESS)
        parser.add_argument("-ac", "--ambiguous_character", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("alignment.consensus_sequence", "ConsensusSequence", args)

    @staticmethod
    def constant_sites(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate the number of constant sites in an
                alignment.

                A constant site has exactly one distinct observed character.
                Classifications ignore case.

                Ignore "-", "?", "*", and "X". Also ignore N in nucleotide
                alignments. N represents asparagine in protein alignments.

                Aliases:
                  constant_sites, con_sites
                Command line interfaces:
                  bk_constant_sites, bk_con_sites

                Usage:
                biokit constant_sites <fasta> [-v/--verbose]
                [-f/--format <tsv|json|yaml>]
                [--sequence-type <auto|dna|protein>]

                Options
                =====================================================
                --sequence-type             auto detects the alignment alphabet (default).
                                            Set protein to retain N in short protein
                                            alignments with DNA-compatible letters.

                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v/--verbose                optional argument to print
                                            site-by-site categorization

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-v", "--verbose", action="store_true", required=False, help=SUPPRESS)
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        parser.add_argument("--sequence-type", choices=("auto", "dna", "protein"), default="auto", help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("alignment.constant_sites", "ConstantSites", args)

    @staticmethod
    def parsimony_informative_sites(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate the number of parsimony informative
                sites in an alignment.

                Parsimony informative sites are defined as a
                site in an alignment with at least two nucleotides
                or amino acids that occur at least twice.

                To obtain site-by-site summary of an alignment,
                use the -v/--verbose option.

                Ignore "-", "?", "*", and "X". Also ignore N in nucleotide
                alignments. N represents asparagine in protein alignments.

                This command will be removed in BioKIT 2.0.
                Use "phykit parsimony_informative_sites" instead.

                Aliases:
                  parsimony_informative_sites, pi_sites, pis
                Command line interfaces:
                  bk_parsimony_informative_sites, bk_pi_sites, bk_pis

                Usage:
                biokit parsimony_informative_sites <fasta> [-v/--verbose]
                [-f/--format <tsv|json|yaml>]
                [--sequence-type <auto|dna|protein>]

                Options
                =====================================================
                --sequence-type             auto detects the alignment alphabet (default).
                                            Set protein to retain N in short protein
                                            alignments with DNA-compatible letters.

                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v/--verbose                optional argument to print
                                            site-by-site categorization

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-v", "--verbose", action="store_true", required=False, help=SUPPRESS)
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        parser.add_argument("--sequence-type", choices=("auto", "dna", "protein"), default="auto", help=SUPPRESS)
        args = parser.parse_args(argv)
        _notify_moved_to_phykit("parsimony_informative_sites")
        _run_service("alignment.parsimony_informative_sites", "ParsimonyInformativeSites", args)

    @staticmethod
    def position_specific_score_matrix(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Generates a position specific score matrix for an alignment.

                Aliases:
                  position_specific_score_matrix, pssm
                Command line interfaces:
                  bk_position_specific_score_matrix, bk_pssm

                Usage:
                biokit position_specific_score_matrix <fasta>
                [-ac/--ambiguous_character <ambiguous character>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -ac/--ambiguous_character   the ambiguity character to
                                            use. Default is 'N'
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-ac", "--ambiguous_character", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("alignment.position_specific_score_matrix", "PositionSpecificScoreMatrix", args)

    @staticmethod
    def transition_transversion_ratio(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate the transition/transversion ratio (Ti/Tv)
                from a nucleotide alignment.

                Transitions are purine<->purine (A<->G) or
                pyrimidine<->pyrimidine (C<->T) substitutions.
                All other substitutions are transversions. Pairwise
                substitutions are counted across all alignment
                columns; columns containing any gap or '?' are
                skipped entirely.

                Default output (tsv):
                  transitions\\ttransversions\\tratio

                With -v/--verbose, prints one row per alignment column
                with a per-site classification (transition,
                transversion, constant, gap). A site is labeled
                'transversion' if any pairwise transversion is
                present, even when transitions are also present.

                Aliases:
                  transition_transversion_ratio, ti_tv
                Command line interfaces:
                  bk_transition_transversion_ratio, bk_ti_tv

                Usage:
                biokit transition_transversion_ratio <fasta>
                [-v/--verbose] [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a nucleotide alignment
                                            in FASTA format

                -v, --verbose               emit per-site
                                            classification instead of
                                            the summary counts

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service(
            "alignment.transition_transversion_ratio",
            "TransitionTransversionRatio",
            args,
        )

    @staticmethod
    def variable_sites(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate the number of variable sites in an
                alignment.

                A variable site has at least two distinct observed characters,
                including singleton changes. Classifications ignore case.

                Ignore "-", "?", "*", and "X". Also ignore N in nucleotide
                alignments. N represents asparagine in protein alignments.

                This command will be removed in BioKIT 2.0.
                Use "phykit variable_sites" instead.

                Aliases:
                  variable_sites, var_sites, vs
                Command line interfaces:
                  bk_variable_sites, bk_var_sites, bk_vs

                Usage:
                biokit variable_sites <fasta> [-v/--verbose]
                [-f/--format <tsv|json|yaml>]
                [--sequence-type <auto|dna|protein>]

                Options
                =====================================================
                --sequence-type             auto detects the alignment alphabet (default).
                                            Set protein to retain N in short protein
                                            alignments with DNA-compatible letters.

                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v/--verbose                optional argument to print
                                            site-by-site categorization

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-v", "--verbose", action="store_true", required=False, help=SUPPRESS)
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        parser.add_argument("--sequence-type", choices=("auto", "dna", "protein"), default="auto", help=SUPPRESS)
        args = parser.parse_args(argv)
        _notify_moved_to_phykit("variable_sites")
        _run_service("alignment.variable_sites", "VariableSites", args)

    # coding sequence functions
    @staticmethod
    def gc_content_first_position(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate GC content of the first codon position.
                The input must be the coding sequence of a gene or
                genes. All genes are assumed to have sequence lengths
                divisible by three.

                Aliases:
                  gc_content_first_position, gc1
                Command line interfaces:
                  bk_gc_content_first_position, bk_gc1

                Usage:
                biokit gc_content_first_position <fasta> [-v/--verbose]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v, --verbose               optional argument to print
                                            the GC content of each fasta
                                            entry
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("coding_sequences.gc_content_first_position", "GCContentFirstPosition", args)

    @staticmethod
    def gc_content_second_position(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate GC content of the second codon position.
                The input must be the coding sequence of a gene or
                genes. All genes are assumed to have sequence lengths
                divisible by three.

                Aliases:
                  gc_content_second_position, gc2
                Command line interfaces:
                  bk_gc_content_second_position, bk_gc2

                Usage:
                biokit gc_content_second_position <fasta> [-v/--verbose]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v, --verbose               optional argument to print
                                            the GC content of each fasta
                                            entry
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("coding_sequences.gc_content_second_position", "GCContentSecondPosition", args)

    @staticmethod
    def gc_content_third_position(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate GC content of the third codon position.
                The input must be the coding sequence of a gene or
                genes. All genes are assumed to have sequence lengths
                divisible by three.

                Aliases:
                  gc_content_third_position, gc3
                Command line interfaces:
                  bk_gc_content_third_position, bk_gc3

                Usage:
                biokit gc_content_third_position <fasta> [-v/--verbose]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v, --verbose               optional argument to print
                                            the GC content of each fasta
                                            entry
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("coding_sequences.gc_content_third_position", "GCContentThirdPosition", args)

    @staticmethod
    def gc_content_four_fold_degenerate_sites(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate GC content of four-fold degenerate sites.
                Four-fold degenerate sites are the third codon position
                of codons where any nucleotide substitution is synonymous.
                The input must be the coding sequence of a gene or
                genes. All genes are assumed to have sequence lengths
                divisible by three.

                Aliases:
                  gc_content_four_fold_degenerate_sites, gc4
                Command line interfaces:
                  bk_gc_content_four_fold_degenerate_sites, bk_gc4

                Usage:
                biokit gc_content_four_fold_degenerate_sites <fasta>
                [-tt/--translation_table <code>] [-v/--verbose]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -tt/--translation_table     Code for the translation table
                                            to be used. Default: 1, which
                                            is the standard code.

                -v, --verbose               optional argument to print
                                            the GC content of each fasta
                                            entry

                {translation_table_codes}
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service(
            "coding_sequences.gc_content_four_fold_degenerate_sites",
            "GCContentFourFoldDegenerateSites",
            args,
        )

    @staticmethod
    def codon_matrix(argv):
        parser = _comparative_parser(
            "codon_matrix", "Compare samples in stable RNA codon order. Undefined RSCU is NA in TSV "
            "and null in JSON or YAML. Each sample must use the same codon assignments.",
        )
        modes = parser.add_mutually_exclusive_group()
        modes.add_argument("--metric", choices=("rscu", "count", "aa-count", "aa-fraction"), default="rscu",
                           help="codon RSCU (default) or count, or amino acid count or fraction among sense codons")
        modes.add_argument("--long", action="store_true",
                           help="one row per sample and codon with counts, family totals and RSCU")
        _run_comparison(parser, argv, "codon_matrix", "CodonMatrix")

    @staticmethod
    def codon_profile(argv):
        parser = _comparative_parser(
            "codon_profile", "Report GC by position, gRSCU, ENC, denominators and flags for every CDS. "
            "Gene keys combine sample ID and the first word of the FASTA header.",
        )
        parser.add_argument("--groups", metavar="TSV",
                            help="optional table with sample_id, gene_id and group. Unassigned genes are retained.")
        parser.add_argument("-r", "--reference", metavar="FASTA",
                            help="use this same CDS collection for every sample (default: each sample's own pool)")
        parser.add_argument("--summary", action="store_true",
                            help="gene counts, valid counts, medians and quartiles per sample, group and metric")
        _run_comparison(parser, argv, "codon_profile", "CodonProfile")

    @staticmethod
    def codon_contrast(argv):
        parser = _comparative_parser(
            "codon_contrast", "Report within-family codon fractions and left minus right differences "
            "for two gene groups in each sample. Counts are pooled across genes per group.",
        )
        parser.add_argument("--groups", required=True, metavar="TSV", help="sample_id, gene_id and group columns")
        parser.add_argument("--left", required=True, help="first group label")
        parser.add_argument("--right", required=True, help="second group label")
        _family_options(parser)
        _run_comparison(parser, argv, "codon_contrast", "CodonContrast")

    @staticmethod
    def codon_usage_distance(argv):
        parser = _comparative_parser(
            "codon_usage_distance", "For each pair, take the square root of the weighted mean "
            "Jensen-Shannon divergence (bits) across shared synonymous families.",
        )
        _family_options(parser, distance=True)
        _run_comparison(parser, argv, "codon_usage_distance", "CodonUsageDistance")

    @staticmethod
    def ortholog_codon_usage(argv):
        parser = _comparative_parser(
            "ortholog_codon_usage", "Report family-conditioned codon usage distances by orthogroup "
            "and sample pair. Missing members and excluded paralogs have no distance.",
        )
        parser.add_argument("--orthogroups", required=True, metavar="TSV",
                            help="assignments with sample_id, gene_id and orthogroup columns")
        parser.add_argument("--paralogs", choices=("exclude", "pool"), default="exclude",
                            help="exclude comparisons with multiple copies or pool counts (default: exclude)")
        _family_options(parser, distance=True)
        _run_comparison(parser, argv, "ortholog_codon_usage", "OrthologCodonUsage")

    @staticmethod
    def codon_entropy(argv):
        parser = _comparative_parser(
            "codon_entropy", "Measure pooled Shannon entropy (bits) and normalized entropy per amino acid. "
            "Singleton families and insufficient observations have no diversity score.",
        )
        parser.add_argument("--min-family", type=int, default=1, metavar="N",
                            help="minimum amino acid count to score (default: 1)")
        _run_comparison(parser, argv, "codon_entropy", "CodonEntropy")

    @staticmethod
    def codon_report(argv):
        parser = _comparative_parser(
            "codon_report", "Report sample-level input checksums, CDS validation and usable counts. "
            "The checks assume complete coding sequences. No sequences are modified.",
        )
        parser.add_argument("--per-gene", action="store_true",
                            help="report boundary triplets and completeness checks per input record")
        _run_comparison(parser, argv, "codon_report", "CodonReport")

    @staticmethod
    def codon_correspondence(argv):
        parser = _comparative_parser(
            "codon_correspondence", "Report sample and codon principal coordinates from pooled sense counts. "
            "The default removes the between-amino-acid component of inertia.",
        )
        parser.add_argument("--analysis", choices=("within", "ordinary"), default="within",
                            help="within-amino-acid (default) or ordinary correspondence analysis")
        parser.add_argument("--axes", type=int, default=2, metavar="N",
                            help="maximum number of positive-inertia axes (default: 2)")
        _run_comparison(parser, argv, "codon_correspondence", "CodonCorrespondence")

    @staticmethod
    def enc_prime(argv):
        parser = _comparative_parser(
            "enc_prime", "Estimate Novembre's composition-adjusted effective number of codons. "
            "A family needs six observations. Imputed classes are reported.",
        )
        parser.add_argument("--backgrounds", required=True, metavar="TSV",
                            help="sample_id, A, C, G, T with positive base counts or frequencies per sample")
        parser.add_argument("--pooled", action="store_true", help="pool genes within each sample")
        _run_comparison(parser, argv, "enc_prime", "EncPrime")

    @staticmethod
    def codon_usage(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Create a codon usage table. For each codon, report
                the encoded amino acid, the count, the frequency per
                thousand codons, the fraction of the amino acid's
                codons that it accounts for, and its relative
                synonymous codon usage (RSCU).

                By default, counts are pooled across all sequences.
                With -g/--per-gene, a table is reported for each
                sequence, with the gene identifier in the first
                column.

                Sequences whose length is not divisible by 3 are
                skipped, as are codons with ambiguous characters.
                Stop codons are reported with the amino acid "*".
                Custom genetic codes can be used as input and should
                be formatted with the codon in the first column and the
                resulting amino acid in the second column.

                Aliases:
                  codon_usage, cu
                Command line interfaces:
                  bk_codon_usage, bk_cu

                Usage:
                biokit codon_usage <fasta> [-g/--per-gene]
                [-tt/--translation_table <code>]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a CDS fasta file

                -g, --per-gene              report a codon usage table
                                            for each sequence

                -tt/--translation_table     Code for the translation table
                                            to be used. Default: 1, which
                                            is the standard code.

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv

                {translation_table_codes}
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-g", "--per-gene", "--per_gene", dest="per_gene",
            action="store_true", required=False, help=SUPPRESS,
        )
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("coding_sequences.codon_usage", "CodonUsage", args)

    @staticmethod
    def effective_number_of_codons(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate Wright's (1990) effective number of codons
                (ENC) for each coding sequence. ENC ranges from 20
                (extreme bias — one codon per amino acid) to 61
                (no bias — synonymous codons used equally).
                Sequences whose length is not divisible by 3 are
                skipped. Stop codons are not counted. ENC follows
                Wright (1990) and codonW: amino acids seen fewer
                than twice are left out, a missing Ile class takes
                the mean of the two- and four-fold classes, and
                ENC is None if any other class is missing.

                Default output is one row per gene with
                gene_id and ENC. With -v/--verbose, GC3 is also
                included. With -p/--plot, a scatter of ENC vs.
                GC3s per gene plus the expected curve under
                mutation-only bias is saved as a PNG.

                With -r/--ratio, three columns are added: GC3s (GC
                content at third positions of synonymous codons),
                the expected ENC under mutation-only bias given
                GC3s, and the ENC ratio, (expected - observed) /
                expected. Ratios near 0 fit mutation bias alone;
                larger positive ratios suggest additional factors,
                such as selection, shaping codon usage.
                --ratio-plot saves a histogram of the ENC ratio.

                Aliases:
                  effective_number_of_codons, enc
                Command line interfaces:
                  bk_effective_number_of_codons, bk_enc

                Usage:
                biokit effective_number_of_codons <fasta>
                [-tt/--translation_table <code>]
                [-v/--verbose] [-p/--plot] [-o/--output <file>]
                [-r/--ratio] [--ratio-plot [<file>]]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a CDS fasta file

                -tt, --translation_table    code for the translation
                                            table (default: 1, standard
                                            code). See "biokit translate_sequence -h"
                                            for the list of supported codes.

                -v, --verbose               include per-gene GC3 column
                                            alongside ENC

                -p, --plot                  generate a scatter of ENC
                                            vs. GC3s per gene with the
                                            expected curve under
                                            mutation-only bias
                                            (saved as PNG)

                -o, --output                output file path for the
                                            plot (default: enc_plot.png)

                -r, --ratio                 add GC3s, expected ENC, and
                                            ENC ratio columns

                --ratio-plot [<file>]       save a histogram of the ENC
                                            ratio (default:
                                            enc_ratio_plot.png); implies
                                            -r/--ratio

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-p", "--plot", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-o", "--output", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        parser.add_argument(
            "-r", "--ratio", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "--ratio-plot", "--ratio_plot", dest="ratio_plot", nargs="?",
            const="enc_ratio_plot.png", default=None, required=False, help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service(
            "coding_sequences.effective_number_of_codons",
            "EffectiveNumberOfCodons",
            args,
        )

    @staticmethod
    def codon_adaptation_index(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate Sharp & Li's (1987) Codon Adaptation Index
                (CAI) for each coding sequence. Relative adaptiveness
                values (w_i) are derived from a user-supplied
                reference set of highly expressed coding sequences
                (typically ribosomal proteins). Each query gene is
                scored as the geometric mean of w_i across its
                synonymous codons.

                CAI ranges from 0 to 1, where 1 indicates that the
                gene's codon usage perfectly matches the reference.
                Sequences whose length is not divisible by 3 are
                skipped. Single-codon families (e.g. Met, Trp under
                the standard code) and stop codons do not contribute.

                A pseudocount of 0.5 is added to reference codons
                with zero observations to avoid log(0) and to keep
                CAI defined for query genes containing such codons.

                Aliases:
                  codon_adaptation_index, cai
                Command line interfaces:
                  bk_codon_adaptation_index, bk_cai

                Usage:
                biokit codon_adaptation_index <fasta>
                -r/--reference <reference_fasta>
                [-tt/--translation_table <code>]
                [-v/--verbose] [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a query CDS fasta file

                -r, --reference             FASTA of reference highly
                                            expressed coding sequences
                                            (required)

                -tt, --translation_table    code for the translation
                                            table (default: 1, standard
                                            code). See "biokit translate_sequence -h"
                                            for the list of supported codes.

                -v, --verbose               include the number of
                                            scored codons per gene

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-r", "--reference", type=str, required=True, help=SUPPRESS
        )
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service(
            "coding_sequences.codon_adaptation_index",
            "CodonAdaptationIndex",
            args,
        )

    @staticmethod
    def neutrality_plot(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Generate a neutrality plot: per-gene GC12 vs. GC3
                with linear regression. The regression slope is a
                classical codon usage diagnostic — a slope near 1
                indicates that codon usage is largely driven by
                mutation (similar pressure on all positions), while
                a slope near 0 indicates that GC12 is constrained by
                selection while GC3 drifts.

                Default output is the regression summary (slope,
                intercept, r-squared, n). With -v/--verbose, the
                per-gene GC12 and GC3 values are also included. With
                -p/--plot, a scatter plot with the regression line is
                saved as a PNG.

                Command line interface:
                  bk_neutrality_plot

                Usage:
                biokit neutrality_plot <fasta> [-v/--verbose]
                [-p/--plot] [-o/--output <file>]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a CDS fasta file

                -v, --verbose               include per-gene GC12 and
                                            GC3 values in the output

                -p, --plot                  generate a scatter plot
                                            with the regression line
                                            (saved as PNG)

                -o, --output                output file path for the
                                            plot (default: neutrality_plot.png)

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-p", "--plot", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-o", "--output", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("coding_sequences.neutrality_plot", "NeutralityPlot", args)

    @staticmethod
    def parity_rule_2_plot(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Parity rule 2 (PR2) analysis (Sueoka 1995). For each
                gene, calculate the AT-bias, A3/(A3+T3), and the
                GC-bias, G3/(G3+C3), at the third positions of
                four-fold degenerate codons. Without mutation or
                selection biases between the two DNA strands, both
                values are 0.5. Deviations from 0.5 indicate that
                mutation bias, selection, or both shape codon usage.

                Default output is the mean AT-bias and GC-bias
                across genes and the number of genes scored. With
                -v/--verbose, per-gene values and the number of
                four-fold degenerate sites are also included. With
                -p/--plot, a scatter of AT-bias against GC-bias is
                saved as a PNG.

                Sequences whose length is not divisible by 3 are
                skipped. Genes without both A/T and G/C at four-fold
                degenerate sites are listed with -v/--verbose but
                are not scored.

                Aliases:
                  parity_rule_2_plot, pr2, pr2_plot
                Command line interfaces:
                  bk_parity_rule_2_plot, bk_pr2, bk_pr2_plot

                Usage:
                biokit parity_rule_2_plot <fasta>
                [-tt/--translation_table <code>] [-v/--verbose]
                [-p/--plot] [-o/--output <file>]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a CDS fasta file

                -tt/--translation_table     Code for the translation table
                                            to be used. Default: 1, which
                                            is the standard code.

                -v, --verbose               include per-gene AT-bias,
                                            GC-bias, and four-fold
                                            degenerate site counts

                -p, --plot                  generate a scatter plot of
                                            AT-bias against GC-bias
                                            (saved as PNG)

                -o, --output                output file path for the
                                            plot (default: pr2_plot.png)

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv

                {translation_table_codes}
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-p", "--plot", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-o", "--output", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("coding_sequences.parity_rule_2_plot", "ParityRule2Plot", args)

    @staticmethod
    def gene_wise_relative_synonymous_codon_usage(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate gene-wise relative synonymous codon usage (gw-RSCU).

                Codon usage bias examines biases for codon usage of
                a particular gene. We adapted RSCU to be applied to
                individual genes rather than only codons. Specifically,
                gw-RSCU is the mean (or median) RSCU value observed
                in a particular gene. This provides insight into how
                codon usage bias influences codon usage for a particular
                gene. This function also outputs the standard deviation
                of RSCU values for a given gene.

                With -r/--reference <fasta>, use a separate CDS pool.
                Retain each gene and add a header, counts of recognized
                and scored codons, and the reference ID. Families missing
                in the reference do not contribute. A gene with no scored
                codons has NA statistics (null in JSON or YAML).

                The default output is col 1: the gene identifier; col 2: the
                gw-RSCU based on the mean RSCU value observed in a gene;
                col 3: the gw-RSCU based on the median RSCU value observed
                in a gene; and the col 4: the standard deviation of
                RSCU values observed in a gene.

                Custom genetic codes can be used as input and should
                be formatted with the codon in the first column and the
                resulting amino acid in the second column.

                Aliases:
                  gene_wise_relative_synonymous_codon_usage; gene_wise_rscu; gw_rscu; grscu
                Command line interfaces:
                  bk_gene_wise_relative_synonymous_codon_usage; bk_gene_wise_rscu; bk_gw_rscu; bk_grscu

                Usage:
                biokit gene_wise_relative_synonymous_codon_usage <fasta> [--reference <fasta>]
                [-tt/--translation_table <code>] [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -r/--reference              optional CDS FASTA supplying
                                            a shared set of RSCU values

                -tt/--translation_table     Code for the translation table
                                            to be used. Default: 1, which
                                            is the standard code.

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv

                {translation_table_codes}
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f",
            "--format",
            type=str,
            required=False,
            choices=["tsv", "json", "yaml"],
            help=SUPPRESS,
        )
        parser.add_argument("-r", "--reference", help=SUPPRESS)
        _run_comparison(parser, argv, "gene_wise_relative_synonymous_codon_usage", "GeneWiseRelativeSynonymousCodonUsage")

    @staticmethod
    def relative_synonymous_codon_usage(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate relative synonymous codon usage.

                Relative synonymous codon usage is the ratio
                of the observed frequency of codons over the
                expected frequency given that all the synonymous
                codons for the same amino acids are used equally.

                Custom genetic codes can be used as input and should
                be formatted with the codon in the first column and the
                resulting amino acid in the second column.

                Aliases:
                  relative_synonymous_codon_usage, rscu
                Command line interfaces:
                  bk_relative_synonymous_codon_usage, bk_rscu

                Usage:
                biokit relative_synonymous_codon_usage <fasta>
                [-tt/--translation_table <code>] [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -tt/--translation_table     Code for the translation table
                                            to be used. Default: 1, which
                                            is the standard code.

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv

                {translation_table_codes}
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f",
            "--format",
            type=str,
            required=False,
            choices=["tsv", "json", "yaml"],
            help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("coding_sequences.relative_synonymous_codon_usage", "RelativeSynonymousCodonUsage", args)

    @staticmethod
    def translate_sequence(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Translates coding sequences to amino acid
                sequences. Sequences can be translated using
                diverse genetic codes. For codons that can
                encode two amino acids (e.g., TAG encodes
                Glu or STOP in the Blastocrithidia Nuclear Code),
                the standard genetic code is used.

                Custom genetic codes can be used as input and should
                be formatted with the codon in the first column and the
                resulting amino acid in the second column.

                Aliases:
                  translate_sequence, translate_seq, trans_seq
                Command line interfaces:
                  bk_translate_sequence, bk_translate_seq, bk_trans_seq

                Usage:
                biokit translate_sequence <fasta> [-tt/--translation_table <code>
                -o/--output <output_file>]


                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -tt/--translation_table     Code for the translation table
                                            to be used. Default: 1, which
                                            is the standard code.

                -o/--output                 optional argument to write
                                            the translated fasta file to.
                                            Default output has the same
                                            name as the input file with
                                            the suffix ".translated.fa"
                                            added to it.


                {translation_table_codes}
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-tt", "--translation_table", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument("-o", "--output", type=str, required=False, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("coding_sequences.translate_sequence", "TranslateSequence", args)

    # fastq file functions
    @staticmethod
    def fastq_read_lengths(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Determine lengths of fastq reads.

                Using default arguments, the average and
                standard deviation of read lengths in a
                fastq file will be reported. To obtain
                the lengths of all fastq reads, use the
                verbose option.

                Aliases:
                  fastq_read_lengths, fastq_read_lens
                Command line interfaces:
                  bk_fastq_read_lengths, bk_fastq_read_lens

                Usage:
                biokit fastq_read_lengths <fastq> [-v/--verbose]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fastq>                     first argument after
                                            function name should be
                                            a fastq file

                -v/--verbose                print length of each fastq
                                            read

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fastq", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("fastq.fastq_read_lengths", "FastQReadLengths", args)

    @staticmethod
    def fastq_to_fasta(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Convert a FASTQ file to FASTA by stripping quality scores.

                Pass "-" as the input to read from stdin. By default
                the FASTA output is written to stdout; use -o/--output
                to write to a file instead.

                Aliases:
                  fastq_to_fasta, fq2fa
                Command line interfaces:
                  bk_fastq_to_fasta, bk_fq2fa

                Usage:
                biokit fastq_to_fasta <fastq> [-o/--output <file>]

                Options
                =====================================================
                <fastq>                     first argument after
                                            function name should be
                                            a fastq file (or "-" for stdin)

                -o, --output                output file path
                                            (default: stdout)
                """  # noqa
            ),
        )
        parser.add_argument("fastq", type=str, help=SUPPRESS)
        parser.add_argument(
            "-o", "--output", type=str, required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("fastq.fastq_to_fasta", "FastQToFasta", args)

    @staticmethod
    def subset_pe_fastq_reads(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Subset paired-end FASTQ data.

                Subsetting FASTQ data may be helpful for
                running test scripts or achieving equal
                coverage between samples. A percentage of
                total reads in paired-end FASTQ data can
                be obtained with this function. Random
                subsamples are obtained using seeds for
                reproducibility. If no seed is specified,
                a seed is generated based off of the date
                and time.

                Output files will have the suffix "_subset.fq"

                Aliases:
                  subset_pe_fastq_reads, subset_pe_fastq
                Command line interfaces:
                  bk_subset_pe_fastq_reads, bk_subset_pe_fastq

                Usage:
                biokit subset_pe_fastq_reads <fastq1> <fastq2>
                [-p/--percent <percent> -s/--seed <seed>]

                Options
                =====================================================
                <fastq1>                    first argument after
                                            function name should be
                                            a fastq file

                <fastq2>                    second argument after
                                            function name should be
                                            a fastq file

                -p/--percent                percentage of reads to
                                            maintain in subsetted data.
                                            Default: 10

                -s/--seed                   seed for random sampling.
                                            Default: date and time
                """  # noqa
            ),
        )

        parser.add_argument("fastq1", type=str, help=SUPPRESS)
        parser.add_argument("fastq2", type=str, help=SUPPRESS)
        parser.add_argument("-p", "--percent", type=str, required=False, help=SUPPRESS)
        parser.add_argument("-s", "--seed", type=str, required=False, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("fastq.subset_pe_fastq_reads", "SubsetPEFastQReads", args)

    @staticmethod
    def subset_se_fastq_reads(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Subset single-end FASTQ data.

                Output file will have the suffix "_subset.fq"

                Aliases:
                  subset_se_fastq_reads, subset_se_fastq
                Command line interfaces:
                  bk_subset_se_fastq_reads, bk_subset_se_fastq

                Usage:
                biokit subset_se_fastq_reads <fastq>

                Options
                =====================================================
                <fastq>                     first argument after
                                            function name should be
                                            a fastq file

                -p/--percent                percentage of reads to
                                            maintain in subsetted data.
                                            Default: 10

                -s/--seed                   seed for random sampling.
                                            Default: date and time

                -o/--output_file            output file name
                """  # noqa
            ),
        )

        parser.add_argument("fastq", type=str, help=SUPPRESS)
        parser.add_argument("-p", "--percent", type=str, required=False, help=SUPPRESS)
        parser.add_argument("-s", "--seed", type=str, required=False, help=SUPPRESS)
        parser.add_argument(
            "-o", "--output_file", type=str, required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("fastq.subset_se_fastq_reads", "SubsetSEFastQReads", args)

    @staticmethod
    def trim_pe_adapters_fastq(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Trim adapters from paired-end FASTQ data.

                FASTQ data will be trimmed according to
                exact match to known adapter sequences.

                Output suffixes are "_paired_adapter_trimmed.fq" and
                "_unpaired_adapter_trimmed.fq".

                Aliases:
                  trim_pe_adapters_fastq_reads, trim_pe_adapters_fastq
                Command line interfaces:
                  bk_trim_pe_adapters_fastq_reads, bk_trim_pe_adapters_fastq

                Usage:
                biokit trim_pe_adapters_fastq <fastq>
                [-a/--adapters TruSeq2-PE -l/--length 20]
                [-f/--format <tsv|json|yaml>]


                Options
                =====================================================
                <fastq>                     first argument after
                                            function name should be
                                            a fastq file

                -a/--adapters               adapter sequences to trim.
                                            Default: TruSeq2-PE

                -l/--length                 minimum length of read
                                            to be kept. Default: 20

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv

                {adapters_available}

                """  # noqa
            ),
        )

        parser.add_argument("fastq1", type=str, help=SUPPRESS)
        parser.add_argument("fastq2", type=str, help=SUPPRESS)
        parser.add_argument("-a", "--adapters", type=str, required=False, help=SUPPRESS)
        parser.add_argument("-l", "--length", type=str, required=False, help=SUPPRESS)
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("fastq.trim_pe_adapters_fastq", "TrimPEAdaptersFastQ", args)

    @staticmethod
    def trim_pe_fastq(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Quality trim paired-end FASTQ data.

                FASTQ data will be trimmed according to
                quality score and length of the reads.
                Specifically, the program will iterate
                over a read and once a base with a quality
                below quality threshold, the remainder
                of the read will be trimmed. Thereafter,
                the read is ensured to be long enough to kept.
                Users can specify quality and length thresholds.

                Paired reads that are maintained and saved
                to files with the suffix "_paired_trimmed.fq."
                Single reads that passed quality thresholds
                are saved to files with the suffix
                "_unpaired_trimmed.fq."

                Aliases:
                  trim_pe_fastq_reads, trim_pe_fastq
                Command line interfaces:
                  bk_trim_pe_fastq_reads, bk_trim_pe_fastq

                Usage:
                biokit trim_pe_fastq <fastq1> <fastq2>
                [-m/--minimum 20 -l/--length 20]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fastq1>                    first argument after
                                            function name should be
                                            a fastq file

                <fastq2>                    second argument after
                                            function name should be
                                            a fastq file

                -m/--minimum                minimum quality of read
                                            to be kept. Default: 20

                -l/--length                 minimum length of read
                                            to be kept. Default: 20

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fastq1", type=str, help=SUPPRESS)
        parser.add_argument("fastq2", type=str, help=SUPPRESS)
        parser.add_argument("-m", "--minimum", type=str, required=False, help=SUPPRESS)
        parser.add_argument("-l", "--length", type=str, required=False, help=SUPPRESS)
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("fastq.trim_pe_fastq", "TrimPEFastQ", args)

    @staticmethod
    def trim_se_adapters_fastq(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Trim adapters from single-end FASTQ data.

                FASTQ data will be trimmed according to
                exact match to known adapter sequences.

                The default output suffix is "_adapter_trimmed.fq".
                Use --output_file to choose a different path.

                Aliases:
                  trim_se_adapters_fastq_reads, trim_se_adapters_fastq
                Command line interfaces:
                  bk_trim_se_adapters_fastq_reads, bk_trim_se_adapters_fastq

                Usage:
                biokit trim_se_adapters_fastq <fastq>
                [-a/--adapters TruSeq2-SE -l/--length 20]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fastq>                     first argument after
                                            function name should be
                                            a fastq file

                -a/--adapters               adapter sequences to trim.
                                            Default: TruSeq2-SE

                -l/--length                 minimum length of read
                                            to be kept. Default: 20

                -o/--output_file            output file name

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv

                {adapters_available}

                """  # noqa
            ),
        )

        parser.add_argument("fastq", type=str, help=SUPPRESS)
        parser.add_argument("-a", "--adapters", type=str, required=False, help=SUPPRESS)
        parser.add_argument("-l", "--length", type=str, required=False, help=SUPPRESS)
        parser.add_argument(
            "-o", "--output_file", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("fastq.trim_se_adapters_fastq", "TrimSEAdaptersFastQ", args)

    @staticmethod
    def trim_se_fastq(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Quality trim single-end FASTQ data.

                FASTQ data will be trimmed according to
                quality score and length of the reads.
                Specifically, the program will iterate
                over a read and once a base with a quality
                below quality threshold, the remainder
                of the read will be trimmed. Thereafter,
                the read is ensured to be long enough to kept.
                Users can specify quality and length thresholds.

                Output file has the suffix "_trimmed.fq"
                or can be named by the user with the
                output_file argument.

                Aliases:
                  trim_se_fastq_reads, trim_se_fastq
                Command line interfaces:
                  bk_trim_se_fastq_reads, bk_trim_se_fastq

                Usage:
                biokit trim_se_fastq <fastq>
                [-m/--minimum 20 -l/--length 20]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fastq>                     first argument after
                                            function name should be
                                            a fastq file

                -m/--minimum                minimum quality of read
                                            to be kept. Default: 20

                -l/--length                 minimum length of read
                                            to be kept. Default: 20

                -o/--output_file            output file name

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fastq", type=str, help=SUPPRESS)
        parser.add_argument("-m", "--minimum", type=str, required=False, help=SUPPRESS)
        parser.add_argument("-l", "--length", type=str, required=False, help=SUPPRESS)
        parser.add_argument(
            "-o", "--output_file", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("fastq.trim_se_fastq", "TrimSEFastQ", args)

    # genome functions
    @staticmethod
    def assembly_curve(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Output cumulative length vs. contig rank (sorted by
                descending length). Researchers plot this to visually
                compare assemblies.

                Aliases:
                  assembly_curve, asm_curve
                Command line interfaces:
                  bk_assembly_curve, bk_asm_curve

                Usage:
                biokit assembly_curve <fasta> [-p/--plot]
                [-o/--output <file>] [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -p, --plot                  optional flag to generate
                                            a plot (saved as PNG)

                -o, --output                output file path for the
                                            plot (default: assembly_curve.png)

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-p", "--plot", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-o", "--output", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("genome.assembly_curve", "AssemblyCurve", args)

    @staticmethod
    def gc_content(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate GC content of a fasta file.

                Divide G+C by the number of called bases (A, C, G, T, U).
                Pool every FASTA record, including repeated identifiers. With
                --verbose, report each record in input order. No called bases
                gives NA in text output and null in JSON or YAML.

                This command will be removed in BioKIT 2.0.
                Use "phykit gc_content" instead.

                Aliases:
                  gc_content, gc
                Command line interfaces:
                  bk_gc_content, bk_gc

                Usage:
                biokit gc_content <fasta> [-v/--verbose]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v, --verbose               optional argument to print
                                            the GC content of each fasta
                                            entry

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _notify_moved_to_phykit("gc_content")
        _run_service("genome.gc_content", "GCContent", args)

    @staticmethod
    def genome_assembly_metrics(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate L50, L90, N50, N90, GC content, assembly size,
                number of scaffolds, number and sum length
                of large scaffolds, frequency of A, T, C, and G.

                L50: The smallest number of contigs whose length sum makes up half of the genome size.
                L90: The smallest number of contigs whose length sum makes up 90% of the genome size.
                N50: The sequence length of the shortest contig at half of the genome size.
                N90: The sequence length of the shortest contig at 90% of the genome size.
                GC content: G+C divided by the number of called bases (A, C, G, T, U).
                Assembly size: The sum length of all contigs in an assembly.
                Number of scaffolds: The total number of scaffolds in an assembly.
                Number of large scaffolds: The total number of scaffolds that are greater than the threshold for small scaffolds.
                Sum length of large scaffolds: The sum length of all large scaffolds.
                Frequency of A: The number of occurrences of A corrected by assembly size.
                Frequency of T: The number of occurrences of T corrected by assembly size.
                Frequency of C: The number of occurrences of C corrected by assembly size.
                Frequency of G: The number of occurrences of G corrected by assembly size.

                Aliases:
                  genome_assembly_metrics, assembly_metrics
                Command line interfaces:
                  bk_genome_assembly_metrics, bk_assembly_metrics

                Usage:
                biokit genome_assembly_metrics <fasta>
                [-t/--threshold <int>] [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -t/--threshold              threshold for what is considered
                                            a large scaffold. Only scaffolds
                                            with a length greater than this
                                            value will be counted.
                                            Default: 500

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-t", "--threshold", type=str, help=SUPPRESS)
        parser.add_argument(
            "-f",
            "--format",
            type=str,
            required=False,
            choices=["tsv", "json", "yaml"],
            help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("genome.genome_assembly_metrics", "GenomeAssemblyMetrics", args)

    @staticmethod
    def l50(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculates L50 for a genome assembly.

                L50 is the smallest number of contigs whose length sum
                makes up half of the genome size.

                Aliases:
                  l50
                Command line interfaces:
                  bk_l50

                Usage:
                biokit l50 <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.l50", "L50", args)

    @staticmethod
    def l90(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculates L90 for a genome assembly.

                L90 is the smallest number of contigs whose length sum
                makes up 90% of the genome size.

                Aliases:
                  l90
                Command line interfaces:
                  bk_l90

                Usage:
                biokit l90 <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.l90", "L90", args)

    @staticmethod
    def longest_scaffold(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Determine the length of the longest scaffold in a genome assembly.

                Aliases:
                  longest_scaffold, longest_scaff, longest_contig, longest_cont
                Command line interfaces:
                  bk_longest_scaffold, bk_longest_scaff, bk_longest_contig, bk_longest_cont

                Usage:
                biokit longest_scaffold <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.longest_scaffold", "LongestScaffold", args)

    @staticmethod
    def n50(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculates N50 for a genome assembly.

                N50 is the sequence length of the shortest contig at half of the genome size.

                Aliases:
                  n50
                Command line interfaces:
                  bk_n50

                Usage:
                biokit n50 <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.n50", "N50", args)

    @staticmethod
    def n90(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculates N90 for a genome assembly.

                N90 is the sequence length of the shortest contig at 90% of the genome size.

                Aliases:
                  n90
                Command line interfaces:
                  bk_n90

                Usage:
                biokit n90 <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.n90", "N90", args)

    @staticmethod
    def number_of_large_scaffolds(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate number and total sequence length of
                large scaffolds. Each value is represented as
                column 1 and column 2 in the output, respectively.

                Aliases:
                  number_of_large_scaffolds, num_of_lrg_scaffolds,
                  number_of_large_contigs, num_of_lrg_cont
                Command line interfaces:
                  bk_number_of_large_scaffolds, bk_num_of_lrg_scaffolds,
                  bk_number_of_large_contigs, bk_num_of_lrg_cont

                Usage:
                biokit number_of_large_scaffolds <fasta> [-t/--threshold <int>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -t/--threshold              threshold for what is considered
                                            a large scaffold. Only scaffolds
                                            with a length greater than this
                                            value will be counted.
                                            Default: 500
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-t", "--threshold", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.number_of_large_scaffolds", "NumberOfLargeScaffolds", args)

    @staticmethod
    def number_of_scaffolds(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate the number of scaffolds or entries
                in a FASTA file. In this way, a user can also
                determine the number of predicted genes in a
                coding sequence or protein FASTA file with this
                function.

                Aliases:
                  number_of_scaffolds, num_of_scaffolds,
                  number_of_contigs, num_of_cont
                Command line interfaces:
                  bk_number_of_scaffolds, bk_num_of_scaffolds,
                  bk_number_of_contigs, bk_num_of_cont

                Usage:
                biokit number_of_scaffolds <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.number_of_scaffolds", "NumberOfScaffolds", args)

    @staticmethod
    def sum_of_scaffold_lengths(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Determine the sum of scaffold lengths.

                The intended use of this function is to determine
                the length of a genome assembly, but can also be
                used, for example, to determine the sum length
                of all coding sequences.

                Aliases:
                  sum_of_scaffold_lengths, sum_of_contig_lengths
                Command line interfaces:
                  bk_sum_of_scaffold_lengths, bk_sum_of_contig_lengths

                Usage:
                biokit sum_of_scaffold_lengths <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("genome.sum_of_scaffold_lengths", "SumOfScaffoldLengths", args)

    # text functions
    @staticmethod
    def character_frequency(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate the frequency of characters in a FASTA file.

                Aliases:
                  character_frequency, char_freq
                Command line interfaces:
                  bk_character_frequency, bk_char_freq

                Usage:
                biokit character_frequency <fasta> [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-f",
            "--format",
            type=str,
            required=False,
            choices=["tsv", "json", "yaml"],
            help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.character_frequency", "CharacterFrequency", args)

    @staticmethod
    def dinucleotide_odds(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate observed/expected (O/E) ratios for all 16
                dinucleotides in a FASTA file.

                O/E for dinucleotide XY is computed as
                f(XY) / (f(X) * f(Y)), where f(XY) is the observed
                dinucleotide frequency and f(X), f(Y) are the
                mononucleotide frequencies. CpG O/E is heavily used
                in methylation studies and viral genomics — CpG
                suppression is a hallmark of vertebrate-adapted
                viruses. Only A, C, G, T are counted; ambiguous bases
                (e.g., N) are ignored.

                Default output reports aggregated O/E across all
                sequences. With -v/--verbose, reports O/E per sequence
                (one row per sequence, one column per dinucleotide).

                Aliases:
                  dinucleotide_odds, dno
                Command line interfaces:
                  bk_dinucleotide_odds, bk_dno

                Usage:
                biokit dinucleotide_odds <fasta> [-v/--verbose]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -v, --verbose               report per-sequence O/E
                                            instead of aggregated

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.dinucleotide_odds", "DinucleotideOdds", args)

    @staticmethod
    def nucleotide_skew(argv):
        parser = ArgumentParser(
            prog="biokit nucleotide_skew",
            description="Calculate (A-T)/(A+T) and (G-C)/(G+C) per DNA FASTA record. "
                        "Only A, C, G and T are counted, ignoring case. A zero denominator "
                        "gives NA in TSV and null in JSON or YAML.",
            epilog="Also available as biokit nt_skew, bk_nucleotide_skew and bk_nt_skew.",
        )
        parser.add_argument("fasta", help="input FASTA file, or - for standard input")
        parser.add_argument("-t", "--type", choices=("at", "gc", "both"), default="both",
                            help="skew to report (default: both)")
        parser.add_argument("-v", "--verbose", action="store_true",
                            help="append the A, C, G and T counts for each record")
        parser.add_argument("-f", "--format", choices=("tsv", "json", "yaml"), default="tsv",
                            help="output format (default: tsv)")
        _run_service("text.nucleotide_skew", "NucleotideSkew", parser.parse_args(argv))

    @staticmethod
    def faidx(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Extracts sequence entry from fasta file.

                This function works similarly to the faidx function
                in samtools, but does not require indexing the
                sequence file.

                This command will be removed in BioKIT 2.0.
                Use "phykit faidx" instead.

                Aliases:
                  faidx, get_entry, ge
                Command line interfaces:
                  bk_faidx, bk_get_entry, bk_ge

                Usage:
                biokit faidx <fasta> -e/--entry <fasta entry>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be a
                                            query fasta file

                -e/--entry                  entry name to be extracted
                                            from the input fasta file
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-e", "--entry", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _notify_moved_to_phykit("faidx")
        _run_service("text.faidx", "Faidx", args)

    @staticmethod
    def file_format_converter(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Converts a multiple sequence file from one format to another.

                Acceptable file formats include FASTA, Clustal, MAF, Mauve,
                Phylip, Phylip-sequential, Phylip-relaxed, and Stockholm.
                Input and output file formats are specified with the
                --input_file_format and --output_file_format arguments; input
                and output files are specified with the --input_file and
                --output_file arguments.

                Aliases:
                  file_format_converter, format_converter, ffc
                Command line interfaces:
                  bk_file_format_converter, bk_format_converter, bk_ffc


                Usage:
                biokit file_format_converter -i/--input_file <input_file>
                -iff/--input_file_format <input_file_format>
                -o/--output_file <output_file>
                -off/--output_file_format <output_file_format>

                Options
                =====================================================
                -i/--input_file             input file name

                -iff/--input_file_format    input file format

                -o/--output_file            output file name

                -off/--output_file_format   output file format

                Input and output file formats are specified using one of
                the following strings: fasta, clustal, maf, mauve, phylip,
                phylip_sequential, phylip_relaxed, & stockholm.
                """  # noqa
            ),
        )
        parser.add_argument("-i", "--input_file", type=str, help=SUPPRESS)
        parser.add_argument("-off", "--output_file_format", type=str, help=SUPPRESS)
        parser.add_argument("-iff", "--input_file_format", type=str, help=SUPPRESS)
        parser.add_argument("-o", "--output_file", type=str, help=SUPPRESS)

        args = parser.parse_args(argv)
        _run_service("text.file_format_converter", "FileFormatConverter", args)

    @staticmethod
    def genbank_to_fasta(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Extract sequences from GenBank flat files and write
                them as FASTA. Without a feature type, the entire
                record sequence is written. With a feature type
                (e.g., CDS, rRNA, tRNA, gene), each matching feature
                is extracted as its own FASTA entry. Multiple feature
                types can be specified as a comma-separated list.

                Aliases:
                  genbank_to_fasta, gb2fa
                Command line interfaces:
                  bk_genbank_to_fasta, bk_gb2fa

                Usage:
                biokit genbank_to_fasta <genbank> [-t/--feature_type <type>]
                [--translate] [-o/--output <file>]

                Options
                =====================================================
                <genbank>                   first argument after
                                            function name should be
                                            a GenBank flat file

                -t, --feature_type          optional feature type filter
                                            (e.g., CDS, rRNA, tRNA, gene).
                                            Multiple types may be specified
                                            as a comma-separated list.

                --translate                 when extracting CDS features,
                                            output the protein translation
                                            instead of the nucleotide
                                            sequence

                -o, --output                output file path (default: stdout)
                """  # noqa
            ),
        )
        parser.add_argument("genbank", type=str, help=SUPPRESS)
        parser.add_argument(
            "-t", "--feature_type", type=str, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "--translate", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-o", "--output", type=str, required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("text.genbank_to_fasta", "GenbankToFasta", args)

    @staticmethod
    def homopolymer_runs(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Find the longest homopolymer run per sequence in a
                FASTA file. Relevant for nanopore/PacBio QC where
                homopolymer errors are the dominant error mode.

                Default output reports one row per sequence with the
                longest run length, base, and 1-based start position.
                With --per-base, reports the longest run length for
                each of A, C, G, T per sequence.

                Aliases:
                  homopolymer_runs, homopolymer
                Command line interfaces:
                  bk_homopolymer_runs, bk_homopolymer

                Usage:
                biokit homopolymer_runs <fasta> [--per-base]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                --per-base                  report the longest run for
                                            each of A, C, G, T per
                                            sequence instead of the
                                            single longest overall

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "--per-base", dest="per_base", action="store_true",
            required=False, help=SUPPRESS,
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.homopolymer_runs", "HomopolymerRuns", args)

    @staticmethod
    def kmer_frequency(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Count all k-mers of a given size in sequences.

                Broadly useful for genomic signatures, metagenomics
                binning prep, and alignment-free sequence comparison.
                The k-mer spectrum is a fingerprint of a genome.

                By default, counts are aggregated across all sequences
                in the FASTA file. Use -v/--verbose to report per-
                sequence counts. K-mers containing non-ACGT characters
                (e.g., N) are skipped. With --canonical, each k-mer
                and its reverse complement are collapsed into the
                lexicographically smaller one.

                Aliases:
                  kmer_frequency, kmer_freq
                Command line interfaces:
                  bk_kmer_frequency, bk_kmer_freq

                Usage:
                biokit kmer_frequency <fasta> -k/--kmer_size <int>
                [--canonical] [-v/--verbose] [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -k, --kmer_size             k-mer length (required)

                --canonical                 collapse each k-mer with
                                            its reverse complement

                -v, --verbose               report per-sequence k-mer
                                            counts instead of the
                                            aggregated total

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-k", "--kmer_size", type=int, required=True, help=SUPPRESS
        )
        parser.add_argument(
            "--canonical", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-v", "--verbose", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.kmer_frequency", "KmerFrequency", args)

    @staticmethod
    def find_orfs(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Identify all open reading frames (ORFs) above a
                minimum length in nucleotide sequences, searching all
                6 reading frames (3 forward, 3 reverse). Reports one
                row per ORF with coordinates and lengths. With
                --extract, outputs ORF sequences as FASTA instead.

                An ORF is defined as a run from an ATG start codon
                to the next in-frame stop codon (or end of sequence
                if no stop is found). Positions are 1-based and
                inclusive; coordinates on the reverse strand are
                reported in the original (forward-strand) coordinate
                system. length_aa excludes the stop codon.

                Aliases:
                  find_orfs, orfs
                Command line interfaces:
                  bk_find_orfs, bk_orfs

                Usage:
                biokit find_orfs <fasta> [-m/--min_length <int>]
                [-tt/--translation_table <int>]
                [--extract] [--protein]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -m, --min_length            minimum ORF length in
                                            amino acids (default: 100)

                -tt, --translation_table    NCBI genetic code table
                                            number (default: 1)

                --extract                   output ORF sequences as
                                            FASTA instead of a report

                --protein                   when combined with
                                            --extract, output protein
                                            translations instead of
                                            nucleotide sequences

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-m", "--min_length", type=int, default=100, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-tt", "--translation_table", type=int, default=1,
            required=False, help=SUPPRESS,
        )
        parser.add_argument(
            "--extract", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "--protein", action="store_true", required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.find_orfs", "FindOrfs", args)

    @staticmethod
    def multiple_line_to_single_line_fasta(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Converts FASTA files with multiple lines
                per sequence to a FASTA file with the sequence
                represented on one line.

                Aliases:
                  multiple_line_to_single_line_fasta, ml2sl
                Command line interfaces:
                  bk_multiple_line_to_single_line_fasta, bk_ml2sl

                Usage:
                biokit multiple_line_to_single_line_fasta <fasta>
                [-o/--output <output_file>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -o/--output                 optional argument to name
                                            the output file
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("text.multiple_line_to_single_line_fasta", "MultipleLineToSingleLineFasta", args)

    @staticmethod
    def remove_fasta_entry(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Remove FASTA entry from multi-FASTA file.

                Output will have the suffix "pruned.fa" unless
                the user specifies a different output file name.

                Aliases:
                  remove_fasta_entry
                Command line interfaces:
                  bk_remove_fasta_entry

                Usage:
                biokit remove_fasta_entry <fasta> -e/--entry <entry>
                [-o/--output <output_file>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -e/--entry                  entry name to be removed
                                            from the input fasta file

                -o/--output                 optional argument to write
                                            the renamed fasta file to.
                                            Default output has the same
                                            name as the input file with
                                            the suffix "pruned.fa" added
                                            to it.
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-e", "--entry", type=str, help=SUPPRESS)
        parser.add_argument("-o", "--output", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("text.remove_fasta_entry", "RemoveFastaEntry", args)

    @staticmethod
    def remove_short_sequences(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Remove short sequences from a multi-FASTA file.

                Short sequences are defined as having a length
                less than 500. Users can specify their own threshold.
                All sequences greater than the threshold will be
                kept in the resulting file.

                Output will have the suffix "long_seqs.fa" unless
                the user specifies a different output file name.

                Aliases:
                  remove_short_sequences; remove_short_seqs
                Command line interfaces:
                  bk_remove_short_sequences; bk_remove_short_seqs

                Usage:
                biokit remove_short_sequences <fasta> -t/--threshold
                <threshold> [-o/--output <output_file>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -t/--threshold              threshold for short sequences.
                                            Sequences greater than this
                                            value will be kept

                -o/--output                 optional argument to write
                                            the renamed fasta file to.
                                            Default output has the same
                                            name as the input file with
                                            the suffix "long_seqs.fa" added
                                            to it.
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-t", "--threshold", type=str, help=SUPPRESS)
        parser.add_argument("-o", "--output", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("text.remove_short_sequences", "RemoveShortSequences", args)

    @staticmethod
    def fasta_deduplication(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Remove duplicate sequences from a multi-FASTA file.

                Sequences are compared case-insensitively.
                The first occurrence of each unique sequence is kept.

                Output will have the suffix ".dedup.fa" unless
                the user specifies a different output file name.

                Aliases:
                  fasta_deduplication; dedup
                Command line interfaces:
                  bk_fasta_deduplication; bk_dedup

                Usage:
                biokit fasta_deduplication <fasta> [-o/--output <output_file>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -o/--output                 optional argument to write
                                            the deduplicated fasta file
                                            to. Default output has the
                                            same name as the input file
                                            with the suffix ".dedup.fa"
                                            added to it.
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-o", "--output", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("text.fasta_deduplication", "FastaDeduplication", args)

    @staticmethod
    def melting_temperature(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Calculate melting temperature (Tm) for nucleotide sequences
                using nearest-neighbor thermodynamics.

                Designed for short sequences such as primers and oligos.

                Aliases:
                  melting_temperature; tm
                Command line interfaces:
                  bk_melting_temperature; bk_tm

                Usage:
                biokit melting_temperature <fasta>
                [--na <mM>] [--oligo_conc <nM>]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                --na                        monovalent cation (Na+)
                                            concentration in mM.
                                            Default: 50

                --oligo_conc                oligo concentration in nM.
                                            Default: 250

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("--na", type=float, default=50.0, help=SUPPRESS)
        parser.add_argument("--oligo_conc", type=float, default=250.0, help=SUPPRESS)
        parser.add_argument(
            "-f",
            "--format",
            type=str,
            required=False,
            choices=["tsv", "json", "yaml"],
            help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.melting_temperature", "MeltingTemperature", args)

    @staticmethod
    def protein_charge(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Calculate the net charge of protein sequences at a given pH.

                Uses BioPython's ProteinAnalysis to compute the charge
                of each protein sequence in a FASTA file at the specified
                pH (default 7.0).

                Aliases:
                  protein_charge; prot_charge
                Command line interfaces:
                  bk_protein_charge; bk_prot_charge

                Usage:
                biokit protein_charge <fasta> [-p/--pH <pH_value>]
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a protein fasta file

                -p/--pH                     pH value at which to
                                            calculate charge.
                                            Default: 7.0

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-p", "--pH", type=float, default=7.0, help=SUPPRESS)
        parser.add_argument(
            "-f",
            "--format",
            type=str,
            required=False,
            choices=["tsv", "json", "yaml"],
            help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.protein_charge", "ProteinCharge", args)

    @staticmethod
    def protein_properties(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Compute per-sequence protein properties for a protein
                FASTA file. Reports molecular weight, isoelectric
                point (pI), GRAVY (Grand Average of Hydropathy /
                hydrophobicity), aromaticity (relative frequency of
                F, W, Y), and instability index.

                Stop characters ('*') and gaps ('-') are stripped
                before computation. Sequences containing other
                non-standard residues may produce null values for
                some properties.

                Aliases:
                  protein_properties, prot_prop
                Command line interfaces:
                  bk_protein_properties, bk_prot_prop

                Usage:
                biokit protein_properties <fasta>
                [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a protein fasta file

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-f", "--format", type=str, required=False,
            choices=["tsv", "json", "yaml"], help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.protein_properties", "ProteinProperties", args)

    @staticmethod
    def rename_fasta_entries(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Renames FASTA entries.

                Renaming fasta entries will follow the scheme of a tab-delimited
                file wherein the first column is the current FASTA entry name and
                the second column is the new FASTA entry name in the resulting
                output FASTA file.

                This command will be removed in BioKIT 2.0.
                Use "phykit rename_fasta_entries" instead.

                Aliases:
                  rename_fasta_entries, rename_fasta
                Command line interfaces:
                  bk_rename_fasta_entries, bk_rename_fasta

                Usage:
                biokit rename_fasta_entries <fasta> -i/--idmap <idmap>
                [-o/--output <output_file>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -i/--idmap                  identifier map of current FASTA
                                            names (col1) and desired FASTA
                                            names (col2)

                -o/--output                 optional argument to write
                                            the renamed fasta file to.
                                            Default output has the same
                                            name as the input file with
                                            the suffix ".renamed.fa" added
                                            to it.
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-i", "--idmap", type=str, help=SUPPRESS)
        parser.add_argument("-o", "--output", type=str, required=False, help=SUPPRESS)
        args = parser.parse_args(argv)
        _notify_moved_to_phykit("rename_fasta_entries")
        _run_service("text.rename_fasta_entries", "RenameFastaEntries", args)

    @staticmethod
    def restriction_sites(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Find restriction enzyme recognition sites in sequences.

                Specify one or more enzymes and get cut positions and
                fragment sizes for each sequence in a FASTA file.

                Output columns (tab-separated):
                  seq_id  enzyme  num_sites  positions  fragment_sizes

                Aliases:
                  restriction_sites; re_sites
                Command line interfaces:
                  bk_restriction_sites; bk_re_sites

                Usage:
                biokit restriction_sites <fasta> -e/--enzymes <enzyme1,enzyme2,...>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -e/--enzymes                one or more restriction
                                            enzyme names, comma-separated
                                            or specified multiple times
                                            (e.g., EcoRI,BamHI or
                                            -e EcoRI -e BamHI)
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-e", "--enzymes", type=str, action="append", required=True, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("text.restriction_sites", "RestrictionSites", args)

    @staticmethod
    def sample_sequences(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Randomly draw N sequences (or a percentage) from a
                FASTA file with an optional seed for reproducibility.
                Sampling is without replacement. Use -n/--number for
                an absolute count or -p/--percent for a percentage
                (default: 10 percent if neither is specified).

                Aliases:
                  sample_sequences, sample_seqs
                Command line interfaces:
                  bk_sample_sequences, bk_sample_seqs

                Usage:
                biokit sample_sequences <fasta> [-n/--number <int>]
                [-p/--percent <float>] [-s/--seed <int>]
                [-o/--output <file>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file (or "-" for
                                            stdin)

                -n, --number                absolute number of sequences
                                            to sample (mutually exclusive
                                            with --percent)

                -p, --percent               percentage of sequences to
                                            sample, 0-100 (default: 10)

                -s, --seed                  optional random seed for
                                            reproducible sampling

                -o, --output                output file path
                                            (default: stdout)
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-n", "--number", type=int, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-p", "--percent", type=float, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-s", "--seed", type=int, required=False, help=SUPPRESS
        )
        parser.add_argument(
            "-o", "--output", type=str, required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("text.sample_sequences", "SampleSequences", args)

    @staticmethod
    def shuffle_sequences(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Randomly shuffle nucleotide or amino acid order within
                each sequence while preserving composition. Useful for
                generating null distributions in motif finding, structure
                prediction, and statistical tests.

                Output will have the suffix ".shuffled.fa" unless
                the user specifies a different output file name.

                Aliases:
                  shuffle_sequences; shuffle_seqs
                Command line interfaces:
                  bk_shuffle_sequences; bk_shuffle_seqs

                Usage:
                biokit shuffle_sequences <fasta> [-o/--output <output_file>]
                [-s/--seed <seed>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -o/--output                 optional argument to write
                                            the shuffled fasta file
                                            to. Default output has the
                                            same name as the input file
                                            with the suffix ".shuffled.fa"
                                            added to it.

                -s/--seed                   optional random seed for
                                            reproducible shuffling
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-o", "--output", type=str, help=SUPPRESS)
        parser.add_argument("-s", "--seed", type=int, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("text.shuffle_sequences", "ShuffleSequences", args)

    @staticmethod
    def reorder_by_sequence_length(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Reorder FASTA file entries from the longest entry
                to the shortest entry.

                Aliases:
                  reorder_by_sequence_length, reorder_by_seq_len
                Command line interfaces:
                  bk_reorder_by_sequence_length, bk_reorder_by_seq_len

                Usage:
                biokit reorder_by_sequence_length <fasta> [-o/--output <output_file>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -o/--output                 optional argument to write
                                            the reordered fasta file to.
                                            Default output has the same
                                            name as the input file with
                                            the suffix ".reordered.fa" added
                                            to it.
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument("-o", "--output", type=str, required=False, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("text.reorder_by_sequence_length", "ReorderBySequenceLength", args)

    @staticmethod
    def sequence_complement(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Generates the sequence complement for all entries
                in a multi-FASTA file. To generate a reverse sequence
                complement, add the -r/--reverse argument.

                Aliases:
                  sequence_complement, seq_comp
                Command line interfaces:
                  bk_sequence_complement, bk_seq_comp

                Usage:
                biokit sequence_complement <fasta> [-r/--reverse]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -r/--reverse                if used, the reverse complement
                                            sequence will be generated
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-r", "--reverse", action="store_true", required=False, help=SUPPRESS
        )
        args = parser.parse_args(argv)
        _run_service("text.sequence_complement", "SequenceComplement", args)

    @staticmethod
    def sequence_length(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}

                Calculate sequence length of each FASTA entry.

                Aliases:
                  sequence_length, seq_len
                Command line interfaces:
                  bk_sequence_length, bk_seq_len

                Usage:
                biokit sequence_length <fasta> [-f/--format <tsv|json|yaml>]

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file

                -f/--format                 output format
                                            (tsv, json, yaml)
                                            Default: tsv
                """  # noqa
            ),
        )

        parser.add_argument("fasta", type=str, help=SUPPRESS)
        parser.add_argument(
            "-f",
            "--format",
            type=str,
            required=False,
            choices=["tsv", "json", "yaml"],
            help=SUPPRESS,
        )
        args = parser.parse_args(argv)
        _run_service("text.sequence_length", "SequenceLength", args)

    @staticmethod
    def single_line_to_multiple_line_fasta(argv):
        parser = ArgumentParser(
            **PARSER_KWARGS,
            description=textwrap.dedent(
                f"""\
                {help_header}
                Converts FASTA files with single lines per
                sequence to a FASTA file with the sequence
                on multiple lines. Each line will have 60
                characters following standard NCBI format.

                Aliases:
                  single_line_to_multiple_line_fasta, sl2ml
                Command line interfaces:
                  bk_single_line_to_multiple_line_fasta, bk_sl2ml

                Usage:
                biokit single_line_to_multiple_line_fasta <fasta>

                Options
                =====================================================
                <fasta>                     first argument after
                                            function name should be
                                            a fasta file
                """  # noqa
            ),
        )
        parser.add_argument("fasta", type=str, help=SUPPRESS)
        args = parser.parse_args(argv)
        _run_service("text.single_line_to_multiple_line_fasta", "SingleLineToMultipleLineFasta", args)


def main(argv=None):
    Biokit()


# Alignment-based functions
def alignment_length(argv=None):
    Biokit.alignment_length(sys.argv[1:])


def alignment_recoding(argv=None):
    Biokit.alignment_recoding(sys.argv[1:])


def alignment_summary(argv=None):
    Biokit.alignment_summary(sys.argv[1:])


def consensus_sequence(argv=None):
    Biokit.consensus_sequence(sys.argv[1:])


def constant_sites(argv=None):
    Biokit.constant_sites(sys.argv[1:])


def parsimony_informative_sites(argv=None):
    Biokit.parsimony_informative_sites(sys.argv[1:])


def position_specific_score_matrix(argv=None):
    Biokit.position_specific_score_matrix(sys.argv[1:])


def transition_transversion_ratio(argv=None):
    Biokit.transition_transversion_ratio(sys.argv[1:])


def variable_sites(argv=None):
    Biokit.variable_sites(sys.argv[1:])


# Coding sequences-based functions
def gc_content_first_position(argv=None):
    Biokit.gc_content_first_position(sys.argv[1:])


def gc_content_second_position(argv=None):
    Biokit.gc_content_second_position(sys.argv[1:])


def gc_content_third_position(argv=None):
    Biokit.gc_content_third_position(sys.argv[1:])


def gc_content_four_fold_degenerate_sites(argv=None):
    Biokit.gc_content_four_fold_degenerate_sites(sys.argv[1:])


def neutrality_plot(argv=None):
    Biokit.neutrality_plot(sys.argv[1:])


def parity_rule_2_plot(argv=None):
    Biokit.parity_rule_2_plot(sys.argv[1:])


def codon_matrix(argv=None):
    Biokit.codon_matrix(sys.argv[1:] if argv is None else argv)


def codon_profile(argv=None):
    Biokit.codon_profile(sys.argv[1:] if argv is None else argv)


def codon_contrast(argv=None):
    Biokit.codon_contrast(sys.argv[1:] if argv is None else argv)


def codon_usage_distance(argv=None):
    Biokit.codon_usage_distance(sys.argv[1:] if argv is None else argv)


def ortholog_codon_usage(argv=None):
    Biokit.ortholog_codon_usage(sys.argv[1:] if argv is None else argv)


def codon_entropy(argv=None):
    Biokit.codon_entropy(sys.argv[1:] if argv is None else argv)


def codon_report(argv=None):
    Biokit.codon_report(sys.argv[1:] if argv is None else argv)


def codon_correspondence(argv=None):
    Biokit.codon_correspondence(sys.argv[1:] if argv is None else argv)


def enc_prime(argv=None):
    Biokit.enc_prime(sys.argv[1:] if argv is None else argv)


def codon_usage(argv=None):
    Biokit.codon_usage(sys.argv[1:])


def effective_number_of_codons(argv=None):
    Biokit.effective_number_of_codons(sys.argv[1:])


def codon_adaptation_index(argv=None):
    Biokit.codon_adaptation_index(sys.argv[1:])


def gene_wise_relative_synonymous_codon_usage(argv=None):
    Biokit.gene_wise_relative_synonymous_codon_usage(sys.argv[1:])


def relative_synonymous_codon_usage(argv=None):
    Biokit.relative_synonymous_codon_usage(sys.argv[1:])


def translate_sequence(argv=None):
    Biokit.translate_sequence(sys.argv[1:])


# FASTQ-based functions
def fastq_read_lengths(argv=None):
    Biokit.fastq_read_lengths(sys.argv[1:])


def fastq_to_fasta(argv=None):
    Biokit.fastq_to_fasta(sys.argv[1:])


def subset_pe_fastq_reads(argv=None):
    Biokit.subset_pe_fastq_reads(sys.argv[1:])


def subset_se_fastq_reads(argv=None):
    Biokit.subset_se_fastq_reads(sys.argv[1:])


def trim_pe_adapters_fastq(argv=None):
    Biokit.trim_pe_adapters_fastq(sys.argv[1:])


def trim_pe_fastq(argv=None):
    Biokit.trim_pe_fastq(sys.argv[1:])


def trim_se_adapters_fastq(argv=None):
    Biokit.trim_se_adapters_fastq(sys.argv[1:])


def trim_se_fastq(argv=None):
    Biokit.trim_se_fastq(sys.argv[1:])


# genome-based functions
def assembly_curve(argv=None):
    Biokit.assembly_curve(sys.argv[1:])


def gc_content(argv=None):
    Biokit.gc_content(sys.argv[1:])


def genome_assembly_metrics(argv=None):
    Biokit.genome_assembly_metrics(sys.argv[1:])


def l50(argv=None):
    Biokit.l50(sys.argv[1:])


def l90(argv=None):
    Biokit.l90(sys.argv[1:])


def longest_scaffold(argv=None):
    Biokit.longest_scaffold(sys.argv[1:])


def n50(argv=None):
    Biokit.n50(sys.argv[1:])


def n90(argv=None):
    Biokit.n90(sys.argv[1:])


def number_of_large_scaffolds(argv=None):
    Biokit.number_of_large_scaffolds(sys.argv[1:])


def number_of_scaffolds(argv=None):
    Biokit.number_of_scaffolds(sys.argv[1:])


def sum_of_scaffold_lengths(argv=None):
    Biokit.sum_of_scaffold_lengths(sys.argv[1:])


# sequence-based functions
def character_frequency(argv=None):
    Biokit.character_frequency(sys.argv[1:])


def dinucleotide_odds(argv=None):
    Biokit.dinucleotide_odds(sys.argv[1:])


def nucleotide_skew(argv=None):
    Biokit.nucleotide_skew(sys.argv[1:] if argv is None else argv)


def faidx(argv=None):
    Biokit.faidx(sys.argv[1:])


def file_format_converter(argv=None):
    Biokit.file_format_converter(sys.argv[1:])


def genbank_to_fasta(argv=None):
    Biokit.genbank_to_fasta(sys.argv[1:])


def homopolymer_runs(argv=None):
    Biokit.homopolymer_runs(sys.argv[1:])


def kmer_frequency(argv=None):
    Biokit.kmer_frequency(sys.argv[1:])


def find_orfs(argv=None):
    Biokit.find_orfs(sys.argv[1:])


def multiple_line_to_single_line_fasta(argv=None):
    Biokit.multiple_line_to_single_line_fasta(sys.argv[1:])


def remove_fasta_entry(argv=None):
    Biokit.remove_fasta_entry(sys.argv[1:])


def remove_short_sequences(argv=None):
    Biokit.remove_short_sequences(sys.argv[1:])


def fasta_deduplication(argv=None):
    Biokit.fasta_deduplication(sys.argv[1:])


def melting_temperature(argv=None):
    Biokit.melting_temperature(sys.argv[1:])


def protein_charge(argv=None):
    Biokit.protein_charge(sys.argv[1:])


def protein_properties(argv=None):
    Biokit.protein_properties(sys.argv[1:])


def rename_fasta_entries(argv=None):
    Biokit.rename_fasta_entries(sys.argv[1:])


def restriction_sites(argv=None):
    Biokit.restriction_sites(sys.argv[1:])


def sample_sequences(argv=None):
    Biokit.sample_sequences(sys.argv[1:])


def shuffle_sequences(argv=None):
    Biokit.shuffle_sequences(sys.argv[1:])


def reorder_by_sequence_length(argv=None):
    Biokit.reorder_by_sequence_length(sys.argv[1:])


def sequence_complement(argv=None):
    Biokit.sequence_complement(sys.argv[1:])


def sequence_length(argv=None):
    Biokit.sequence_length(sys.argv[1:])


def single_line_to_multiple_line_fasta(argv=None):
    Biokit.single_line_to_multiple_line_fasta(sys.argv[1:])
