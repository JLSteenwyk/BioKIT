Choose a codon command
======================

Start with the unit you want to compare. A pooled sample, a gene and an
orthogroup give different answers even when they use the same sequences.
Each command below links to its options and output columns.

For the manifest commands, put one row per sample in a tab-separated
file with headers ``sample_id``, ``fasta`` and ``genetic_code``.
Use distinct sample IDs and unique gene IDs within each FASTA. Compare
files with the same codon assignments. The
:doc:`two-sample example <tutorials/codon-comparisons>`
includes a ready-to-use manifest.

Check and count
---------------

.. container:: docs-paths codon-choices

   Which records need inspection?
      :ref:`codon_report <cmd-codon-report>` with a manifest. Add
      ``--per-gene`` to locate incomplete frames, internal stops or
      unknown triplets. A missing terminal stop can be expected in
      a trimmed fragment.

   How do I make a codon table across species?
      :ref:`codon_matrix <cmd-codon-matrix>` with a manifest. Use
      ``--metric count`` for counts or ``--long`` for counts, family
      totals and relative synonymous codon usage (RSCU). Join by sample
      and codon.

   How evenly are synonyms used?
      :ref:`codon_entropy <cmd-codon-entropy>` with a manifest. In a
      supported family, normalized entropy runs from zero for a single
      observed codon to one for equal use. Check the family total.

Compare genes and samples
-------------------------

.. container:: docs-paths codon-choices

   Which genes differ in composition or bias?
      :ref:`codon_profile <cmd-codon-profile>` with a manifest. Read GC
      fractions, effective number of codons (ENC) and reference scores
      beside each gene's flags. A groups table and ``--summary`` give
      gene-level medians and quartiles.

   How do two gene sets differ within a sample?
      :ref:`codon_contrast <cmd-codon-contrast>` with a manifest, group
      assignments and two labels. Read the left minus right codon
      fraction within each family. More occurrences carry more weight.

   How different are whole samples?
      :ref:`codon_usage_distance <codon-distance>` with at least two
      samples in the manifest. Pool genes first. Larger distances mean
      less similar codon fractions over the shared families.

   How do I compare matched orthologs?
      :ref:`ortholog_codon_usage <cmd-ortholog-codon-usage>` with a
      manifest and orthogroup assignments. Read one distance per group
      and sample pair. Check missing members and extra copies before
      summarizing.

See how the two distance commands give different results
:doc:`using the same genes from 12 fruit fly species <tutorials/fly-codons>`.

Choose a reference or a model
-----------------------------

.. container:: docs-paths codon-choices

   How do my genes score against a separate collection?
      :ref:`grscu --reference <cmd-grscu>` takes a query FASTA and a
      compatible reference FASTA. Check the number of codons with
      reference scores. Use ``codon_profile --reference`` for several
      query files.

   Which codons contribute to variation across samples?
      :ref:`codon_correspondence <cmd-codon-correspondence>` with two
      or more samples in the manifest. The default isolates within-family
      variation. ``--analysis ordinary`` also includes differences in amino
      acid composition. Inspect contributions and rare counts.

   Can I adjust ENC for nucleotide composition?
      :ref:`enc_prime <cmd-enc-prime>` needs a manifest and a justified
      A, C, G, T background for each sample. Check family coverage and
      imputation. Without a defensible background, report ordinary ENC
      and composition separately.

Use :doc:`the command reference <usage/index>` for full syntax or
:doc:`the FAQ <frequently_asked_questions/index>` for input and installation help.
