Does pooling genes change codon usage distances?
================================================

Two species can use similar proportions of synonymous codons overall
while individual genes differ. Here we compare 12 fruit fly species
twice, using the same 96 groups of corresponding genes. What happens
when we pool the counts before computing a distance?

Download :download:`the fruit fly example </_build/flies/fly-codons.zip>`
into an empty directory. Use a Bash-compatible shell with
:doc:`BioKIT 1.5.0 or later installed </getting_started/index>`.
Run the blocks in order. The download includes all inputs and a
:ref:`one-command rerun <fly-rerun>` (about 0.5 MB in total).

Check the sample
----------------

.. code-block:: shell

   python -m zipfile -e fly-codons.zip .
   cd fly-codons
   biokit codon_report --manifest samples.tsv > report.tsv
   python - <<'PY'
   import csv
   with open("report.tsv") as f:
       rows = list(csv.DictReader(f, delimiter="\t"))
   print(len(rows), "samples")
   for field in ("records", "sense_codons", "unknown_triplets", "with_stop"):
       print(field, sum(int(row[field]) for row in rows))
   PY

.. code-block:: text

   12 samples
   records 1152
   sense_codons 561336
   unknown_triplets 8
   with_stop 0

The manifest links each short species name to a compressed FASTA and
the standard nuclear code (1). Each file holds 96 fragments with alignment
gaps removed. BioKIT reports the eight ambiguous triplets on standard
error and skips them in the counts. Trimming explains why a terminal
stop is not required here. Filtering for complete coding sequences
would leave no records.

Read a codon family
-------------------

.. code-block:: shell

   biokit codon_matrix --long \
     --manifest samples.tsv |
     awk -F '\t' 'NR == 1 || ($1 == "melanogaster" && $4 == "K") {
       print $3, $5, $6, $7
     }'

.. code-block:: text

   codon count family_total rscu
   AAA   624   2536         0.4921
   AAG   1912  2536         1.5079

The two lysine codons occur 2,536 times in *D. melanogaster*.
Equal use would give 1,268 of each. Dividing 624 by 1,268 gives
a relative synonymous codon usage (RSCU) of 0.4921 for AAA.
AAG is more common in this sample. These counts cannot explain why.
An unused codon in an observed family has zero RSCU. An absent family
has no denominator and returns ``NA``. See the
:doc:`small counting example <codon-comparisons>`.

Compare the same 66 pairs twice
-------------------------------

A **codon family** here consists of two or more codons for one amino
acid. Both commands compare the fractions within each family. The
:ref:`distance <codon-distance>` ranges from zero for identical fractions
to one for disjoint codon use in every retained family.

* **Pool first.** ``codon_usage_distance`` combines counts across genes
  within each species. Genes with more occurrences of a given amino
  acid contribute more to its fractions.
* **Match first.** ``ortholog_codon_usage`` compares corresponding
  fragments within each orthogroup. Then take the median of those
  distances for the species pair. Each usable group contributes one distance.

The first pass requires at least four observations of the amino acid
on each side. The second lowers the minimum to one. Both give each
qualifying family equal weight. ``orthogroups.tsv`` assigns one gene
per species to each group. BioKIT uses the supplied assignments.

.. code-block:: shell

   mkdir -p results
   for n in 4 1; do
     biokit codon_usage_distance \
       --manifest samples.tsv \
       --weight equal \
       --min-family "$n" \
       > "results/pooled-$n.tsv"
     biokit ortholog_codon_usage \
       --manifest samples.tsv \
       --orthogroups orthogroups.tsv \
       --weight equal \
       --min-family "$n" \
       > "results/groups-$n.tsv"
   done
   python compare.py --from-tables

.. code-block:: text

   Minimum per family: 4
     Pooled median     0.08563
     Matched median    0.23877
     Pooled smaller    66/66
     Group comparisons 6336
     Families used     9-18
   Minimum per family: 1
     Pooled median     0.08563
     Matched median    0.24656
     Pooled smaller    66/66
     Group comparisons 6336
     Families used     16-18
   Tables and plots in results/

**The pooled distance was smaller in all 66 pairs.** At four observations,
the median pooled distance was 0.08563. The median of the 66 pair-specific
orthogroup medians was 0.23877. Lowering the threshold left the pooled
median unchanged but increased the second summary to 0.24656. With small
counts, a single observation can shift a codon fraction considerably.

Follow one pair
---------------

Use both sample IDs as the key. Within the matched table, also use the
orthogroup ID. The supplied script checks the individual gene IDs against
the assignment table. Joining by row position would mix different groups.

.. code-block:: shell

   python - <<'PY'
   import csv
   from statistics import median
   def pair(table):
       with open("results/" + table + "-4.tsv") as f:
           for r in csv.DictReader(f, delimiter="\t"):
               if (r["sample_a"], r["sample_b"]) == ("melanogaster", "simulans"):
                   yield r
   pooled, = pair("pooled")
   groups = {r["orthogroup"]: float(r["distance"])
             for r in pair("groups") if r["status"] == "ok"}
   print("pooled", pooled["distance"])
   print(len(groups), "groups, median", round(median(groups.values()), 5))
   PY

.. code-block:: text

   pooled 0.01771408
   96 groups, median 0.08925

In *D. melanogaster* and *D. simulans*, the pooled codon fractions
look similar. Differences in individual genes can cancel when counts
are combined. The two calculations can also use different families.
All 18 families passed the pooled threshold. Only 11 to 18 passed
within individual groups for this pair.

Read the figures
----------------

.. figure:: /_build/flies/pooled.svg
   :alt: Symmetric distance heatmap. The darkest cells involve D. willistoni. D. persimilis and D. pseudoobscura form the lightest pair.
   :class: fly-plot
   :width: 100%

   **Pooled distances at a minimum count of four.** Use the row numbers
   to identify columns. The white diagonal omits self-comparisons.
   The smallest distance is 0.00369 (*D. persimilis* and *D. pseudoobscura*).
   The largest is 0.22964 (*D. erecta* and *D. willistoni*).
   These are differences in codon usage in this panel. They do not estimate evolutionary time.

:download:`Heatmap as SVG </_build/flies/pooled.svg>` ·
:download:`Print PDF </_build/flies/pooled.pdf>`

.. figure:: /_build/flies/paired.svg
   :alt: All 66 species pairs lie above the equality line. Triangles mark pairs involving D. willistoni.
   :class: fly-plot
   :width: 100%

   **Each mark represents the same pair on both axes.** Above the dashed
   line, the median across orthogroups exceeds the pooled distance.
   Triangles identify pairs involving *D. willistoni*, species 11 in the
   heatmap. Both figures show the observed portion of the distance scale.

:download:`Paired plot as SVG </_build/flies/paired.svg>` ·
:download:`Print PDF </_build/flies/paired.pdf>` ·
:download:`Table for both figures and thresholds </data/flies/pairs.tsv>`

Check what the result supports
------------------------------

All 6,336 expected group comparisons (96 × 66) were usable at each
threshold. None was missing or excluded for multiple copies. At four,
the number of qualifying families per group comparison ranged from
9 to 18 across the panel. At one, it ranged from 16 to 18. See the
coverage and exclusion columns of ``results/pairs.tsv`` before interpreting
a distance. The script stops on a missing row or inconsistent gene ID.

Pooling answers a question about overall composition. The matched
summary describes a typical group among these selected fragments.
Finite counts and changes in family coverage can produce a gap between
the summaries. The 66 pairs share species and evolutionary history.
Treat them as descriptive comparisons. They do not establish selection
or explain why one species differs from another.

.. _fly-rerun:

Regenerate the example
----------------------

After unpacking, run this single command inside ``fly-codons`` to rebuild
all tables and figures. It replaces the example outputs in ``results/``.

.. code-block:: shell

   python compare.py

.. code-block:: text
   :class: output-excerpt

   Minimum per family: 4
     Pooled median     0.08563
     Matched median    0.23877

For other questions, :doc:`choose a codon command </codon-guide>`
or read the :ref:`orthogroup options <cmd-ortholog-codon-usage>`.

Data and scope
--------------

The observed fragments and group assignments come from
`Dhakad and Obbard, Zenodo v5 <https://doi.org/10.5281/zenodo.18453526>`_
under `CC BY 4.0 <https://creativecommons.org/licenses/by/4.0/>`_.
The `resource paper <https://doi.org/10.1371/journal.pbio.3003663>`_
describes the annotations. The authors' identifiers are retained.
For this exercise we chose groups with one copy per species and
at least five amino acids with four conserved positions each. This
favors widely retained proteins. We removed alignment gaps, kept all
remaining positions and used the source species labels. The download
includes attribution, checksums, selection details and an optional
script to rebuild the subset from the public data.
