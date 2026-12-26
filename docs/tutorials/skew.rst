Compare nucleotide skew between strands
=======================================

Two sequences with the same GC content can have opposite GC skews.
Download the :download:`strand example FASTA </data/strand-example.fa>`.
Its first two records are reverse complements. The next two illustrate
balanced counts and an undefined ratio. This tutorial uses BioKIT 1.4.0
or newer, and PhyKIT 2.14.0 or newer for GC content
(``pip install "phykit>=2.14.0"``).

Compare composition with skew
-----------------------------

.. code-block:: shell

   phykit gc_content strand-example.fa -v

.. code-block:: text

   forward             0.5
   reverse_complement  0.5
   balanced            0.5
   at_only             0.0

GC content combines G and C. To see the difference between them, request
both skew metrics and the counts behind each ratio.

.. code-block:: shell

   biokit nt_skew strand-example.fa -v

.. code-block:: text

   seq_id              AT_skew  GC_skew  A  C  G  T
   forward             0.5      -0.5     3  3  1  1
   reverse_complement  -0.5     0.5      1  1  3  3
   balanced            0.0      0.0      1  1  1  1
   at_only             0.0      NA       1  0  0  1

For the forward strand, (G − C) / (G + C) is (1 − 3) / 4, or −0.5.
Reverse-complementing swaps G with C and A with T. Each defined skew
changes sign, while GC content stays the same. Keep strand orientations
consistent when comparing records.

Keep zero and missing values distinct
-------------------------------------

For ``balanced``, equal G and C counts give a defined skew of zero.
For ``at_only``, neither base occurs, so the denominator is zero.
Save only GC skew as JSON and keep records with a defined value.

.. code-block:: shell

   biokit nt_skew strand-example.fa -t gc -f json > gc-skew.json
   python - <<'PY'
   import json
   with open("gc-skew.json") as report:
       for record in json.load(report):
           if record["GC_skew"] is not None:
               print(record["seq_id"])
   PY

.. code-block:: text

   forward
   reverse_complement
   balanced

The JSON value ``null`` becomes ``None`` in Python. Testing explicitly
for a missing value retains the balanced record.
