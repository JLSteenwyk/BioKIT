# Comparing codon usage in 12 fruit flies

Run the tutorial in an empty directory with Python 3.12 or newer and
[BioKIT](https://pypi.org/project/jlsteenwyk-biokit/1.5.0/) installed.
The short analysis uses the 14 included inputs. It needs no network access
or genome downloads. The manifest uses the species epithet as a short ID,
matching the DROSOPHILA_* columns of the source table. These labels follow
the dataset. The standard nuclear genetic code (1) applies to this exercise.

## Reproduce the comparison

Run from the unpacked `fly-codons` directory in your active environment.

```sh
python compare.py
```

This writes the input report, long codon table, four distance tables,
`pairs.tsv` and two figures (SVG and PDF) to `results/`. Repeating the command
replaces those results. Warnings about skipped ambiguous triplets are
expected. Run `python figures.py` to draw the plots again without rerunning
the distances. `SHA256SUMS` covers the supplied input files and scripts.
Use `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS` to verify them.

## Sources and reuse

Pankaj Dhakad and Darren Obbard (2026), *Comparative gene annotation and
orthology assignments across 301 species of Drosophilidae*, Zenodo, v5,
[doi.org/10.5281/zenodo.18453526](https://doi.org/10.5281/zenodo.18453526).
See [Dhakad, Kim, Petrov and Obbard (2026), PLOS Biology](https://doi.org/10.1371/journal.pbio.3003663)
for the resource and the [12-genome study](https://doi.org/10.1038/nature06341)
for the species panel. The included fly sequence and assignment data are a
subset of the 215-species collection within the resource. These data and
derived tables are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Please retain this credit, license link and description of changes when
sharing the example. The original authors do not endorse this exercise.
The teaching scripts use [BioKIT's MIT license](https://github.com/JLSteenwyk/BioKIT/blob/v1.5.0/LICENSE.md).
The download includes this notice in `LICENSE.md`. The sequence data and
derived tables retain the separate CC BY 4.0 terms above.

## Rebuild the inputs from the source archives (optional)

Download these two archives from [record 18453526](https://zenodo.org/records/18453526)
into a directory named `archives`. The short exercise does not use them.
Leave them compressed. The script reads selected members after verifying
both SHA-256 checksums listed in `rebuild.py`.

- [215Fly_Orthogroups_tables.tar.gz](https://zenodo.org/records/18453526/files/215Fly_Orthogroups_tables.tar.gz) (31.3 MB)
- [215Fly_HOG_Alignments.tar.gz](https://zenodo.org/records/18453526/files/215Fly_HOG_Alignments.tar.gz) (826.1 MB)

```sh
python rebuild.py archives rebuilt
```

Compare the TSV files and decompressed FASTA contents with the supplied
inputs. Compression headers and compressed bytes can vary by platform.

1. Read the original gene IDs from `HOG_filtered.tsv`. Use the parent OG
   in `HOG_to_OG_table.tsv` to sample reproducibly. Retain the quarter
   defined by interpreting the first eight hex digits of SHA-256 of the
   parent ID as an integer and taking remainder zero modulo four.
2. Require one member per species in that hierarchical orthogroup (HOG).
   Check nucleotide lengths and frame against protein alignments. Reject
   partial codon gaps, inconsistent translations and internal stops.
   Ambiguous codons cannot establish amino acid identity.
3. For selection, require at least five amino acids with multiple codons,
   each conserved across all 12 species at four or more aligned sites.
   Take the lexicographically first qualifying HOG per parent. Sort parents
   by SHA-256 of `case-` followed by the parent ID and retain the first 96.
4. Remove gaps from the original nucleotide alignments. Retain all ungapped
   positions, including sites outside the selection criterion, and preserve
   identifiers and ambiguous characters. Group by species, compress the
   FASTA files and write `samples.tsv` and `orthogroups.tsv`. No sequence
   was inferred or filled in. These trimmed fragments can lack terminal stops.

This selection favors widely retained, well-covered genes. These sequences
cannot represent all coding regions or establish a cause of codon bias.
