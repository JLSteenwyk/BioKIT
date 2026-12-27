"""Recover the 96 teaching groups from Dhakad & Obbard v5. See README.md."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import file_digest, sha256
from io import StringIO, TextIOWrapper
from pathlib import Path
import tarfile

from Bio.Data.CodonTable import unambiguous_dna_by_id
from Bio.SeqIO.FastaIO import SimpleFastaParser


SPECIES = (
    "melanogaster", "simulans", "sechellia", "yakuba", "erecta", "ananassae",
    "pseudoobscura", "persimilis", "willistoni", "grimshawi", "virilis", "mojavensis",
)
TABLES = "215Fly_Orthogroups_tables"
ALIGNMENTS = "215Fly_HOG_Alignments"
ARCHIVES = {
    TABLES: "bf57bb61e8feda249e2c2b9c5d6c6adb5812dc9a070ef7ca47fb18a1560b2b35",
    ALIGNMENTS: "4c6ba99437fa164e70be0d4431c89a21382f40dfa7868817b51a15186da1b358",
}
CODE = unambiguous_dna_by_id[1]


def digest(label):
    return sha256(label.encode("ascii")).hexdigest()


def candidates(archive):
    """Keep a deterministic quarter of parent orthogroups, then check copy counts."""
    with tarfile.open(archive) as source:
        def read(name):
            data = source.extractfile(f"{TABLES}/{name}.tsv")
            return csv.DictReader(TextIOWrapper(data, encoding="utf-8"), delimiter="\t")

        parents = {row["HOG"]: row["OG"] for row in read("HOG_to_OG_table")}
        columns = ["DROSOPHILA_" + name.upper() for name in SPECIES]
        for row in read("HOG_filtered"):
            hog = row["HOG"]
            parent = parents[hog]
            if int(digest(parent)[:8], 16) % 4:
                continue
            genes = tuple(row[col].strip() for col in columns)
            if all(genes) and all("," not in g for g in genes) and len(set(genes)) == len(genes):
                yield hog, (parent, genes)


def read_members(data, genes):
    results = {}
    for header, sequence in SimpleFastaParser(StringIO(data.decode("ascii"))):
        gene = header.split()[0]
        if gene in genes:
            if gene in results:
                raise ValueError(f"Repeated sequence {gene}")
            results[gene] = sequence.upper()
    return results


def translated(gene, protein):
    """Return called residues. Keep ambiguous triplets masked in the selection check."""
    if not gene.strip("-") or len(gene) != 3 * len(protein):
        return None
    residues = []
    end = len(gene.rstrip("-"))
    for i, aa in enumerate(protein):
        codon = gene[3 * i:3 * i + 3]
        if "-" in codon or aa == "-":
            if codon != "---" or aa != "-":
                return None
            residues.append(None)
        elif codon in CODE.stop_codons:
            if 3 * (i + 1) != end or aa not in "*X":
                return None
            residues.append(None)
        else:
            residue = CODE.forward_table.get(codon)
            if residue and residue != aa:
                return None
            residues.append(residue)
    return residues


def eligible(genes, nt, aa):
    if nt.keys() != aa.keys() or not set(genes) <= nt.keys():
        return False
    if len({len(aa[g]) for g in genes}) != 1:
        return False
    residues = [translated(nt[g], aa[g]) for g in genes]
    if None in residues:
        return False
    conserved = Counter(column[0] for column in zip(*residues, strict=True)
                        if column[0] and column[0] not in "MW" and len(set(column)) == 1)
    return sum(n >= 4 for n in conserved.values()) >= 5


def panel(archive, groups):
    """Stream selected members only. Never unpack archive paths to disk."""
    pending = {}
    chosen = {}
    with tarfile.open(archive, "r|gz") as source:
        for item in source:
            if not item.isfile() or not item.name.endswith(("_NT.aln", "_AA.aln")):
                continue
            hog = Path(item.name).parent.name
            if hog not in groups:
                continue
            parent, genes = groups[hog]
            pair = pending.setdefault(hog, {})
            kind = item.name[-6:-4]
            if kind in pair:
                raise ValueError(f"Duplicate {kind} alignment for {hog}")
            pair[kind] = read_members(source.extractfile(item).read(), set(genes))
            if len(pair) == 2:
                del pending[hog]
                if parent in chosen and chosen[parent][0] < hog:
                    continue
                if eligible(genes, pair["NT"], pair["AA"]):
                    chosen[parent] = hog, genes, [pair["NT"][g].replace("-", "") for g in genes]
    if len(chosen) < 96:
        raise ValueError("Fewer than 96 eligible groups")
    selected = sorted(chosen, key=lambda og: digest("case-" + og))[:96]
    return [chosen[og] for og in sorted(selected)]


def write_inputs(out, records):
    out.mkdir(parents=True, exist_ok=False)
    with (out / "samples.tsv").open("w", newline="") as manifest, \
            (out / "orthogroups.tsv").open("w", newline="") as labels:
        manifest.write("sample_id\tfasta\tgenetic_code\n")
        labels.write("sample_id\tgene_id\torthogroup\n")
        for i, name in enumerate(SPECIES):
            path = out / f"{name}.fa.gz"
            manifest.write(f"{name}\t{path.name}\t1\n")
            with path.open("wb") as raw, gzip.GzipFile(
                    fileobj=raw, filename="", mode="wb", mtime=0, compresslevel=9) as fasta:
                for hog, ids, sequences in records:
                    fasta.write(f">{ids[i]}\n{sequences[i]}\n".encode("ascii"))
                    labels.write(f"{name}\t{ids[i]}\t{hog}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path, help="Directory containing the two v5 .tar.gz files")
    parser.add_argument("output", type=Path, help="A new directory for the 14 input files")
    args = parser.parse_args()
    paths = {key: args.archives / f"{key}.tar.gz" for key in ARCHIVES}
    for name, path in paths.items():
        with path.open("rb") as f:
            if file_digest(f, "sha256").hexdigest() != ARCHIVES[name]:
                raise ValueError(f"Unexpected SHA256 for {path}")
    records = panel(paths[ALIGNMENTS], dict(candidates(paths[TABLES])))
    write_inputs(args.output, records)
    print(f"Rebuilt {len(records)} groups for {len(SPECIES)} species in {args.output}")


if __name__ == "__main__":
    main()
