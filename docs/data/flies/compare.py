"""Run the fly tutorial, or summarize the four TSV files made in the walkthrough."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
from math import isfinite
from pathlib import Path
from statistics import median
import subprocess


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def keyed(records, fields):
    result = {}
    for row in records:
        key = tuple(row[field] for field in fields)
        if key in result:
            raise ValueError(f"Repeated key {key}")
        result[key] = row
    return result


def summarize(pooled, groups, assignments, samples, minimum):
    """Return one record per unordered sample pair, counting every exclusion."""
    if len(set(samples)) != len(samples):
        raise ValueError("Duplicate sample name")
    pairs = list(combinations(sorted(samples), 2))
    pair_fields = ("sample_a", "sample_b")
    pools = keyed(pooled, pair_fields)
    matched = keyed(groups, (*pair_fields, "orthogroup"))
    if set(pools) != set(pairs):
        raise ValueError("Missing or unexpected pooled pair")

    members = defaultdict(list)
    for row in assignments:
        members[row["orthogroup"], row["sample_id"]].append(row["gene_id"])
    group_ids = sorted({group for group, sample in members})
    if len(matched) != len(pairs) * len(group_ids):
        raise ValueError("Incomplete orthogroup grid")

    for a, b in pairs:
        pool = pools[a, b]
        scores = []
        coverage = []
        status = Counter()
        for group in group_ids:
            if (a, b, group) not in matched:
                raise ValueError(f"Missing row for {a}, {b}, {group}")
            row = matched[a, b, group]
            for sample, side in ((a, "a"), (b, "b")):
                ids = members[group, sample]
                if (int(row["copies_" + side]) != len(ids) or
                        (len(ids) == 1 and row["gene_" + side] != ids[0])):
                    raise ValueError(f"Gene mismatch in {sample}, {group}")
            if row["paralogs"] != "exclude":
                raise ValueError("Use the default single-copy comparison")
            if row["status"] not in {"ok", "missing_member", "multiple_copies", "no_usable_member", "no_shared_support"}:
                raise ValueError(f"Unknown status in {group}")
            status[row["status"]] += 1
            if row["status"] == "ok":
                scores.append(float(row["distance"]))
                coverage.append(int(row["families_used"]))
        if pool["status"] != "ok" or not scores:
            raise ValueError(f"No comparison for {a} and {b}")
        if any(not isfinite(d) or not 0 <= d <= 1 for d in [*scores, float(pool["distance"])]):
            raise ValueError(f"Invalid distance for {a} and {b}")
        yield dict(
            sample_a=a, sample_b=b, min_family=minimum,
            pooled=float(pool["distance"]), pooled_families=int(pool["families_used"]),
            group_median=round(median(scores), 9), valid_groups=len(scores),
            min_families=min(coverage), max_families=max(coverage),
            missing=status["missing_member"], multicopy=status["multiple_copies"],
            unusable=status["no_usable_member"], unsupported=status["no_shared_support"],
        )


def read_distances(path, minimum):
    for row in rows(path):
        if int(row["min_family"]) != minimum or row["weight"] != "equal":
            raise ValueError(f"Inconsistent threshold or weighting in {path}")
        yield row


def run_biokit(output):
    """Save the same unfiltered tables that the tutorial creates at the shell."""
    def run(command, name, *options):
        with (output / name).open("w") as file:
            subprocess.run(["biokit", command, "--manifest", "samples.tsv", *options],
                           stdout=file, check=True)

    run("codon_report", "report.tsv")
    run("codon_matrix", "codons.tsv", "--long")
    for n in ("4", "1"):
        options = ["--min-family", n, "--weight", "equal"]
        run("codon_usage_distance", f"pooled-{n}.tsv", *options)
        run("ortholog_codon_usage", f"groups-{n}.tsv", "--orthogroups", "orthogroups.tsv", *options)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-tables", action="store_true",
                        help="Use the four distance files already in results/")
    args = parser.parse_args()
    output = Path("results")
    output.mkdir(exist_ok=True)
    if not args.from_tables:
        run_biokit(output)

    samples = [row["sample_id"] for row in rows(Path("samples.tsv"))]
    assignments = list(rows(Path("orthogroups.tsv")))
    comparisons = []
    for n in (4, 1):
        pairs = list(summarize(
            read_distances(output / f"pooled-{n}.tsv", n),
            read_distances(output / f"groups-{n}.tsv", n),
            assignments, samples, n,
        ))
        comparisons.extend(pairs)
        smaller = sum(r["pooled"] < r["group_median"] for r in pairs)
        low = min(r["min_families"] for r in pairs)
        high = max(r["max_families"] for r in pairs)
        print(f"Minimum per family: {n}")
        print(f"  Pooled median     {median(r['pooled'] for r in pairs):.5f}")
        print(f"  Matched median    {median(r['group_median'] for r in pairs):.5f}")
        print(f"  Pooled smaller    {smaller}/{len(pairs)}")
        print(f"  Group comparisons {sum(r['valid_groups'] for r in pairs)}")
        print(f"  Families used     {low}-{high}")
    with (output / "pairs.tsv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=comparisons[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(comparisons)

    from figures import plot
    plot(output / "pairs.tsv", output)
    print("Tables and plots in results/")


if __name__ == "__main__":
    main()
