"""Count-based correspondence analysis, optionally within amino acids."""

from argparse import Namespace
from collections.abc import Iterator

import numpy as np
from numpy.typing import NDArray

from .comparative import Row, Sample, Table, pooled_counts, read_manifest, write_rows


type Array = NDArray[np.float64]


def ordination(
    counts: Array, amino_acids: list[str], analysis: str,
) -> tuple[Array, Array, Array, Array, Array, float]:
    """SVD of the chi-square residuals. Only positive margins are allowed."""
    if counts.ndim != 2 or len(amino_acids) != counts.shape[1]:
        raise ValueError("expected one amino acid per column of the count matrix")
    if np.any(counts < 0) or np.any(counts.sum(1) <= 0) or np.any(counts.sum(0) <= 0):
        raise ValueError("correspondence analysis requires counts with positive margins")
    p = counts / counts.sum()
    rows = p.sum(axis=1)
    cols = p.sum(axis=0)
    independent = np.outer(rows, cols)
    scale = np.sqrt(independent)
    residual = (p - independent) / scale
    ordinary_inertia = float(np.sum(residual ** 2))
    if analysis == "within":
        # Replace the row independence expectation by each row's own amino
        # acid mass times the corresponding pooled synonymous frequencies.
        # Retain the original row and column masses in the chi-square metric.
        for aa in sorted(set(amino_acids)):
            mask = np.asarray(amino_acids) == aa
            expected = np.outer(p[:, mask].sum(axis=1), cols[mask] / cols[mask].sum())
            residual[:, mask] = (p[:, mask] - expected) / scale[:, mask]

    u, singular, vt = np.linalg.svd(residual, full_matrices=False)
    keep = singular > max(residual.shape) * np.finfo(float).eps * max(1.0, float(singular[0])) * 8
    if not keep.any():
        raise ValueError(f"no variation for {analysis} correspondence analysis")
    u, singular, vt = u[:, keep], singular[keep], vt[keep, :]
    for k, loadings in enumerate(vt):
        # Fix arbitrary axis sign at the first largest absolute codon loading.
        pivot = np.flatnonzero(np.isclose(abs(loadings), max(abs(loadings)), rtol=1e-12, atol=0))[0]
        if loadings[pivot] < 0:
            u[:, k] *= -1
            vt[k, :] *= -1
    row_scores = (u * singular) / np.sqrt(rows[:, None])
    col_scores = (vt.T * singular) / np.sqrt(cols[:, None])
    return rows, cols, row_scores, col_scores, singular ** 2, ordinary_inertia


def coordinates(
    samples: list[Sample], table: Table, analysis: str, axes: int,
) -> Iterator[Row]:
    codons = sorted(c for c, aa in table.items() if aa != "*")
    if len(samples) < 2:
        raise ValueError("correspondence analysis requires at least two samples")
    matrix = np.empty((len(samples), len(codons)), dtype=float)
    for i, sample in enumerate(samples):
        counts = pooled_counts(sample.fasta, table)
        matrix[i] = [counts[c] for c in codons]
        if not matrix[i].any():
            raise ValueError(f"{sample.sample_id}: no recognized sense codons")
    active = matrix.sum(axis=0) > 0
    active_codons = [c for c, used in zip(codons, active, strict=True) if used]
    amino_acids = [table[c] for c in active_codons]
    r, c, x, y, eigenvalues, ordinary = ordination(matrix[:, active], amino_acids, analysis)
    inertia = float(eigenvalues.sum())
    for axis, eigenvalue in enumerate(eigenvalues[:axes]):
        common: Row = {
            "analysis": analysis, "axis": axis + 1,
            "eigenvalue": float(eigenvalue), "inertia_fraction": float(eigenvalue / inertia),
            "total_inertia": inertia, "ordinary_inertia": ordinary, "active_codons": len(active_codons),
        }
        for kind, ids, masses, scores in (
            ("sample", [s.sample_id for s in samples], r, x),
            ("codon", active_codons, c, y),
        ):
            for i, key in enumerate(ids):
                score = float(scores[i, axis])
                mass = float(masses[i])
                yield {
                    **common, "kind": kind, "id": key,
                    "genetic_code": samples[i].genetic_code if kind == "sample" else None,
                    "amino_acid": table[key] if kind == "codon" else None,
                    "mass": mass, "coordinate": score,
                    "contribution": float(mass * score ** 2 / eigenvalue),
                }


class CodonCorrespondence:
    def __init__(self, args: Namespace) -> None:
        self.args = args

    def run(self) -> None:
        if self.args.axes < 1:
            raise ValueError("--axes must be positive")
        samples, table = read_manifest(self.args.manifest)
        write_rows(coordinates(samples, table, self.args.analysis, self.args.axes), self.args.format)
