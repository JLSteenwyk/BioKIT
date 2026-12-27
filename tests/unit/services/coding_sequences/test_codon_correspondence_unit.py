import numpy as np
import pytest

from biokit.services.coding_sequences.codon_correspondence import ordination


def test_inertia_partition_and_reconstruction():
    # Orthogonal projection onto the complement of the amino acid subspace.
    rng = np.random.default_rng(72142)
    for k in [3, 8, 25]:
        table = rng.integers(1, 40, size=(k, 7)).astype(float)
        aa = list("KKIIIWM")
        incidence = np.array([[int(a == g) for g in "KIWM"] for a in aa])
        r, c, scores, loadings, lam, ordinary = ordination(table, aa, "within")
        chi = (table / table.sum() - np.outer(r, c)) / np.sqrt(np.outer(r, c))
        basis = np.sqrt(c[:, None]) * incidence
        projector = basis @ np.linalg.inv(basis.T @ basis) @ basis.T
        within = chi @ (np.eye(len(c)) - projector)
        between = chi @ projector
        assert ordinary == pytest.approx(lam.sum() + (between ** 2).sum())
        assert lam.sum() == pytest.approx((within ** 2).sum())
        reconstructed = ((scores * np.sqrt(r[:, None]) / np.sqrt(lam))
                         @ (loadings * np.sqrt(c[:, None])).T)
        np.testing.assert_allclose(reconstructed, within, atol=1e-13)
        # Only one two-codon and one three-codon family contribute.
        assert len(lam) == min(k - 1, 3)
        results = ordination(table * 7, aa, "within")
        np.testing.assert_allclose(results[4], lam, rtol=1e-11)


def test_invalid_margins():
    with pytest.raises(ValueError, match="one amino acid"):
        ordination(np.ones((2, 2)), ["K"], "ordinary")
    with pytest.raises(ValueError, match="positive margins"):
        ordination(np.array([[1.0, 0], [2, 0]]), ["K", "K"], "within")
