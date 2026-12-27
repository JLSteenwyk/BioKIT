"""A valid-looking distance from the wrong gene must not enter a summary."""
import pytest

from docs.data.flies.compare import summarize


def test_tutorial_grid_rejects_missing_duplicate_and_wrong_genes():
    assignments = [dict(sample_id=s, gene_id=s + "1", orthogroup="g") for s in "ab"]
    pool = dict(sample_a="a", sample_b="b", distance="0.5", status="ok", families_used=2)
    group = dict(pool, orthogroup="g", gene_a="a1", gene_b="b1",
                 copies_a=1, copies_b=1, paralogs="exclude")

    def results(pools, groups):
        return list(summarize(pools, groups, assignments, ["b", "a"], 4))

    assert results([pool], [group])[0]["valid_groups"] == 1
    with pytest.raises(ValueError, match="pooled pair"):
        results([], [group])
    with pytest.raises(ValueError, match="Incomplete orthogroup"):
        results([pool], [])
    with pytest.raises(ValueError, match="Repeated key"):
        results([pool], [group, group])
    with pytest.raises(ValueError, match="Gene mismatch"):
        results([pool], [dict(group, gene_b="a1")])
