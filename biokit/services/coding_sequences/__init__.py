import importlib
from typing import Any

__all__ = [
    "CodonAdaptationIndex",
    "CodonMatrix",
    "CodonProfile",
    "CodonContrast",
    "CodonUsageDistance",
    "OrthologCodonUsage",
    "CodonEntropy",
    "CodonReport",
    "CodonCorrespondence",
    "EncPrime",
    "CodonUsage",
    "EffectiveNumberOfCodons",
    "GCContentFirstPosition",
    "GCContentFourFoldDegenerateSites",
    "GCContentSecondPosition",
    "GCContentThirdPosition",
    "GeneWiseRelativeSynonymousCodonUsage",
    "NeutralityPlot",
    "ParityRule2Plot",
    "RelativeSynonymousCodonUsage",
    "TranslateSequence",
]

_LAZY_IMPORTS = {
    "CodonAdaptationIndex": ".codon_adaptation_index",
    "CodonMatrix": ".codon_matrix",
    "CodonProfile": ".codon_profile",
    "CodonContrast": ".codon_contrast",
    "CodonUsageDistance": ".codon_usage_distance",
    "OrthologCodonUsage": ".ortholog_codon_usage",
    "CodonEntropy": ".codon_entropy",
    "CodonReport": ".codon_report",
    "CodonCorrespondence": ".codon_correspondence",
    "EncPrime": ".enc_prime",
    "CodonUsage": ".codon_usage",
    "EffectiveNumberOfCodons": ".effective_number_of_codons",
    "GCContentFirstPosition": ".gc_content_first_position",
    "GCContentFourFoldDegenerateSites": ".gc_content_four_fold_degenerate_sites",
    "GCContentSecondPosition": ".gc_content_second_position",
    "GCContentThirdPosition": ".gc_content_third_position",
    "GeneWiseRelativeSynonymousCodonUsage": ".gene_wise_relative_synonymous_codon_usage",
    "NeutralityPlot": ".neutrality_plot",
    "ParityRule2Plot": ".parity_rule_2_plot",
    "RelativeSynonymousCodonUsage": ".relative_synonymous_codon_usage",
    "TranslateSequence": ".translate_sequence",
}


def __getattr__(name: str) -> Any:
    if name in _LAZY_IMPORTS:
        module = importlib.import_module(_LAZY_IMPORTS[name], __name__)
        return getattr(module, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
