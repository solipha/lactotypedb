"""Single definition of the species-rank collapse used across the classifier.

16S resolves at species rather than subspecies, so every place that counts a compatible set or matches a
truth label folds an infraspecific epithet to the species binomial first. A
nominotypical autonym 'Genus species subsp. species' folds to 'Genus species' by the same structural
rule. Imported by classify.py and the builders of the conspecific set so a hand-rolled copy cannot
diverge from the pipeline's own transform.
"""
import re

_SUBSP = re.compile(r"\s+subsp\..*$")


def species_rank(name):
    """Fold an infraspecific label to its species binomial. '' and None -> ''."""
    return _SUBSP.sub("", (name or "").strip())


def epithet(name):
    """The specific epithet (second token of the species-rank binomial), or ''."""
    parts = species_rank(name).split()
    return parts[1] if len(parts) > 1 else ""
