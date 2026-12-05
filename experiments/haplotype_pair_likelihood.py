"""Research-only, truth-blind same-haplotype evidence for one read overlap.

The offset is 0-based relative to the first raw read. The alternate model
assumes a 1% per-site divergence prior; its odds are diagnostic, not calibrated
posterior probabilities or a production edge decision.
"""

from dataclasses import dataclass
from math import log

from anvaya.raw_consensus import DamageProfile, observation_likelihoods
from anvaya.reads import Read


@dataclass(frozen=True, slots=True)
class PairEvidence:
    overlap: int
    log_different_over_same: float
    max_site_log_different_over_same: float

    @property
    def decision(self):
        if self.log_different_over_same >= log(10):
            return "different"
        if self.log_different_over_same <= -log(10):
            return "same"
        return "unclassified"


def score_pair(left: Read, right: Read, offset: int, reverse: bool,
               profile: DamageProfile, divergence: float = .01) -> PairEvidence:
    """Compare shared latent bases with a sparse distinct-allele alternative."""
    if not 0 < divergence < 1:
        raise ValueError("divergence prior must be between zero and one")
    if left.qualities is None or right.qualities is None:
        raise ValueError("pair likelihood requires FASTQ qualities")
    start = max(0, offset)
    stop = min(len(left.sequence), offset + len(right.sequence))
    if start >= stop:
        raise ValueError("reads do not overlap")
    total = 0.0
    maximum = float("-inf")
    for position in range(start, stop):
        right_position = position - offset
        right_raw = (len(right.sequence) - 1 - right_position
                     if reverse else right_position)
        left_likelihood = observation_likelihoods(
            left.sequence[position], left.qualities[position], position,
            len(left.sequence), False, profile,
        )
        right_likelihood = observation_likelihoods(
            right.sequence[right_raw], right.qualities[right_raw], right_raw,
            len(right.sequence), reverse, profile,
        )
        same = sum(a * b for a, b in zip(left_likelihood, right_likelihood)) / 4
        distinct = sum(a * b for i, a in enumerate(left_likelihood)
                       for j, b in enumerate(right_likelihood) if i != j) / 12
        site = log(distinct / same)
        total += log(1 - divergence + divergence * distinct / same)
        maximum = max(maximum, site)
    return PairEvidence(stop - start, total, maximum)
