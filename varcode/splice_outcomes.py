# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Multi-effect candidate model for splice-disrupting variants â€” see
openvax/varcode#262.

When a variant disrupts a splice signal, the downstream protein
outcome is not deterministic from DNA alone. Instead of forcing a
single Effect, this module wraps splice effects in a
:class:`SpliceOutcomeSet` carrying multiple :class:`SpliceCandidate`
outcomes with rough plausibility scores.

Limitations of this prototype (documented openly so callers know what
the scores mean):

* Plausibility values are **hand-tuned heuristics**, not real
  probabilities. They are derived from rough literature consensus
  about which outcomes dominate at canonical donor/acceptor positions
  vs exonic splice sites vs flanking signals. Real scoring requires
  models like SpliceAI/SpliceTransformer or RNA evidence.
* :class:`SpliceOutcome.EXON_SKIPPING` and :class:`SpliceOutcome.NORMAL_SPLICING`
  produce concrete mutant protein sequences using the cDNA already
  available from PyEnsembl.
* :class:`SpliceOutcome.INTRON_RETENTION` and the cryptic-splice outcomes
  produce candidates with a predicted-class label
  (e.g. "likely PrematureStop") but no exact mutant protein. They
  require intron / flanking genomic sequence that PyEnsembl does
  not cache by default. A future PR with genomic-FASTA support
  would fill these in.
* EXON_SKIPPING candidates expose the :class:`~varcode.MutantTranscript`
  they were derived from via :attr:`SpliceCandidate.mutant_transcript`.
  The stub candidates (INTRON_RETENTION, CRYPTIC_*) and NORMAL_SPLICING
  carry ``None`` â€” the former until genomic-FASTA ingestion (#296)
  wires in intron / flanking sequence, the latter because their
  coding impact is already fully described by the underlying
  coding effect on :attr:`~SpliceCandidate.coding_effect`.
"""

from dataclasses import dataclass
from enum import Enum
from typing import Optional

from serializable import DataclassSerializable

from .effects.classify import classify_from_protein_diff
from .effects.codon_tables import codon_table_for_transcript, translate_sequence
from .effects.effect_classes import (
    ExonLoss,
    ExonicSpliceSite,
    Intronic,
    IntronicSpliceSite,
    MultiOutcomeEffect,
    MutationEffect,
    PredictedCrypticSpliceSite,
    PredictedIntronRetention,
    SpliceAcceptor,
    SpliceDonor,
)
from .mutant_transcript import MutantTranscript, TranscriptEdit
from .outcomes import Outcome


class SpliceOutcome(Enum):
    """Possible biological outcome when a splice signal is disrupted."""

    NORMAL_SPLICING = "normal_splicing"
    """The disruption is partial or leaky; canonical splicing still
    occurs and the variant's effect is whatever the underlying
    nucleotide change produces (substitution, frameshift, etc.)."""

    EXON_SKIPPING = "exon_skipping"
    """The spliceosome can't recognize the disrupted donor/acceptor
    and skips the entire affected exon. The flanking exons join
    directly. If the skipped exon is divisible by 3, the result is
    an in-frame deletion of those amino acids; otherwise a frameshift."""

    INTRON_RETENTION = "intron_retention"
    """The spliceosome fails entirely; the intron stays in the
    transcript. Almost always produces a premature stop codon
    within the intronic sequence."""

    CRYPTIC_DONOR = "cryptic_donor"
    """A nearby weak GT donor site is used instead of the disrupted
    canonical one. Truncates or extends the affected exon."""

    CRYPTIC_ACCEPTOR = "cryptic_acceptor"
    """A nearby weak AG acceptor site is used instead of the
    disrupted canonical one. Truncates or extends the affected exon."""


@dataclass(frozen=True)
class SpliceCandidate(DataclassSerializable):
    """One possible outcome of a splice-disrupting variant.

    Plausibility is a rough hand-tuned score, not a probability.
    Use the relative ordering of candidates rather than the absolute
    values for downstream filtering.

    Serialization is inherited from
    :class:`~serializable.DataclassSerializable`; ``to_json`` /
    ``from_json`` round-trip the ``coding_effect`` polymorphically
    via the standard ``__class__`` / ``__module__`` stamping from
    ``serializable.helpers``.
    """

    outcome: SpliceOutcome
    plausibility: float
    description: str
    """Human-readable summary of the outcome."""

    coding_effect: Optional[MutationEffect] = None
    """Concrete coding effect (Substitution, Deletion, FrameShift,
    PrematureStop, etc.) when computable. None for candidates whose
    protein math requires intron/flanking sequence we don't have
    cached (intron retention, cryptic splice)."""

    predicted_class_name: Optional[str] = None
    """When ``coding_effect`` is None, the predicted Effect class name
    (e.g. ``'PrematureStop'``) inferred from the outcome and exon
    properties. Useful for filtering downstream."""

    mutant_transcript: Optional[MutantTranscript] = None
    """The assembled mutant transcript for this outcome (#305). Populated
    for candidates where varcode can materialize the post-splicing cDNA
    from cached transcript sequence (EXON_SKIPPING); ``None`` for
    candidates that need genomic intron / flanking sequence to resolve
    (INTRON_RETENTION, CRYPTIC_*) â€” those become populated when
    genomic-FASTA ingestion lands (#296). Downstream consumers that
    want to reason about the full cDNA / protein read this directly
    instead of re-deriving from ``coding_effect`` fields."""

    @property
    def has_protein(self) -> bool:
        pass

    @property
    def short_description(self) -> str:
        pass

    def to_dict(self):
        """Emit the dataclass fields with :class:`SpliceOutcome`
        converted to its string value. ``python-serializable`` has no
        built-in enum branch in
        :func:`~serializable.helpers.to_serializable_repr`, so we
        stringify here to keep the JSON round-trip stable. Any
        future dataclass field typed as an :class:`Enum` will need
        the same treatment until the upstream helper grows an
        enum branch (#343).
        """
        pass

    @classmethod
    def from_dict(cls, state_dict):
        """Inverse of :meth:`to_dict`: reparse the string
        ``outcome`` into the :class:`SpliceOutcome` enum before
        delegating to the dataclass constructor (#343)."""
        pass


class SpliceOutcomeSet(MultiOutcomeEffect):
    """A splice-disrupting variant's effect, expressed as a set of
    plausible outcomes rather than a single Effect.

    Implements the :class:`MultiOutcomeEffect` protocol: downstream
    consumers can write ``isinstance(effect, MultiOutcomeEffect)`` to
    catch this and any future multi-outcome wrapper (RNA evidence,
    germline-aware, etc.) uniformly â€” see #299.

    For back-compat, :attr:`short_description` delegates to the most
    plausible candidate. Callers that want all candidates iterate
    :attr:`candidates`.

    Constructed by :func:`enumerate_splice_outcomes` when a caller
    passes ``splice_outcomes=True`` to ``Variant.effects()`` or
    ``VariantCollection.effects()``.
    """

    def __init__(self, variant, transcript, candidates, disrupted_signal_class=None):
        MultiOutcomeEffect.__init__(self, variant)
        self.transcript = transcript
        # Sort candidates by plausibility descending so .candidates[0]
        # is always the most likely.
        self.candidates = tuple(sorted(
            candidates, key=lambda c: c.plausibility, reverse=True))
        # Class of the original splice-disrupting effect this set
        # replaced (SpliceDonor, SpliceAcceptor, ExonicSpliceSite, or
        # IntronicSpliceSite). Used for priority lookup.
        self.disrupted_signal_class = disrupted_signal_class

    # Serialization is inherited from Serializable (the base of
    # MutationEffect). to_dict emits {variant, transcript, candidates,
    # disrupted_signal_class} via introspection; to_serializable_repr
    # recursively handles nested MutationEffects, SpliceCandidate
    # dataclasses, and the disrupted_signal_class type object via
    # serializable.helpers' standard __class__ / __module__ stamping
    # (#343).

    @property
    def priority_class(self):
        """Delegate priority lookup to the disrupted-signal class so a
        SpliceOutcomeSet sorts as if it were the original splice effect.

        Read by :func:`varcode.effects.effect_priority`.
        """
        pass

    @property
    def most_likely(self) -> SpliceCandidate:
        pass

    @property
    def outcomes(self):
        """Unified :class:`~varcode.Outcome` view over :attr:`candidates`
        (#339).

        Each outcome's ``effect`` is guaranteed to be a real
        :class:`MutationEffect` â€” for candidates whose protein math
        requires genomic sequence we don't cache (intron retention,
        cryptic splice), the effect is a
        :class:`PredictedIntronRetention` or
        :class:`PredictedCrypticSpliceSite` placeholder with
        ``mutant_protein_sequence = None`` instead of ``None`` itself.

        ``evidence`` carries the :class:`SpliceOutcome` enum under key
        ``"splice_outcome"`` so splice-aware consumers can still
        dispatch on the biological outcome kind without reaching
        back into :attr:`candidates`.
        """
        pass

    def _outcome_effect(self, candidate):
        """Return the :class:`MutationEffect` that backs ``candidate``
        for :attr:`outcomes`. Falls back to placeholder classes when
        the candidate has no computable ``coding_effect``.
        """
        pass

    @property
    def alternate_effect(self):
        """Back-compat shim matching :attr:`ExonicSpliceSite.alternate_effect`.

        Resolves to the ``coding_effect`` of the ``NORMAL_SPLICING``
        candidate â€” i.e. "the coding change that applies when
        splicing proceeds normally." Returns ``None`` when the
        ``NORMAL_SPLICING`` candidate has no coding_effect (e.g. the
        variant is intronic and has no underlying coding change) or
        when the outcome set doesn't include ``NORMAL_SPLICING``.
        """
        pass

    @property
    def candidate_proteins(self):
        """Mapping from each :class:`SpliceOutcome` to its computed
        mutant protein sequence (empty string when the protein is not
        computable from cDNA alone â€” i.e. intron retention and
        cryptic splice).
        """
        pass

    @property
    def mutant_protein_sequences(self):
        """Set of distinct non-empty mutant protein sequences across
        all candidates.
        """
        pass

    @property
    def short_description(self) -> str:
        pass

    def __str__(self) -> str:
        return "SpliceOutcomeSet(variant=%s, transcript=%s, candidates=[%s])" % (
            self.variant,
            getattr(self.transcript, "name", None),
            ", ".join(c.short_description for c in self.candidates),
        )

    def __repr__(self) -> str:
        return str(self)


# ---------------------------------------------------------------------
# Plausibility tables.
#
# Hand-tuned heuristics. The numbers don't need to be precise â€” what
# matters is the relative ordering. Documented openly so reviewers and
# callers know what to expect. See module docstring for the limitation.
# ---------------------------------------------------------------------


# Disrupted canonical donor (intronic +1/+2): exon skipping dominates,
# intron retention common, leaky normal splicing rare.
_PLAUSIBILITY_SPLICE_DONOR = {
    SpliceOutcome.EXON_SKIPPING: 0.50,
    SpliceOutcome.INTRON_RETENTION: 0.30,
    SpliceOutcome.CRYPTIC_DONOR: 0.10,
    SpliceOutcome.NORMAL_SPLICING: 0.10,
}

# Disrupted canonical acceptor (intronic -1/-2): same rough
# distribution as donor.
_PLAUSIBILITY_SPLICE_ACCEPTOR = {
    SpliceOutcome.EXON_SKIPPING: 0.50,
    SpliceOutcome.INTRON_RETENTION: 0.30,
    SpliceOutcome.CRYPTIC_ACCEPTOR: 0.10,
    SpliceOutcome.NORMAL_SPLICING: 0.10,
}

# Disrupted exonic splice site (last 3 of exon): often splicing still
# proceeds (the disruption is in the exon, where the spliceosome can
# tolerate more variation), so normal splicing is more competitive.
_PLAUSIBILITY_EXONIC_SPLICE_SITE = {
    SpliceOutcome.NORMAL_SPLICING: 0.50,
    SpliceOutcome.EXON_SKIPPING: 0.30,
    SpliceOutcome.CRYPTIC_DONOR: 0.15,
    SpliceOutcome.INTRON_RETENTION: 0.05,
}

# Intronic splice site (positions +3 to +6 or -3): less critical
# region; normal splicing dominates. Two variants â€” donor-side (+3 to +6)
# and acceptor-side (-3) â€” which differ only in the cryptic direction.
_PLAUSIBILITY_INTRONIC_SPLICE_SITE_DONOR = {
    SpliceOutcome.NORMAL_SPLICING: 0.70,
    SpliceOutcome.EXON_SKIPPING: 0.20,
    SpliceOutcome.INTRON_RETENTION: 0.05,
    SpliceOutcome.CRYPTIC_DONOR: 0.05,
}

_PLAUSIBILITY_INTRONIC_SPLICE_SITE_ACCEPTOR = {
    SpliceOutcome.NORMAL_SPLICING: 0.70,
    SpliceOutcome.EXON_SKIPPING: 0.20,
    SpliceOutcome.INTRON_RETENTION: 0.05,
    SpliceOutcome.CRYPTIC_ACCEPTOR: 0.05,
}

# Order matters for isinstance matching: more specific classes first.
# SpliceDonor and SpliceAcceptor are subclasses of IntronicSpliceSite
# (see effect_classes.py), so they must be checked before the
# IntronicSpliceSite fallback in _plausibility_table_for â€” otherwise
# a SpliceDonor would incorrectly fall into the intronic-window table.
# IntronicSpliceSite itself is deliberately held out of this tuple and
# dispatched separately so side detection can pick the right cryptic
# direction.
_PLAUSIBILITY_TABLES = (
    (SpliceDonor, _PLAUSIBILITY_SPLICE_DONOR),
    (SpliceAcceptor, _PLAUSIBILITY_SPLICE_ACCEPTOR),
    (ExonicSpliceSite, _PLAUSIBILITY_EXONIC_SPLICE_SITE),
)


def _intronic_splice_side_is_acceptor(splice_effect):
    """True if an IntronicSpliceSite effect is on the acceptor side of
    its nearest exon.

    The classifier emits IntronicSpliceSite for positions +3â€“6 (donor
    side, after exon in transcript order) and -3 (acceptor side,
    before exon in transcript order). The side determines whether a
    cryptic donor or cryptic acceptor is the relevant alternative.

    Caller contract: ``splice_effect`` must be an ``IntronicSpliceSite``
    (guaranteed by :func:`_plausibility_table_for`), so ``variant`` and
    ``nearest_exon`` are always present.
    """
    pass


def _plausibility_table_for(splice_effect):
    """Return the plausibility table that applies to this splice
    effect, or None for effects we don't wrap.

    Uses :func:`isinstance` rather than exact-class dispatch so
    subclasses are handled correctly.
    """
    pass


# ---------------------------------------------------------------------
# Outcome construction
# ---------------------------------------------------------------------


def _build_normal_splicing_candidate(splice_effect, plausibility):
    """Normal splicing: the underlying coding effect.

    For ExonicSpliceSite this is the .alternate_effect. For other
    splice classes there is no underlying coding effect (the variant
    is intronic) â€” return a candidate with no protein but the same
    plausibility for completeness.
    """
    pass


def _build_exon_skipping_candidate(splice_effect, plausibility):
    """Exon skipping: the affected exon is excluded from the transcript.

    Builds a :class:`MutantTranscript` by deleting the exon's cDNA
    range from the transcript sequence, translates, and classifies
    the effect via :func:`classify_from_protein_diff`. This replaces
    the three ad-hoc helpers from the original prototype (#305):
    boundary-codon reconstruction, start-loss detection, and
    in-frame vs. out-of-frame distinction all fall out of the diff
    naturally.
    """
    pass


def _adjacent_intron_coords(transcript, exon, side):
    """Return ``(intron_start, intron_end)`` (1-based inclusive) of the
    intron on ``side`` of ``exon`` within ``transcript``, or ``None``
    if the exon has no intron on that side (e.g. first or last exon).

    ``side`` is ``"donor"`` (transcript-3' of exon â†’ intron after it
    in transcript order) or ``"acceptor"`` (transcript-5' of exon).
    Handles forward + reverse strand transcripts.
    """
    pass


def _build_intron_retention_mutant_transcript(
        variant, transcript, exon, side, genomic_sequence):
    """Construct a :class:`MutantTranscript` for an intron-retention
    outcome using caller-supplied genomic sequence (#296).

    Returns ``None`` if the intron can't be resolved (no adjacent
    exon, provider raised, or transcript is incomplete).
    """
    pass


def _splice_side_for_effect(splice_effect):
    """Return ``"donor"`` / ``"acceptor"`` for the disrupted side, or
    ``None`` if the splice class doesn't distinguish (falls through
    to a single-side default in the caller)."""
    pass


def _build_intron_retention_candidate(
        splice_effect, plausibility, genomic_sequence=None):
    """Intron retention: the spliceosome fails and the intron is
    transcribed through to the mature mRNA.

    When ``genomic_sequence`` is provided (callable
    ``(contig, start, end) -> str`` returning 1-based-inclusive
    forward-strand genomic bases), varcode materializes the real
    retained-intron :class:`MutantTranscript` and classifies the
    resulting effect via :func:`classify_from_protein_diff` (#296).

    Without a provider we fall back to the pre-#296 stub: the
    candidate carries ``coding_effect=None`` and the predicted class
    label ``"PrematureStop"``.
    """
    pass


_CRYPTIC_SCAN_FLANK = 50
"""Default number of bases to scan on each side of the canonical
splice boundary when looking for cryptic donor/acceptor sites.
Cryptic activations within ~50 bp are the usual clinical observations;
consumers wanting a wider scan pass ``cryptic_scan_flank`` through
:func:`enumerate_splice_outcomes`."""


def _best_cryptic_site(sequence, canonical_offset, kind):
    """Scan ``sequence`` for the highest-scoring cryptic splice site
    of ``kind`` (``"donor"`` or ``"acceptor"``), ignoring the
    canonical position itself (#296).

    ``sequence`` is in transcript order (5'â†’3'); the canonical
    boundary sits AFTER position ``canonical_offset`` for donor (the
    exon/intron junction) and BEFORE for acceptor. Returns
    ``(offset, score)`` â€” ``offset`` is the cryptic equivalent of the
    canonical boundary in ``sequence`` coordinates â€” or ``None`` when
    no above-threshold site is found.
    """
    pass


def _build_cryptic_site_mutant_transcript(
        variant, transcript, exon, side, genomic_sequence,
        scan_flank=_CRYPTIC_SCAN_FLANK):
    """Construct a :class:`MutantTranscript` where the canonical
    splice boundary on ``side`` (``"donor"`` or ``"acceptor"``) is
    replaced by the best-scoring cryptic site within ``scan_flank``
    bp on either side (#296).

    Returns ``(mt, score, cryptic_genomic_pos)`` or ``None`` when no
    cryptic site is found or the transcript is incomplete.
    """
    pass


def _build_cryptic_splice_candidate(
        splice_effect, plausibility, outcome, genomic_sequence=None,
        scan_flank=_CRYPTIC_SCAN_FLANK):
    """Cryptic donor/acceptor candidate. When ``genomic_sequence`` is
    provided (#296), scan the canonical splice boundary's flanking
    region on BOTH exon and intron sides for the best-scoring weak
    motif and materialize a real :class:`MutantTranscript` that uses
    the cryptic site in place of the disrupted canonical one.

    Without a provider, falls back to the pre-#296 stub.
    """
    pass


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------


def _build_exon_skip_mutant_transcript(variant, transcript, exon):
    """Build a :class:`MutantTranscript` representing an exon skip.

    Deletes the exon's cDNA range from the transcript sequence and
    translates the result. Adjusts the CDS start offset when the
    skipped exon precedes the coding region (5'UTR exon). When the
    skipped exon contains the start codon, returns a MutantTranscript
    with an empty protein so the classifier emits StartLoss.
    """
    pass


def _affected_exon(splice_effect):
    """Best-effort extraction of the affected exon from a splice effect.

    ExonicSpliceSite carries it directly. SpliceDonor/SpliceAcceptor
    carry the nearest exon. IntronicSpliceSite likewise.
    """
    pass


def _protein_str(effect):
    """Return ``effect.mutant_protein_sequence`` as a str, or ``""``
    if the effect carries no protein (placeholder stubs, start-loss,
    etc.). Centralizes the None/empty/str coercion that
    :attr:`SpliceOutcomeSet.candidate_proteins` used to inline.
    """
    pass


def _exon_start_offset_in_transcript(transcript, exon):
    """Offset (in transcript coordinates) of the first base of the
    given exon.
    """
    pass


# ---------------------------------------------------------------------
# Public entry point: enumerate outcomes for a splice effect
# ---------------------------------------------------------------------


def enumerate_splice_outcomes(splice_effect, genomic_sequence=None):
    """Wrap a splice-disrupting Effect in a SpliceOutcomeSet.

    Recognized splice effect classes are SpliceDonor, SpliceAcceptor,
    ExonicSpliceSite, and IntronicSpliceSite. Unrecognized classes
    pass through unchanged.

    Parameters
    ----------
    splice_effect : MutationEffect
        Output of varcode's existing splice classification.

    genomic_sequence : Callable[[str, int, int], str], optional
        Caller-supplied provider for genomic sequence, returning
        forward-strand bases for ``(contig, start_1based_inclusive,
        end_1based_inclusive)`` (#296). When present:

        * ``INTRON_RETENTION`` materializes a real
          :class:`MutantTranscript` with the intron inserted and the
          protein truncated at the first in-intron stop.
        * ``CRYPTIC_DONOR`` / ``CRYPTIC_ACCEPTOR`` scan a Â±50 bp
          window around the canonical splice boundary (both exon
          and intron sides) for the highest-scoring cryptic motif
          using the same consensus tables as
          :mod:`varcode.cryptic_exons`. The chosen cryptic site
          replaces the canonical boundary and the resulting
          truncation / extension is reflected in the
          :class:`MutantTranscript`.

        Providers that raise (missing FASTA, unknown contig, etc.)
        fall back to the stub behavior transparently.

    Returns
    -------
    SpliceOutcomeSet or the original effect
        SpliceOutcomeSet wrapping the candidate outcomes when the
        input is a splice-disrupting effect; otherwise the input
        unchanged.
    """
    pass


def wrap_splice_effects_in_collection(effect_collection):
    """Apply :func:`enumerate_splice_outcomes` to every splice-related
    Effect in an EffectCollection. Non-splice effects pass through.
    """
    pass


# Priority integration happens via the `priority_class` attribute on
# SpliceOutcomeSet â€” see `effect_priority` in effects.effect_ordering.

# Serialization is inherited from Serializable / DataclassSerializable
# (see #343). serializable.helpers.to_serializable_repr stamps each
# nested object's {__module__, __name__} and from_serializable_dict
# resolves them via _lookup_value, so SpliceCandidate.coding_effect
# (polymorphic MutationEffect) and SpliceOutcomeSet.disrupted_signal_class
# (a class object) both round-trip without the hand-rolled registries
# this module used to carry.
