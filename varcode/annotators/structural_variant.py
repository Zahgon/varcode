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

"""``StructuralVariantAnnotator`` â€” minimal, pluggable SV effect
classifier (PR 10; #252 / #259 / #305).

Input: a :class:`~varcode.StructuralVariant` and a
``pyensembl.Transcript``.

Output: one of the SV effect classes from
:mod:`varcode.effects.effect_classes` (``LargeDeletion``,
``LargeDuplication``, ``Inversion``, ``GeneFusion``,
``TranslocationToIntergenic``), each of which is a
:class:`~varcode.effects.MultiOutcomeEffect` exposing
:attr:`outcomes` â€” a tuple of :class:`~varcode.outcomes.Outcome`
entries each carrying an effect + probability + source + evidence.

Scope
-----

This annotator is deliberately shallow:

* It identifies which transcript(s) an SV overlaps and classifies
  the top-level consequence (deletion of exons, fusion candidate,
  intergenic translocation, etc.).
* It does *not* compute the exact fused protein sequence, predict
  whether a cryptic exon will be retained, or rank outcomes by
  likelihood. Those require external tools (SpliceAI, RNA evidence
  via Isovar, or long-read assembly) that attach additional
  :class:`Outcome` entries with their own ``source`` and ``evidence``.

The point of shipping this annotator now, even with thin logic, is
to make the *shape* of SV output available to the rest of the
ecosystem: the ``MultiOutcomeEffect`` + ``Outcome`` contract is
what lets RNA and assembly tools integrate cleanly.

Integration hooks
-----------------

* **SV with ``alt_assembly`` populated** (long-read resolution):
  the annotator wraps the resolved allele as a single
  :class:`~varcode.ReferenceSegment` on the returned
  :class:`MutantTranscript`, so consumers that compute fused-protein
  sequences have a concrete assembled cDNA to read.
* **External splice predictor**: call the annotator, then wrap each
  returned effect in a new :class:`MultiOutcomeEffect` whose
  ``outcomes`` tuple includes a fresh ``Outcome(effect=cryptic,
  source="spliceai", probability=...)`` entry.
* **Short-read RNA evidence**: same pattern. Attach an
  ``Outcome(effect=existing, source="isovar", evidence={
  "junction_reads": N})`` entry alongside the varcode-nominated
  outcome.
"""

from ..effects.effect_classes import (
    GeneFusion,
    Intergenic,
    Intronic,
    Inversion,
    LargeDeletion,
    LargeDuplication,
    NoncodingTranscript,
    TranslocationToIntergenic,
)
from ..mutant_transcript import MutantTranscript, ReferenceSegment
from ..version import __version__ as _varcode_version


# --------------------------------------------------------------------
# MutantTranscript builders (#335).
#
# Map each SV classification to a :class:`MutantTranscript` populated
# with :class:`ReferenceSegment` entries that describe the
# rearranged allele. ``cdna_sequence`` is filled in where it's
# derivable from pyensembl-cached transcript cDNA alone (DEL, and
# DUP / INV where only whole exons are rearranged); otherwise left
# None and resolved by downstream helpers (#336, #338).
# --------------------------------------------------------------------


def _exon_cdna_ranges(transcript):
    """Yield ``(exon, cdna_start, cdna_end)`` for each exon of
    ``transcript`` in transcript order. ``cdna_start`` / ``cdna_end``
    are offsets into ``transcript.sequence``.
    """
    pass


def _merge_adjacent_ranges(ranges):
    """Merge ``[(s, e), ...]`` pairs that abut (``e_i == s_{i+1}``)
    so the resulting segment list doesn't contain redundant splits.
    Assumes the input is already sorted by start.
    """
    pass


def _cdna_ranges_kept_after_deletion(variant, transcript):
    """Compute the cDNA ranges of ``transcript`` that survive after
    the genomic deletion described by ``variant``.

    Returns a merged list of ``(cdna_start, cdna_end)`` tuples in
    transcript order. Handles both forward and reverse strand
    transcripts and the case where the deletion cuts through the
    middle of an exon.
    """
    pass


def _cdna_ranges_within_sv(variant, transcript):
    """cDNA ranges that fall INSIDE the SV span (used for DUP to
    derive the duplicated body and for INV to derive the flipped
    middle)."""
    pass


def _breakpoint_splice_window(transcript, breakpoint_pos):
    """Return ``(splice_cls, nearest_exon, distance)`` if
    ``breakpoint_pos`` falls within a canonical splice window on
    ``transcript``; otherwise ``None`` (#341).

    Splice windows (intronic, matching the point-variant classifier):

    * â‰¤ 2 bp from exon boundary on the donor side (transcript-3' of
      exon) â†’ :class:`SpliceDonor`
    * â‰¤ 2 bp from exon boundary on the acceptor side
      (transcript-5' of exon) â†’ :class:`SpliceAcceptor`
    * 3-6 bp on the donor side â†’ :class:`IntronicSpliceSite`
    * 3 bp on the acceptor side â†’ :class:`IntronicSpliceSite`

    Returns distances in genomic-coord bases so downstream code can
    construct the synthesized effect with matching ``distance_to_exon``.
    Exonic-splice-site synthesis is deliberately out of scope here â€”
    SV breakpoints rarely land strictly inside exons, and the
    exonic-splice case has extra alternate-effect machinery that
    doesn't apply to an SV's already-disruptive primary outcome.
    """
    pass


_REVERSE_COMPLEMENT_BND_ORIENTATIONS = frozenset({"[]", "]["})


def _warn_on_reverse_complement_orientation(variant):
    """Emit a single warning when the breakend's ``mate_orientation``
    indicates a reverse-complement join (``[]`` or ``][``) that
    ``_build_fusion_mutant_transcript`` doesn't yet handle correctly
    (#336). Canonical ``]]`` / ``[[`` pairings, or a missing
    orientation, pass silently.
    """
    pass


class _AssembledAllele:
    """Minimal :class:`ReferenceSegment.source` adapter for a
    caller-supplied assembled allele (long-read resolution, targeted
    local assembly, etc.). Exposes ``sequence`` so downstream segment
    consumers can slice into it the same way they slice a pyensembl
    ``Transcript``'s cDNA.
    """

    __slots__ = ("sequence",)

    def __init__(self, sequence):
        self.sequence = sequence

    def __repr__(self):
        length = len(self.sequence) if self.sequence else 0
        return "_AssembledAllele(len=%d)" % length


def _build_alt_assembly_mutant_transcript(variant, transcript):
    """If ``variant.alt_assembly`` is populated, build a
    single-:class:`ReferenceSegment` :class:`MutantTranscript` wrapping
    the assembled allele (#338). Returns ``None`` otherwise.

    The assembly is preferred over breakpoint-reconstructed cDNA
    because it reflects the molecule actually observed rather than
    the inference from reference + breakpoints. Downstream consumers
    read ``mutant_transcript.cdna_sequence`` uniformly.
    """
    pass


def _build_deletion_mutant_transcript(variant, transcript):
    """Build a :class:`MutantTranscript` for a ``<DEL>`` SV.

    The cDNA of the surviving transcript is the concatenation of
    cDNA ranges outside the deleted span. cDNA is derivable entirely
    from pyensembl-cached transcript sequence â€” no genomic FASTA
    needed. ``mutant_protein_sequence`` is left to downstream
    consumers (translation requires knowing whether the CDS start
    survives, frame preservation across the junction, etc.).
    """
    pass


def _build_duplication_mutant_transcript(variant, transcript):
    """Build a :class:`MutantTranscript` for a ``<DUP>`` SV.

    Tandem-duplication interpretation: the duplicated body is
    inserted once between the surviving pre- and post-duplication
    transcript segments, yielding a transcript cDNA that carries an
    additional copy of the exonic ranges inside the SV span.
    """
    pass


def _build_inversion_mutant_transcript(variant, transcript):
    """Build a :class:`MutantTranscript` for an ``<INV>`` SV.

    The inverted exonic body is represented as one or more
    ``strand='-'`` :class:`ReferenceSegment` entries; consumers that
    want the assembled cDNA apply reverse-complement per segment.
    ``cdna_sequence`` is intentionally left None here â€” correctly
    assembling an inversion across exon boundaries requires
    care and is deferred to a follow-up (the shape lands here so
    downstream tools can see the inverted segment layout).
    """
    pass


def _cdna_offset_at_5p_breakpoint(transcript, breakpoint_pos):
    """Return the cDNA offset in the 5' partner at which fusion
    splits the transcript (#336).

    All cDNA bases at offsets ``[0, returned_offset)`` are retained
    in the fused product. Handles forward and reverse strand
    transcripts; for an intronic breakpoint the walker snaps to the
    end of the last transcript-order exon upstream of the
    breakpoint (the biologically expected behavior â€” the
    spliceosome completes the preceding exon before the junction).

    Boundary convention: a breakpoint exactly AT the 5' terminal
    base of an exon (``breakpoint_pos == exon.start`` on forward
    strand, ``== exon.end`` on reverse strand) excludes that exon
    from the retained 5' portion, so the 5p / 3p retained offsets
    partition the transcript cDNA without overlap.
    """
    pass


def _cdna_offset_at_3p_breakpoint(transcript, breakpoint_pos):
    """Return the cDNA offset in the 3' partner at which the fusion
    picks up (#336).

    All cDNA bases at offsets ``[returned_offset, end)`` are
    retained. For an intronic breakpoint the walker snaps to the
    start of the first transcript-order exon downstream of the
    breakpoint.

    Boundary convention mirrors :func:`_cdna_offset_at_5p_breakpoint`:
    a breakpoint AT the 5' terminal base of an exon keeps that exon
    in the 3' retained portion (its cDNA starts at the returned
    offset).
    """
    pass


def _translate_fused_cdna(fused_cdna, five_prime_transcript, five_prime_len):
    """Translate ``fused_cdna`` from the 5' partner's CDS start when
    that start codon lies in the retained 5' portion (#336).

    Returns the translated protein (stopping at the first stop
    codon) or ``None`` when the CDS start is past the breakpoint or
    translation otherwise fails.
    """
    pass


def _build_fusion_mutant_transcript(variant, transcript, partner):
    """Build a :class:`MutantTranscript` for a BND classified as
    :class:`GeneFusion` (#336).

    The canonical case â€” intron:intron breakpoints joining a 5'
    partner's N-terminal exons to a 3' partner's C-terminal exons â€”
    yields a fused cDNA whose 5' portion is
    ``transcript.sequence[0:5p_cdna_offset]`` and whose 3' portion
    is ``partner.sequence[3p_cdna_offset:]``. When the 5' partner's
    start codon lies in the retained region, the fused protein is
    translated through the junction.

    BND ``mate_orientation`` semantics (which side of each
    breakpoint joins â€” ``]p]t`` vs ``t[p[`` etc.) are not yet
    consulted here; the builder assumes the canonical "5p
    N-terminus + 3p C-terminus" direction, which matches BRD4-NUTM1,
    BCR-ABL1, EWSR1-FLI1, and similar oncogenic fusions. Callers
    with reverse-complement breakend pairings can override by
    passing a pre-resolved ``alt_assembly`` on the variant.
    """
    pass


def _build_translocation_mutant_transcript(variant, transcript):
    """Build a :class:`MutantTranscript` for a BND classified as
    :class:`TranslocationToIntergenic`.

    One segment covering the (this-side) transcript up to the
    breakpoint. Intergenic space beyond the breakpoint isn't
    representable as a transcript source; #338 and #341 extend this
    with caller-supplied genomic intervals / long-read assemblies.
    """
    pass


class StructuralVariantAnnotator:
    """Classify :class:`~varcode.StructuralVariant` consequences on
    a single transcript.

    ``supports`` advertises the SV kinds the annotator handles. The
    :class:`~varcode.FastEffectAnnotator` and
    :class:`~varcode.annotators.protein_diff.ProteinDiffEffectAnnotator`
    advertise ``{"snv", "indel", "mnv"}``; this one advertises the
    SV-type tokens used on :attr:`StructuralVariant.sv_type`.
    """

    name = "structural_variant"
    version = _varcode_version
    supports = frozenset({"DEL", "DUP", "INV", "INS", "CNV", "BND"})

    def __repr__(self):
        return "StructuralVariantAnnotator(name=%r, version=%r)" % (
            self.name, self.version)

    # -- public API -------------------------------------------------------

    def annotate_on_transcript(self, variant, transcript):
        """Classify ``variant`` on ``transcript``. Returns a single
        effect (typically a ``MultiOutcomeEffect`` subclass); consume
        ``effect.outcomes`` for the full outcome set.
        """
        pass

    def _enumerate_and_attach_splice_outcomes(self, variant, transcript, effect):
        """If any breakpoint of ``variant`` lands in a canonical
        splice window on ``transcript``, synthesize the matching
        splice-disrupting effect, feed it to
        :func:`~varcode.splice_outcomes.enumerate_splice_outcomes`,
        and attach the returned outcomes (minus NORMAL_SPLICING,
        which the SV primary classification already covers) to
        ``effect`` (#341).

        No-op when ``effect`` isn't an
        :class:`StructuralVariantEffect` (Intronic/Intergenic
        fall-throughs) or when no breakpoint falls in a splice
        window.
        """
        pass

    def _enumerate_and_attach_cryptics(self, variant, effect):
        """Enumerate cryptic-exon candidates around the SV and hand
        them to ``effect._attach_cryptic_candidates`` (#337). The
        annotator is the only legitimate caller of that method â€”
        separating enumeration (here) from storage (on the effect)
        keeps the motif-scoring dependency out of ``effect_classes``.

        No-op when ``effect`` isn't an
        :class:`StructuralVariantEffect` (e.g. intronic
        fall-through) or when the enumerator returns nothing.
        """
        pass

    # -- classification helpers -----------------------------------------

    def _annotate_deletion(self, variant, transcript):
        """A deletion overlapping a transcript. If it covers one or
        more exons, report :class:`LargeDeletion`; if purely
        intronic, report :class:`Intronic`."""
        pass

    def _annotate_duplication(self, variant, transcript):
        pass

    def _annotate_inversion(self, variant, transcript):
        pass

    def _annotate_insertion(self, variant, transcript):
        # Large symbolic <INS>: treat like duplication-style disruption
        # for transcripts with overlapping exons.
        pass

    def _annotate_breakend(self, variant, transcript):
        """A breakend whose first breakpoint lies on ``transcript``.
        If the mate lands on another protein-coding transcript,
        report :class:`GeneFusion`; otherwise,
        :class:`TranslocationToIntergenic`.
        """
        pass

    # -- utilities ------------------------------------------------------

    def _overlapping_exons(self, variant, transcript):
        """Return the exons (in transcript order) that overlap the SV
        span on this transcript's contig. Contig mismatch => empty."""
        pass

    def _intronic_or_intergenic(self, variant, transcript):
        """Classify an SV that doesn't overlap any exon â€” either
        intronic (breakpoints inside the transcript envelope) or
        intergenic."""
        pass

    def _coding_transcript_at(self, variant, contig, position):
        """Find the first protein-coding transcript overlapping
        ``contig:position`` in the variant's genome. Returns
        ``None`` if no coding transcript lives there.
        """
        pass
