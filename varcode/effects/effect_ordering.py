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

from .effect_classes import (
    AlternateStartCodon,
    ComplexSubstitution,
    CrypticExonCandidate,
    Deletion,
    ExonLoss,
    ExonicSpliceSite,
    Failure,
    FivePrimeUTR,
    FrameShift,
    FrameShiftTruncation,
    GeneFusion,
    HaplotypeEffect,
    IncompleteTranscript,
    Insertion,
    Intergenic,
    Intragenic,
    Intronic,
    IntronicSpliceSite,
    Inversion,
    LargeDeletion,
    LargeDuplication,
    NoncodingTranscript,
    PrematureStop,
    PredictedCrypticSpliceSite,
    PredictedIntronRetention,
    Silent,
    SpliceAcceptor,
    SpliceDonor,
    StartLoss,
    StopLoss,
    Substitution,
    ThreePrimeUTR,
    TranslocationToIntergenic,
)
from ..common import apply_groupby

transcript_effect_priority_list = [
    Failure,
    IncompleteTranscript,
    Intergenic,
    Intragenic,
    NoncodingTranscript,
    Intronic,
    # speculative intron-retention / cryptic-splice / cryptic-exon
    # candidates â€” surface above plain Intronic but below any
    # characterized coding effect, since they're placeholder outcomes
    # that downstream scoring (SpliceAI, RNA evidence) refines (#340).
    CrypticExonCandidate,
    PredictedIntronRetention,
    PredictedCrypticSpliceSite,
    ThreePrimeUTR,
    # mutations to the upstream 5' UTR may change the ORF (reading frame),
    # so give 5' UTR mutations higher prioriry
    FivePrimeUTR,
    Silent,
    # intronic variants near the splice boundaries but which aren't
    # the two nucleotides closest to the exon
    IntronicSpliceSite,
    # exonic variants near a splice boundary
    ExonicSpliceSite,
    # mutation in the two nucleotides immediately following an exon/intron
    # boundary
    SpliceDonor,
    # mutation in the two nucleotides immediately preceding an intron/exon
    # boundary
    SpliceAcceptor,
    Substitution,
    Insertion,
    Deletion,
    ComplexSubstitution,
    # BND whose mate lands in intergenic space â€” disruptive but
    # without a characterized fusion partner; sort above
    # ComplexSubstitution and below stop-codon / frame-shifting
    # coding effects (#340).
    TranslocationToIntergenic,
    # mutation which changes the start codon from e.g. ATG > TTG that can
    # be interpreted as silent but also has some chance of causing an
    # alternative ORF
    AlternateStartCodon,
    # modification or deletion of stop codon
    StopLoss,
    # creation of a new stop codon within the coding sequence
    PrematureStop,
    # frame-shift which creates immediate stop codon, same as PrematureStop
    FrameShiftTruncation,
    # modification or deletion of a start codon
    StartLoss,
    # out-of-frame insertion or deletion
    FrameShift,
    # large tandem duplication of one or more exons â€” similar
    # disruption profile as FrameShift at protein level (#340).
    LargeDuplication,
    # inversion of one or more exons â€” strand flip always disrupts
    # the affected reading frame (#340).
    Inversion,
    # single-exon ExonLoss (from point variants or SV-like edits
    # within a single transcript); below LargeDeletion because the
    # multi-exon SV has broader impact.
    ExonLoss,
    # large structural deletion covering one or more whole exons â€”
    # ranks above point-level ExonLoss because it typically removes
    # more of the coding sequence.
    LargeDeletion,
    # novel fused protein â€” highest transcript-level impact, since
    # the product is a new chimera with no reference analog (#340).
    GeneFusion,
    # joint cis-variant effect on a single transcript (#269).
    # Sits at the top because the haplotype IS the biological
    # product; per-variant effects that motivated it coexist on the
    # collection and take their own priorities individually.
    HaplotypeEffect,
]

transcript_effect_priority_dict = {
    transcript_effect_class: priority
    for (priority, transcript_effect_class)
    in enumerate(transcript_effect_priority_list)
}


def effect_priority(effect):
    """
    Returns the integer priority for a given transcript effect.

    Effects may opt out of class-based priority lookup by exposing a
    ``priority_class`` attribute â€” used by wrapper classes like
    :class:`varcode.splice_outcomes.SpliceOutcomeSet` to delegate to
    the wrapped effect's class.
    """
    pass


def apply_to_field_if_exists(effect, field_name, fn, default):
    """
    Apply function to specified field of effect if it is not None,
    otherwise return default.
    """
    pass


def apply_to_transcript_if_exists(effect, fn, default):
    """
    Apply function to transcript associated with effect,
    if it exists, otherwise return default.
    """
    pass


def apply_to_gene_if_exists(effect, fn, default):
    pass


def number_exons_in_associated_transcript(effect):
    """
    Number of exons on transcript associated with effect,
    if there is one (otherwise return 0).
    """
    pass


def cds_length_of_associated_transcript(effect):
    """
    Length of coding sequence of transcript associated with effect,
    if there is one (otherwise return 0).
    """
    pass


def length_of_associated_transcript(effect):
    """
    Length of spliced mRNA sequence of transcript associated with effect,
    if there is one (otherwise return 0).
    """
    pass


def name_of_associated_transcript(effect):
    """
    Name of transcript associated with effect,
    if there is one (otherwise return "").
    """
    pass


def gene_id_of_associated_transcript(effect):
    """
    Ensembl gene ID of transcript associated with effect, returns
    None if effect does not have transcript.
    """
    pass


def effect_has_complete_transcript(effect):
    """
    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns True if effect has transcript and that transcript has complete CDS
    """
    pass


def effect_associated_with_protein_coding_gene(effect):
    """
    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns True if effect is associated with a gene and that gene
    has a protein_coding biotype.
    """
    pass


def effect_associated_with_protein_coding_transcript(effect):
    """
    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns True if effect is associated with a transcript and that transcript
    has a protein_coding biotype.
    """
    pass


def transcript_name_ends_with_01(effect):
    """
    Often the canonical transcript seems to be named something like
    "TP53-001" or "TP53-201", so as a last-ditch tie breaker we're
    using whether the name ends in "01".

    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns bool
    """
    pass


def parse_transcript_number(effect):
    """
    Try to parse the number at the end of a transcript name associated with
    an effect.

    e.g. TP53-001 returns the integer 1.

    Parameters
    ----------
    effect : subclass of MutationEffect

    Returns int
    """
    pass


def multi_gene_effect_sort_key(effect):
    """
    This function acts as a sort key for choosing the highest priority
    effect across multiple genes (so does not assume that effects might
    involve the same start/stop codons).

    Returns tuple with the following elements:
        1) Integer priority of the effect type.
        2) Does the associated gene have a "protein_coding" biotype?
            False if no gene is associated with effect.
        3) Does the associated transcript have a "protein_coding" biotype?
            False if no transcript is associated with effect.
        4) Is the associated transcript complete?
            False if no transcript is associated with effect.
        5) CDS length
             This value will be 0 if the effect has no associated transcript
             or if the transcript is noncoding or incomplete
        6) Total length of the transcript
             This value will be 0 intra/intergenic variants effects without
             an associated transcript.
        7) Number of exons
             This value will be 0 intra/intergenic variants effects without
             an associated transcript.
        8) If everything is the same up this point then let's use the very
           sloppy heuristic of preferring transcripts like "TP53-201" over
           "TP53-206", so anything ending with "01" is considered better.
        9) Lastly, if we end up with two transcripts like "TP53-202" and
           "TP53-203", prefer the one with the lowest number in the name.
    """
    pass


def select_between_exonic_splice_site_and_alternate_effect(effect):
    """
    If the given effect is an ExonicSpliceSite then it might contain
    an alternate effect of higher priority. In that case, return the
    alternate effect. Otherwise, this acts as an identity function.

    An exact-class check (not ``isinstance``) is used because the
    function is only meant to unwrap bare ``ExonicSpliceSite``
    instances. This has a useful side effect under
    ``splice_outcomes=True``: the wrapping ``SpliceOutcomeSet`` passes
    through unchanged (so every plausible outcome stays visible) and
    sorts by its ``priority_class``.
    """
    pass


def keep_max_priority_effects(effects):
    """
    Given a list of effects, only keep the ones with the maximum priority
    effect type.

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    pass


def keep_effects_on_protein_coding_transcripts(effects):
    """
    Given a list of effects, only keep the ones associated with genes
    of a protein coding biotype.

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    pass


def keep_effects_on_protein_coding_genes(effects):
    """
    Given a list of effects, only keep the ones associated with genes
    of a protein coding biotype.

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    pass


def keep_effects_on_complete_transcripts(effects):
    """
    Given a list of effects, only keep the ones associated with complete
    transcripts (which have annotated start and stop codons).

    Parameters
    ----------
    effects : list of MutationEffect subclasses

    Returns list of same length or shorter
    """
    pass


def filter_pipeline(effects, filters):
    """
    Apply each filter to the effect list sequentially. If any filter
    returns zero values then ignore it. As soon as only one effect is left,
    return it.

    Parameters
    ----------
    effects : list of MutationEffect subclass instances

    filters : list of functions
        Each function takes a list of effects and returns a list of effects

    Returns list of effects
    """
    pass


def tie_breaking_sort_key_for_single_gene_effects(effect):
    """
    This function assumes that effects have already been filtered
    by effect priority and we now have a collision where multiple effects
    arising from different transcripts. Use this sort key to pick transcripts
    for the following features:

        1) Highest number of exons
        2) Transcript name ending with "01"
        3) Lowest number in transcript name (e.g. TP53-002 over TP53-003)

    Returns tuple.
    """
    pass


def top_priority_effect_for_single_gene(effects):
    """
    For effects which are from the same gene, check to see if there
    is a canonical transcript with both the maximum length CDS
    and maximum length full transcript sequence.

    If not, then use number of exons and transcript name as tie-breaking
    features.

    Parameters
    ----------
    effects : list of MutationEffect subclass instances

    Returns single effect object
    """
    pass


def top_priority_effect(effects):
    """
    Given a collection of variant transcript effects,
    return the top priority object. ExonicSpliceSite variants require special
    treatment since they actually represent two effects -- the splicing modification
    and whatever else would happen to the exonic sequence if nothing else gets
    changed. In cases where multiple transcripts give rise to multiple
    effects, use a variety of filtering and sorting heuristics to pick
    the canonical transcript.
    """
    pass

