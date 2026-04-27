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

import logging

from ..nucleotides import reverse_complement
from pyensembl import Transcript

from ..common import groupby_field
from ..errors import ReferenceMismatchError

from .transcript_helpers import interval_offset_on_transcript
from .effect_helpers import changes_exonic_splice_site
from .effect_collection import EffectCollection
from .effect_prediction_coding import predict_variant_coding_effect_on_transcript
from .effect_classes import (
    Failure,
    Intergenic,
    Intragenic,
    NoncodingTranscript,
    IncompleteTranscript,
    FivePrimeUTR,
    ThreePrimeUTR,
    Intronic,
    IntronicSpliceSite,
    SpliceAcceptor,
    SpliceDonor,
    StartLoss,
    ExonLoss,
    ExonicSpliceSite,
)


logger = logging.getLogger(__name__)


def predict_variant_effects(
        variant,
        raise_on_error=False,
        splice_outcomes=False,
        annotator=None):
    """Determine the effects of a variant on any transcripts it overlaps.
    Returns an EffectCollection object.

    Parameters
    ----------
    variant : Variant

    raise_on_error : bool
        Raise an exception if we encounter an error while trying to
        determine the effect of this variant on a transcript, or simply
        log the error and continue.

    splice_outcomes : bool
        When True, splice-disrupting effects (SpliceDonor,
        SpliceAcceptor, ExonicSpliceSite, IntronicSpliceSite) are
        wrapped in a :class:`SpliceOutcomeSet` carrying multiple
        plausible outcomes (normal splicing, exon skipping, intron
        retention, cryptic splice). Default False for back-compat.
        See ``varcode.splice_outcomes`` for details.

    annotator : str, EffectAnnotator, or None
        Which registered :class:`EffectAnnotator` to use per-transcript.
        ``None`` (default) picks up whatever is currently set via
        :func:`set_default_annotator` / :func:`use_annotator` â€” today
        that's ``"fast"``. A string is looked up in the registry;
        an instance is used directly. See openvax/varcode#271.
    """
    pass


def predict_variant_effect_on_transcript_or_failure(variant, transcript):
    """
    Try predicting the effect of a variant on a particular transcript but
    suppress raised exceptions by converting them into `Failure` effect
    values.
    """
    pass


def predict_variant_effect_on_transcript(variant, transcript):
        """Return the transcript effect (such as FrameShift) that results from
        applying this genomic variant to a particular transcript.

        Parameters
        ----------
        transcript :  Transcript
            Transcript we're going to apply mutation to.
        """
        pass


def _canonical_splice_base(strand, before_exon, distance_to_exon):
    """Return the expected reference base (on the + strand) at a canonical
    splice site position, or None if no canonical expectation.

    Canonical splice signals in the pre-mRNA:
        5' donor:   ...exon | GU...   (GT on DNA)
        3' acceptor: ...AG | exon...

    On the + strand these appear as GT/AG directly. On the - strand, the
    complement is used (GT â†’ AC, AG â†’ CT) and the positions are mirrored
    relative to the exon boundary.

    Parameters
    ----------
    strand : str
        '+' or '-'
    before_exon : bool
        True if the variant is upstream of the exon in transcript order
        (acceptor side), False if downstream (donor side).
    distance_to_exon : int
        1 or 2 (positions within the canonical splice dinucleotide).
    """
    pass


def choose_intronic_effect_class(
        variant,
        nearest_exon,
        distance_to_exon):
    """
    Infer effect of variant which does not overlap any exon of
    the given transcript.
    """
    pass


def exonic_transcript_effect(variant, exon, exon_number, transcript):
    """Effect of this variant on a Transcript, assuming we already know
    that this variant overlaps some exon of the transcript.

    Parameters
    ----------
    variant : Variant

    exon : pyensembl.Exon
        Exon which this variant overlaps

    exon_number : int
        Index (starting from 1) of the given exon in the transcript's
        sequence of exons.

    transcript : pyensembl.Transcript
    """
    pass
