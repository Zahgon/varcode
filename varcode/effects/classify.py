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

"""Classify a MutationEffect from a reference/mutant protein pair.

Shared classifier used by both the splice-outcome builder
(:mod:`varcode.splice_outcomes`, #305) and the forthcoming
:class:`ProteinDiffEffectAnnotator` (#309 / stage 3d). Reduces
the protein pair via :func:`trim_shared_flanking_strings` and
dispatches to the standard Effect classes.

This module deliberately does NOT handle:

* Non-coding / incomplete transcripts â€” caller gates those before
  reaching the classifier.
* Splice-class effects (SpliceDonor, etc.) â€” those come from the
  position-based splice classifier, not from a protein diff.
* ``AlternateStartCodon`` â€” requires inspecting the mutant cDNA's
  first codon, not just the protein strings. The caller (the
  annotator) special-cases that before calling this function.
"""

from ..string_helpers import trim_shared_flanking_strings
from .effect_classes import (
    ComplexSubstitution,
    Deletion,
    FrameShift,
    FrameShiftTruncation,
    Insertion,
    PrematureStop,
    Silent,
    StartLoss,
    StopLoss,
    Substitution,
)


def classify_from_protein_diff(
        variant,
        transcript,
        ref_protein,
        mut_protein,
        length_delta=0,
        mutant_transcript=None):
    """Classify a :class:`MutationEffect` by diffing translated
    proteins.

    Parameters
    ----------
    variant : Variant
    transcript : pyensembl.Transcript
    ref_protein : str
        Reference protein sequence (from ``transcript.protein_sequence``).
    mut_protein : str
        Mutant protein sequence (translated from the mutated cDNA,
        stopping at the first stop codon).
    length_delta : int
        Net nucleotide-level length change of the cDNA edit
        (positive for net insertion, negative for net deletion, zero
        for substitution). Used to detect frameshifts: when
        ``length_delta % 3 != 0`` AND the protein diff shows a
        changed tail, the effect is a :class:`FrameShift`.
    mutant_transcript : MutantTranscript or None
        Optional edit-level context for the already-materialized
        mutant transcript. When present, the classifier can preserve
        insertion semantics for premature-stop calls that would
        otherwise look like a substitution-plus-truncation in a
        whole-protein diff.

    Returns
    -------
    MutationEffect subclass instance
    """
    pass
