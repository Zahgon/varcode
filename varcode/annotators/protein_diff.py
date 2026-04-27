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

"""ProteinDiffEffectAnnotator â€” classify effects from protein diff
instead of offset arithmetic (openvax/varcode#271 stage 3d, #309).

See :doc:`/effect_annotation` for the user-facing guide covering
how fast, protein-diff, splice outcomes, and the SV roadmap
fit together. This module docstring captures implementation
detail relevant to reviewers of the classifier itself.

Algorithm
---------

1. **Gate**: non-coding / incomplete transcripts short-circuit to
   the standard wrappers.

2. **Splice check**: run fast first. If fast classifies the
   variant as a splice effect (SpliceDonor, SpliceAcceptor,
   IntronicSpliceSite), return that directly â€” protein-diff
   doesn't own splice classification. For ExonicSpliceSite, run
   dual-dispatch: fast provides the splice class, protein-diff
   provides the ``alternate_effect`` via protein diff.

3. **Slow path**: build a :class:`MutantTranscript` via
   :func:`apply_variant_to_transcript`, compare the translated
   mutant protein to the reference, and classify via
   :func:`classify_from_protein_diff` (shared with the
   splice-outcome builder, #305).

4. **AlternateStartCodon**: non-diff special case (resolved in
   #304). When proteins match but the first codon changed to a
   non-ATG alternate start, emit :class:`AlternateStartCodon`
   instead of :class:`Silent`.
"""

from ..effects.classify import classify_from_protein_diff
from ..effects.codon_tables import codon_table_for_transcript
from ..effects.effect_classes import (
    AlternateStartCodon,
    ExonicSpliceSite,
    FivePrimeUTR,
    IncompleteTranscript,
    Intronic,
    IntronicSpliceSite,
    NoncodingTranscript,
    SpliceAcceptor,
    SpliceDonor,
    ThreePrimeUTR,
)
from ..mutant_transcript import apply_variant_to_transcript
from ..version import __version__ as _varcode_version
from .fast import FastEffectAnnotator


class ProteinDiffEffectAnnotator:
    """Classify effects by diffing translated mutant protein against
    the reference protein.

    Produces byte-for-byte identical output to
    :class:`FastEffectAnnotator` on the common case (trivial
    SNVs and simple indels) because both flow through the same
    :func:`classify_from_protein_diff` classifier. Diverges where
    protein-diff's approach is provably more accurate (boundary
    codons, frameshift realignment). Any divergence must appear in
    the parity harness ``EXPECTED_DIFFS`` with an issue link.
    """

    name = "protein_diff"
    version = _varcode_version
    supports = frozenset({"snv", "indel", "mnv"})

    def __repr__(self):
        return "ProteinDiffEffectAnnotator(name=%r, version=%r)" % (
            self.name, self.version)

    def annotate_on_transcript(self, variant, transcript):
        """Classify the effect of ``variant`` on ``transcript``.

        Runs fast first to detect splice-adjacent variants (which
        stay fast-classified); for everything else, builds a
        :class:`MutantTranscript` and diffs the translated protein.
        """
        pass
