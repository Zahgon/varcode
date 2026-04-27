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

"""Shared fast path for trivial single-codon SNVs (openvax/varcode#271,
stage 3c).

Both the fast and forthcoming protein-diff annotators dispatch
coding-SNV variants through the same short-circuit so they agree on
the common case. The full :func:`predict_in_frame_coding_effect` logic
only runs for variants that actually need it â€” indels, MNVs,
start-/stop-adjacent substitutions, and anything that might fall out
of the straightforward Silent / Substitution / PrematureStop
classification.

Extracting this helper doesn't change behaviour on its own: fast
still produces the same Effect classes and same ``short_description``
byte-for-byte. The value comes in stage 3d when the protein-diff
annotator shares this code path, removing it as a source of A/B
divergence between the two annotators.
"""

from .codon_tables import codon_table_for_transcript
from .effect_classes import PrematureStop, Silent, Substitution


def try_fast_path_snv(
        variant,
        transcript,
        trimmed_cdna_ref,
        trimmed_cdna_alt,
        sequence_from_start_codon,
        cds_offset):
    """Classify a single-codon SNV without materializing a mutant
    transcript or running the full in-frame pipeline.

    Returns an :class:`Effect` when the variant qualifies:

    * one base of cDNA reference replaced by one base of alt
      (rules out indels and MNVs),
    * the affected codon sits strictly inside the CDS â€” not the
      start codon (which can produce StartLoss or
      AlternateStartCodon) and not the stop codon (which can
      produce StopLoss with 3' UTR readthrough).

    Returns ``None`` for anything else; callers fall through to
    :func:`predict_in_frame_coding_effect`.
    """
    pass
