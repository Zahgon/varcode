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

from ..errors import ReferenceMismatchError
from .effect_prediction_coding_frameshift import predict_frameshift_coding_effect
from .effect_prediction_coding_in_frame import predict_in_frame_coding_effect


def predict_variant_coding_effect_on_transcript(
        variant,
        transcript,
        trimmed_cdna_ref,
        trimmed_cdna_alt,
        transcript_offset):
    """
    Given a minimal cDNA ref/alt nucleotide string pair and an offset into a
    given transcript, determine the coding effect of this nucleotide substitution
    onto the translated protein.

    Parameters
    ----------
    variant : Variant

    transcript : Transcript

    trimmed_cdna_ref : str
        Reference nucleotides we expect to find in the transcript's CDS

    trimmed_cdna_alt : str
        Alternate nucleotides we're replacing the reference with

    transcript_offset : int
        Offset into the full transcript sequence of the ref->alt substitution
    """
    pass
