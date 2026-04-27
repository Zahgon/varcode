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

"""Helpers for cDNA -> protein translation.

Codon tables live in :mod:`varcode.effects.codon_tables` as plain
Python dicts/frozensets â€” no BioPython dependency for codon lookup.
Mitochondrial transcripts are routed to NCBI translation table 2 via
:func:`codon_table_for_transcript`; everything else uses table 1.
"""

from .codon_tables import (
    STANDARD,
    codon_table_for_transcript,
    translate_sequence,
)

# Back-compat module-level constants â€” callers that imported these
# names directly still get the standard (nuclear) table. Code paths
# that need mitochondrial handling look up the per-transcript table
# through codon_table_for_transcript().
DNA_CODON_TABLE = STANDARD.forward_table
START_CODONS = STANDARD.start_codons
STOP_CODONS = STANDARD.stop_codons


def translate_codon(codon, aa_pos, codon_table=STANDARD):
    """Translate a single codon into a single amino acid or stop '*'.

    Parameters
    ----------
    codon : str
        Expected to be of length 3.
    aa_pos : int
        Codon/amino acid offset into the protein (starting from 0).
    codon_table : CodonTable
        Defaults to the standard nuclear table. Pass
        :data:`VERTEBRATE_MITOCHONDRIAL` for mt transcripts.
    """
    pass


def translate(
        nucleotide_sequence,
        first_codon_is_start=True,
        to_stop=True,
        truncate=False,
        codon_table=STANDARD):
    """Translate a cDNA coding sequence into an amino acid string.

    Parameters
    ----------
    nucleotide_sequence : str or convertible-to-str
        cDNA sequence.
    first_codon_is_start : bool
        Treat the first codon as a start codon (translates to 'M' even
        when the codon is a non-ATG alternate start like TTG/GTG).
    to_stop : bool
        Stop translation at the first stop codon.
    truncate : bool
        Truncate the sequence to a multiple of 3 before translating.
    codon_table : CodonTable
        Defaults to standard. For mt transcripts pass the vertebrate
        mitochondrial table.

    Returns
    -------
    str
        Amino acid sequence (previously returned a ``Bio.Seq.Seq``;
        now a plain string â€” all in-repo callers already use string
        semantics).
    """
    pass


def find_first_stop_codon(nucleotide_sequence, codon_table=STANDARD):
    """
    Given a sequence of codons (expected to have length multiple of three),
    return the codon offset of the first stop codon, or -1 if none is in
    the sequence. The meaning of "stop" depends on ``codon_table`` â€” in
    the vertebrate mitochondrial table, AGA and AGG are stops.
    """
    pass


def translate_in_frame_mutation(
        transcript,
        ref_codon_start_offset,
        ref_codon_end_offset,
        mutant_codons):
    """
    Returns:
        - mutant amino acid sequence
        - offset of first stop codon in the mutant sequence (or -1 if there was none)
        - boolean flag indicating whether any codons from the 3' UTR were used

    The codon table is selected automatically from the transcript's
    contig â€” mitochondrial transcripts use NCBI table 2 (AGA/AGG as
    stops, TGA as Trp, ATA as Met); everything else uses the standard
    table.

    Parameters
    ----------
    transcript : pyensembl.Transcript
        Reference transcript to which a cDNA mutation should be applied.

    ref_codon_start_offset : int
        Starting (base 0) integer offset into codons (character triplets) of the
        transcript's reference coding sequence.

    ref_codon_end_offset : int
        Final (base 0) integer offset into codons of the transcript's
        reference coding sequence.

    mutant_codons : str
        Nucleotide sequence to replace the reference codons with
        (expected to have length that is a multiple of three)
    """
    pass
