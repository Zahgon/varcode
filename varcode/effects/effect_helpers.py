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
Helper functions for determine effect annotation for a variant
"""


from ..nucleotides import PURINE_NUCLEOTIDES, AMINO_NUCLEOTIDES

def variant_overlaps_interval(
        variant_start,
        n_ref_bases,
        interval_start,
        interval_end):
    """
    Does a variant overlap a given interval on the same chromosome?

    Parameters
    ----------
    variant_start : int
        Inclusive base-1 position of variant's starting location
        (or location before an insertion)

    n_ref_bases : int
        Number of reference bases affect by variant (used to compute
        end coordinate or determine whether variant is an insertion)

    interval_start : int
        Interval's inclusive base-1 start position

    interval_end : int
        Interval's inclusive base-1 end position
    """
    pass


def matches_exon_end_pattern(seq):
    """Does the end of the nucleotide string `seq` match the canonical splice
    signal for the 3' end of an exon: "MAG", where M is either amino base.
    """
    pass

def changes_exonic_splice_site(
        transcript_offset,
        transcript,
        transcript_ref,
        transcript_alt,
        exon_start_offset,
        exon_end_offset,
        exon_number):
    """Does the given exonic mutation of a particular transcript change a
    splice site?

    Parameters
    ----------
    transcript_offset : int
        Offset from start of transcript of first reference nucleotide
        (or the last nucleotide before an insertion)

    transcript : pyensembl.Transcript

    transcript_ref : str
        Reference nucleotides

    transcript_alt : alt
        Alternate nucleotides

    exon_start_offset : int
        Start offset of exon relative to beginning of transcript

    exon_end_offset : int
        End offset of exon relative to beginning of transcript

    exon_number : int
        Which exon in the order they form the transcript
    """
    pass
