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

"""Parse VCF symbolic alleles and breakends into
:class:`StructuralVariant` objects.

Kept as a small, self-contained module so the VCF loader can call it
without pulling in SV annotation. The parser is deliberately lenient
â€” unknown symbolic types collapse to ``sv_type="BND"`` with the raw
ALT preserved, so a VCF with novel SV extensions still loads rather
than silently dropping rows.
"""

import re
from typing import Optional

from .structural_variant import StructuralVariant, SV_TYPES


# VCF 4.3 symbolic ALT grammar: <TYPE> or <TYPE:SUBTYPE> (e.g.
# <INS:ME:ALU>). We care about the top-level token for routing.
_SYMBOLIC_RE = re.compile(r"^<([A-Za-z0-9_:]+)>$")


# VCF 4.1 Â§5.4 breakend grammar. An ALT is one of four shapes:
#   t[CHROM:POS[   â€” joined-after, orientation +[
#   t]CHROM:POS]   â€” joined-after, orientation +]
#   [CHROM:POS[t   â€” joined-before, orientation [+
#   ]CHROM:POS]t   â€” joined-before, orientation ]+
# where ``t`` is the REF-adjacent base(s) and [/] encode strandedness
# of the mate. We capture (prefix, open_bracket, mate_contig, mate_pos,
# close_bracket, suffix). Either prefix or suffix is non-empty, not
# both.
_BREAKEND_RE = re.compile(
    r"^(?P<prefix>[ACGTNacgtn]*)"
    r"(?P<open>[\[\]])"
    r"(?P<mate_contig>[^:\[\]]+):(?P<mate_pos>\d+)"
    r"(?P<close>[\[\]])"
    r"(?P<suffix>[ACGTNacgtn]*)$"
)


def _extract_info(info, key):
    """Pull an INFO field value, handling list-of-ints from CIPOS /
    CIEND and plain ints/strings otherwise. Returns ``None`` if
    missing or unparseable rather than raising â€” the VCF loader
    should surface malformed rows via the normal filter, not crash
    here."""
    pass


def parse_symbolic_alt(
        contig: str,
        start: int,
        ref: str,
        alt: str,
        info=None,
        genome=None) -> Optional[StructuralVariant]:
    """Parse a single symbolic or breakend ALT into a
    :class:`StructuralVariant`. Returns ``None`` if the ALT is not
    symbolic (the caller keeps handling it as a simple variant).

    ``info`` is an optional mapping (e.g. a ``pyvcf`` INFO dict) that
    may carry ``END``, ``SVTYPE``, ``CIPOS``, ``CIEND``, ``MATEID``,
    etc. The parser reads those when present but doesn't require
    them â€” the ALT shape alone is enough to distinguish symbolic
    from breakend from inline.
    """
    pass
