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
Shared helpers for reading and writing ``# key=value`` metadata headers
at the top of CSV files produced by VariantCollection / EffectCollection.

The format is:

    # varcode_version=2.0.0
    # reference_name=GRCh38
    # ...
    col_a,col_b,col_c
    1,2,3

Any line starting with ``#`` before the first non-comment line is
treated as a metadata header of the form ``# key=value``. Lines that
don't fit that shape are ignored (but still skipped on read via
``pandas.read_csv(comment='#')``).
"""

from collections import OrderedDict


HEADER_PREFIX = "#"

# VariantCollection historically emits a "chr" column and
# EffectCollection emits "contig" â€” the reader should accept either so
# CSVs are interchangeable across the two collection types. Tracked in
# openvax/varcode#274.
CONTIG_COLUMN_ALIASES = ("contig", "chr")


def resolve_contig_column(columns):
    """Return the first of :data:`CONTIG_COLUMN_ALIASES` that appears in
    ``columns``, or ``None`` if none do.
    """
    pass


def _parse_major_minor(version_string):
    """Return (major, minor) integers from a semver-ish version string.

    Tolerates trailing ``.patch``, ``+build`` and ``-pre`` suffixes;
    returns ``None`` when the first two dot-separated components aren't
    both integers.
    """
    pass


def warn_on_version_drift(header_metadata, current_version, source_path):
    """Emit ``warnings.warn`` when the CSV's ``varcode_version`` header
    reports a major-version mismatch against ``current_version``.

    Minor and patch drift are silent (semver guarantees compatibility
    within a major line). Major drift is load-bearing because
    annotation logic can change â€” the effects reconstructed on read
    may differ from the ones that were written.

    Also checks ``annotator`` and ``annotator_version`` when both are
    present in the header: warns when the CSV was written with a
    different annotator than the current default, or when the
    annotator version has a major mismatch (#271 stage 3b).
    """
    pass


def write_metadata_header(file_obj, metadata):
    """Write ``# key=value`` lines for each item in ``metadata``.

    Values that are None are skipped so the header stays tidy when a
    field wasn't populated.
    """
    pass


def read_metadata_header(path):
    """Parse leading ``#`` lines of a CSV into a dict.

    Blank / whitespace-only lines at the top are tolerated and skipped;
    parsing only terminates when a non-blank line that doesn't start
    with ``#`` is encountered (the CSV body).

    Returns
    -------
    OrderedDict
        ``key -> value`` pairs in the order they appeared. Values are
        always strings; callers are responsible for coercion.
    """
    pass
