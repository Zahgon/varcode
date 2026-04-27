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


def insert_before(sequence, offset, new_residues):
    """Mutate the given sequence by inserting the string `new_residues` before
    `offset`.

    Parameters
    ----------
    sequence : sequence
        String of amino acids or DNA bases

    offset : int
        Base 0 offset from start of sequence, after which we should insert
        `new_residues`.

    new_residues : sequence
    """
    pass

def insert_after(sequence, offset, new_residues):
    """Mutate the given sequence by inserting the string `new_residues` after
    `offset`.

    Parameters
    ----------
    sequence : sequence
        String of amino acids or DNA bases

    offset : int
        Base 0 offset from start of sequence, after which we should insert
        `new_residues`.

    new_residues : sequence
    """
    pass

def substitute(sequence, offset, ref, alt):
    """Mutate a sequence by substituting given `alt` at instead of `ref` at the
    given `position`.

    Parameters
    ----------
    sequence : sequence
        String of amino acids or DNA bases

    offset : int
        Base 0 offset from start of `sequence`

    ref : sequence or str
        What do we expect to find at the position?

    alt : sequence or str
        Alternate sequence to insert
    """
    pass
