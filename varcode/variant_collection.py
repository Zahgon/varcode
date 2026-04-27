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

from collections import OrderedDict

import pandas as pd
from sercol import Collection

from .effects import EffectCollection
from .common import memoize
from .csv_helpers import (
    CONTIG_COLUMN_ALIASES,
    read_metadata_header,
    resolve_contig_column,
    warn_on_version_drift,
    write_metadata_header,
)
from .errors import SampleNotFoundError
from .genotype import Genotype, Zygosity
from .variant import Variant, variant_ascending_position_sort_key
from .version import __version__ as _varcode_version


class VariantCollection(Collection):
    def __init__(
            self,
            variants,
            distinct=True,
            sort_key=variant_ascending_position_sort_key,
            sources=None,
            source_to_metadata_dict={}):
        """
        Construct a VariantCollection from a list of Variant records.

        Parameters
        ----------
        variants : iterable
            Variant objects contained in this VariantCollection

        distinct : bool
            Don't keep repeated variants

        sort_key : callable

        sources : set
            Optional set of source names, may be larger than those for
            which we have metadata dictionaries.

        source_to_metadata_dict : dict
            Dictionary mapping each source name (e.g. VCF path) to a dictionary
            from metadata attributes to values.
        """
        self.source_to_metadata_dict = source_to_metadata_dict
        if sources is None:
            sources = set(source_to_metadata_dict.keys())
        if any(source not in sources for source in source_to_metadata_dict.keys()):
            raise ValueError(
                "Mismatch between sources=%s and keys of source_to_metadata_dict=%s" % (
                    sources,
                    set(source_to_metadata_dict.keys())))
        Collection.__init__(
            self,
            elements=variants,
            distinct=distinct,
            sort_key=sort_key,
            sources=sources)
        # Keep self.variants in sync with the Collection's post-sort,
        # post-dedup elements so that iterating `vc` and reading
        # `vc.variants` produce the same order.  See openvax/varcode#220.
        self.variants = self.elements

    @property
    def metadata(self):
        """
        The most common usage of a VariantCollection is loading a single VCF,
        in which case it's annoying to have to always specify that path
        when accessing metadata fields. This property is meant to both maintain
        backward compatibility with old versions of Varcode and make the common
        case easier.
        """
        pass

    def to_dict(self):
        """
        Since Collection.to_dict() returns a state dictionary with an
        'elements' field we have to rename it to 'variants'.
        """
        pass

    def clone_with_new_elements(self, new_elements):
        """
        Create another VariantCollection of the same class and with
        same state (including metadata) but possibly different entries.

        Warning: metadata is a dictionary keyed by variants. This method
        leaves that dictionary as-is, which may result in extraneous entries
        or missing entries.
        """
        pass

    def effects(
            self, raise_on_error=True, splice_outcomes=False,
            annotator=None, phase_resolver=None):
        """
        Parameters
        ----------
        raise_on_error : bool, optional
            If exception is raised while determining effect of variant on a
            transcript, should it be raised? This default is True, meaning
            errors result in raised exceptions, otherwise they are only logged.

        splice_outcomes : bool, optional
            If True, splice-disrupting effects are wrapped in a
            :class:`varcode.splice_outcomes.SpliceOutcomeSet` carrying
            multiple plausible outcomes. Opt-in; default False
            preserves existing behaviour. See openvax/varcode#262.

        annotator : str, EffectAnnotator, or None
            Per-call annotator override applied to every variant in
            the collection. See :meth:`Variant.effects` and
            openvax/varcode#271.

        phase_resolver : PhaseResolver or None
            Optional phase-evidence source (e.g.
            :class:`~varcode.phasing.IsovarPhaseResolver`). When
            provided, any effect whose ``(variant, transcript)`` is
            covered by an assembled contig has its
            ``mutant_transcript`` populated with the contig-derived
            :class:`~varcode.MutantTranscript`. See
            openvax/varcode#269.
        """
        pass

    @memoize
    def reference_names(self):
        """
        All distinct reference names used by Variants in this
        collection.

        Returns
        -------
        set of str
        """
        pass

    @memoize
    def original_reference_names(self):
        """
        Similar to `reference_names` but preserves UCSC references,
        so that a variant collection derived from an hg19 VCF would
        return {"hg19"} instead of {"GRCh37"}.

        Returns
        -------
        set of str
        """
        pass

    def groupby_gene(self):
        pass

    def groupby_gene_name(self):
        """
        Group variants by the gene names they overlap, which may put each
        variant in multiple groups.
        """
        pass

    def groupby_gene_id(self):
        pass

    def gene_counts(self):
        """
        Returns number of elements overlapping each gene name. Expects the
        derived class (VariantCollection or EffectCollection) to have
        an implementation of groupby_gene_name.
        """
        pass

    def detailed_string(self):
        pass

    def filter_by_transcript_expression(
            self,
            transcript_expression_dict,
            min_expression_value=0.0):
        """
        Filters variants down to those which have overlap a transcript whose
        expression value in the transcript_expression_dict argument is greater
        than min_expression_value.

        Parameters
        ----------
        transcript_expression_dict : dict
            Dictionary mapping Ensembl transcript IDs to expression estimates
            (either FPKM or TPM)

        min_expression_value : float
            Threshold above which we'll keep an effect in the result collection
        """
        pass

    def filter_by_gene_expression(
            self,
            gene_expression_dict,
            min_expression_value=0.0):
        """
        Filters variants down to those which have overlap a gene whose
        expression value in the transcript_expression_dict argument is greater
        than min_expression_value.

        Parameters
        ----------
        gene_expression_dict : dict
            Dictionary mapping Ensembl gene IDs to expression estimates
            (either FPKM or TPM)

        min_expression_value : float
            Threshold above which we'll keep an effect in the result collection
        """
        pass

    def exactly_equal(self, other):
        '''
        Comparison between VariantCollection instances that takes into account
        the info field of Variant instances.

        Returns
        ----------
        True if the variants in this collection equal the variants in the other
        collection. The Variant.info fields are included in the comparison.
        '''
        pass

    @classmethod
    def _merge_metadata_dictionaries(cls, dictionaries):
        """
        Helper function for combining variant collections: given multiple
        dictionaries mapping:
             source name -> (variant -> (attribute -> value))

        Returns dictionary with union of all variants and sources.
        """
        pass

    @classmethod
    def _combine_variant_collections(cls, combine_fn, variant_collections, kwargs):
        """
        Create a single VariantCollection from multiple different collections.

        Parameters
        ----------

        cls : class
            Should be VariantCollection

        combine_fn : function
            Function which takes any number of sets of variants and returns
            some combination of them (typically union or intersection).

        variant_collections : tuple of VariantCollection

        kwargs : dict
            Optional dictionary of keyword arguments to pass to the initializer
            for VariantCollection.
        """
        pass

    def union(self, *others, **kwargs):
        """
        Returns the union of variants in a several VariantCollection objects.
        """
        pass

    def intersection(self, *others, **kwargs):
        """
        Returns the intersection of variants in several VariantCollection objects.
        """
        pass

    _DATAFRAME_COLUMNS = (
        "chr", "start", "ref", "alt", "gene_name", "gene_id",
    )

    def to_dataframe(self):
        """Build a DataFrame from this variant collection."""
        pass

    def to_csv(self, path, include_header=True):
        """Write this collection to CSV.

        Parameters
        ----------
        path : str
            Output path.

        include_header : bool
            If True (default), prepend ``# key=value`` metadata lines
            with varcode version and reference genome so the file can
            be read back via ``from_csv`` without supplying a genome
            explicitly. Pass ``include_header=False`` for fast
            consumers that don't tolerate comment lines.
        """
        pass

    def _serialized_reference_name(self):
        """Pick a reference-name string to record in the CSV header.

        Uses the first variant's reference_name. Returns None if the
        collection is empty or has no consistent reference.
        """
        pass

    @classmethod
    def from_csv(
            cls,
            path,
            genome=None,
            distinct=True,
            sort_key=variant_ascending_position_sort_key):
        """Rebuild a VariantCollection from a CSV previously written by
        ``VariantCollection.to_csv()``.

        The CSV round-trip is human-readable and easy to inspect. For
        byte-for-byte round-trip or for faster loading of large
        collections (â‰³10k variants), prefer ``from_json`` â€” CSV parsing
        plus per-row Variant construction is significantly slower.

        Parameters
        ----------
        path : str
            Path to the CSV file. Lines starting with '#' are treated as
            comments and parsed as ``key=value`` metadata.

        genome : pyensembl.Genome, str, int, or None
            Reference genome to associate with the loaded variants. If
            ``None``, the reference is read from the CSV's metadata
            header (``# reference_name=...``). If neither is available,
            raises ``ValueError``.

        distinct : bool
            Drop duplicate variants (same as the constructor).

        sort_key : callable
            Sort key for the resulting collection.

        Returns
        -------
        VariantCollection
        """
        pass

    # ------------------------------------------------------------------
    # Genotype / zygosity access (openvax/varcode#267).
    #
    # The VCF loader already captures per-sample FORMAT fields in
    # self.source_to_metadata_dict[path][variant]['sample_info']. These
    # methods surface that data as structured Genotype objects and
    # provide sample-aware filtering helpers.
    # ------------------------------------------------------------------

    def _metadata_for(self, variant):
        """Find the metadata dict for a variant across all sources.

        Returns None if the variant isn't tracked in any of this
        collection's source-keyed metadata maps.
        """
        pass

    @property
    def samples(self):
        """Sorted list of sample names present in the collection's
        ``sample_info`` metadata (empty if no VCFs with sample columns
        were loaded)."""
        pass

    def has_sample_data(self):
        """True if the collection has any per-sample genotype info."""
        pass

    def genotype(self, variant, sample):
        """Return the ``Genotype`` for ``sample`` at ``variant``.

        Parameters
        ----------
        variant : Variant
        sample : str

        Returns
        -------
        Genotype or None
            ``None`` if the variant has no sample_info metadata at all
            (e.g. it was constructed directly rather than loaded from
            a multi-sample VCF).

        Raises
        ------
        SampleNotFoundError
            If the variant's metadata exists but doesn't include the
            requested sample. Subclass of ``KeyError``.
        """
        pass

    def _alt_index_for(self, variant):
        """VCF GT-encoded index (1-based) of the variant's alt on the
        original VCF row, or ``None`` if unknown.

        Single-alt rows and variants not loaded from VCF effectively
        have alt_allele_index == 0, which encodes to GT index 1.
        """
        pass

    def zygosity(self, variant, sample):
        """Zygosity of the given sample at the given variant.

        Multi-allelic aware: at a site split into multiple Variants,
        each asks "does this sample carry *this* alt?".
        """
        pass

    def for_sample(self, sample):
        """Return a VariantCollection restricted to variants where
        ``sample`` carries the alt (heterozygous or homozygous). Useful
        for multi-sample VCFs where not every row is called in every
        sample.
        """
        pass

    def heterozygous_in(self, sample):
        """Variants where ``sample`` is heterozygous for this variant's alt."""
        pass

    def homozygous_alt_in(self, sample):
        """Variants where ``sample`` is homozygous for this variant's alt."""
        pass

    def _filter_by_zygosity(self, sample, keep):
        # Pre-validate the sample once so a typo fails loudly rather
        # than silently returning an empty collection.
        pass

    # ------------------------------------------------------------------
    # (end genotype methods)
    # ------------------------------------------------------------------

    def clone_without_ucsc_data(self):
        pass
