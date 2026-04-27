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

"""Phase-resolver interfaces for cis/trans-aware effect prediction
(openvax/varcode#269).

A :class:`PhaseResolver` answers "are these two variants on the same
haplotype?" from some evidence source â€” DNA ``PS`` tags, RNA
read co-occurrence, or an assembled-contig tool like
`Isovar <https://github.com/openvax/isovar>`_.

Varcode defines the protocol here; the resolvers plug into
:meth:`Variant.effects` / :meth:`VariantCollection.effects` via the
``phase_resolver`` kwarg. Concrete DNA-based and read-based resolvers
can live here too or be shipped by downstream tools.

This module deliberately imports nothing from Isovar. An
:class:`IsovarAssemblyProvider` is a duck-typed interface â€” Isovar
(or any contig assembly tool) implements it; varcode consumes it.
"""

from typing import Optional, Protocol, Sequence, runtime_checkable


@runtime_checkable
class IsovarAssemblyProvider(Protocol):
    """Minimal interface for a source of per-locus RNA assemblies
    with phased variants (#269, #259).

    An "assembly" is a consensus contig built from RNA reads spanning
    a somatic variant. Variants co-occurring on the same contig are
    in cis â€” they came from the same physical molecule, so
    co-occurrence is direct evidence, not inference. The contig's
    translated protein IS the observed mutant product, not something
    inferred from reference + edits.

    Isovar is the reference implementation, but varcode intentionally
    does not import it. Any tool exposing this shape plugs in â€” a
    long-read haplotype caller, a custom assembler, or a mock in
    tests.

    Implementers need to be consistent about ``transcript`` â€” if the
    tool returns different contigs per isoform, the methods must key
    on ``(variant, transcript)``. If the tool is isoform-agnostic,
    all ``transcript`` arguments may be ignored (the provider just
    returns the same contig for any).
    """

    def has_contig(self, variant, transcript) -> bool:
        """True if this provider has an assembled contig covering
        ``variant`` on ``transcript``."""
        ...

    def variants_in_contig(self, variant, transcript) -> Sequence:
        """Variants observed on the same contig as ``variant``.

        May include germline SNPs, nearby somatic variants, or
        ``variant`` itself (implementations pick their convention).
        Empty sequence when no contig covers ``variant``.
        """
        ...

    def mutant_transcript(self, variant, transcript):
        """The :class:`~varcode.MutantTranscript` assembled from the
        contig. ``None`` when no contig covers
        ``(variant, transcript)``.
        """
        ...


class IsovarPhaseResolver:
    """Phase resolver backed by an :class:`IsovarAssemblyProvider`
    (#269, #259).

    Two variants are cis if they appear on the same assembled contig.
    That's direct molecular evidence â€” not a probabilistic call.

    Usage::

        isovar_results = run_isovar(bam, vcf)
        resolver = IsovarPhaseResolver(isovar_results)
        effects = variants.effects(phase_resolver=resolver)

    Any effect whose ``(variant, transcript)`` is covered by an
    assembled contig gets its :attr:`~MutationEffect.mutant_transcript`
    populated with the contig-derived :class:`MutantTranscript` â€”
    the protein attached to the effect is the protein actually
    observed in RNA, not one inferred from the reference.
    """

    #: Provenance string for downstream consumers that filter by
    #: phase source. Matches the pattern established by the
    #: :class:`Outcome.source` field.
    source = "isovar"

    def __init__(self, provider: IsovarAssemblyProvider):
        self.provider = provider

    def has_contig(self, variant, transcript) -> bool:
        """Convenience passthrough to the provider."""
        pass

    def mutant_transcript(self, variant, transcript):
        """Return the assembled :class:`MutantTranscript`, or ``None``
        when this provider has no contig for ``(variant, transcript)``.
        """
        pass

    def in_cis(self, v1, v2, transcript=None) -> Optional[bool]:
        """Return ``True`` if ``v1`` and ``v2`` appear on the same
        Isovar contig, ``False`` if they're each on a different
        contig (distinct physical molecules â€” trans), ``None`` when
        neither variant has a contig (no evidence).

        ``transcript`` is required because assemblies may be
        isoform-specific; pass ``None`` only if the provider is
        isoform-agnostic (the protocol allows this).
        """
        pass

    def phased_partners(self, variant, transcript) -> Sequence:
        """Variants observed on the same contig as ``variant`` on
        ``transcript`` â€” i.e. the cis set. Empty if no contig."""
        pass


class VCFPhaseResolver:
    """Phase resolver backed by VCF ``GT`` + ``PS`` FORMAT fields.

    Reads the phase data that varcode's VCF loader already parses
    into :class:`~varcode.Genotype` (via #267): whether the
    ``GT`` delimiter was ``|`` (phased) or ``/`` (unphased), the
    ``PS`` phase-set identifier, and the per-haplotype allele indices
    in :attr:`Genotype.alleles`.

    Two variants are **cis** when they sit in the same phase set on
    the same haplotype slot, **trans** when they sit in the same
    phase set on different slots, and the resolver returns ``None``
    ("no evidence") for variants that aren't both phased, don't share
    a phase set, or lack called alleles.

    Compatible with any tool that writes standard-shaped VCF:
    WhatsHap, HapCUT2, DeepVariant, GATK HaplotypeCaller, long-read
    callers (PEPPER-DeepVariant, Clair3), population phasers
    (SHAPEIT5, Eagle2). varcode doesn't care which one wrote the
    file â€” it only reads ``GT`` and ``PS``.

    Multi-allelic sites are handled: varcode splits those rows into
    one :class:`~varcode.Variant` per ALT, each with an
    ``alt_allele_index`` preserved on the
    :class:`~varcode.VariantCollection` metadata. The resolver maps
    each variant to its GT-encoded index and asks "which haplotype
    slot carries this specific alt?".

    Single-sample by construction. Phase is per-sample; multi-sample
    VCFs need one resolver per sample.

    Currently supplies the cis/trans query but does **not** attach a
    :class:`~varcode.MutantTranscript` â€” DNA phasing alone doesn't
    produce an assembled contig. The natural next step is a
    ``HaplotypeEffect`` / multi-variant ``apply_variants_to_transcript``
    helper that, when two or more cis variants overlap the same
    transcript, builds a single joint :class:`MutantTranscript`
    applying all edits at once. That's a separate PR â€” this
    resolver already has the inputs it needs (``in_cis``) to drive
    the grouping.
    """

    #: Provenance tag, matching :attr:`IsovarPhaseResolver.source`.
    source = "vcf_ps"

    def __init__(self, variant_collection, sample):
        self._collection = variant_collection
        self._sample = sample

    def _genotype(self, variant):
        pass

    def _haplotype_slot(self, genotype, variant) -> Optional[int]:
        """Index into ``genotype.alleles`` where this variant's alt
        allele sits, or ``None`` when the sample doesn't carry the
        alt on any called haplotype.

        For a multi-allelic VCF row split into multiple Variants,
        each Variant has its own ``alt_allele_index``; this function
        honors that so ``GT=1|2`` correctly reports the first alt
        on slot 0 and the second alt on slot 1.
        """
        pass

    @staticmethod
    def _is_homozygous_alt(genotype, alt_idx: int) -> bool:
        """True when every called haplotype carries ``alt_idx``. In
        that case phase is deterministic regardless of the ``|``/``/``
        delimiter â€” both copies carry the alt, so co-occurring
        homozygous-alt variants are trivially cis on both haplotypes.
        """
        pass

    def in_cis(self, v1, v2, transcript=None) -> Optional[bool]:
        """Return ``True`` if ``v1`` and ``v2`` are on the same
        haplotype in the same phase set, ``False`` if they're on
        different haplotypes in the same phase set, ``None`` when
        the phase relationship can't be determined (unphased GT,
        different phase sets, uncalled alleles).

        ``transcript`` is accepted for interface symmetry with
        :class:`IsovarPhaseResolver.in_cis` but isn't consulted â€”
        DNA-level phase is isoform-agnostic.
        """
        pass

    def phased_partners(self, variant, transcript=None):
        """Variants in the collection that are cis with ``variant``
        under this resolver â€” i.e. sit in the same phase set on the
        same haplotype slot. Empty when ``variant`` isn't phased or
        has no called alt in the sample.
        """
        pass


def apply_phase_resolver_to_effects(effects, phase_resolver):
    """Post-process an :class:`EffectCollection` (or any iterable of
    :class:`MutationEffect`) to attach contig-derived
    :class:`MutantTranscript` objects when the resolver has evidence.

    Mutates each effect in place by setting
    ``effect.mutant_transcript``. Effects whose transcript isn't
    resolvable or whose ``(variant, transcript)`` has no contig are
    left untouched â€” so this is safe to call on a mixed collection
    where only some variants have RNA evidence.
    """
    pass


def build_haplotype_effects(variant_collection, effects, phase_resolver):
    """Enrich ``effects`` with :class:`HaplotypeEffect` entries when
    ``phase_resolver`` groups two or more cis variants on the same
    transcript (#269).

    Additive â€” per-variant effects stay on the collection. Returns a
    flat list of new :class:`HaplotypeEffect` objects the caller can
    concatenate onto the existing :class:`EffectCollection`.

    Groups variants by transcript first, then uses
    ``phase_resolver.in_cis(v_i, v_j, transcript)`` to partition each
    transcript's variants into cis sets. Any cis set with â‰¥ 2
    resolvable edits becomes one HaplotypeEffect via
    :func:`apply_variants_to_transcript`.

    Edit conflicts (overlapping cDNA ranges) cause the joint build
    to return ``None`` â€” the group is skipped silently (the
    per-variant effects still describe each variant individually).
    """
    pass
