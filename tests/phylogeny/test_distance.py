"""
Unit tests for influenza_phylogeny.phylogeny.distance.

Verifies analytic evolutionary corrections, gap policies, saturation,
Biopython matrix compatibility, and non-mutation of alignments.
"""

from collections.abc import Iterator
from copy import deepcopy
from math import log
from typing import cast

import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceCalculator
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from influenza_phylogeny.phylogeny.distance import calculate_distances


def make_alignment(*sequences: str) -> MultipleSeqAlignment:
    """Build synthetic aligned records with stable sequence identifiers."""
    return MultipleSeqAlignment([
        SeqRecord(Seq(sequence), id=f"SEQ_{i}")
        for i, sequence in enumerate(sequences)
    ])


def records(alignment: MultipleSeqAlignment) -> list[SeqRecord]:
    """Return records with explicit Biopython iterator typing."""
    return list(cast(Iterator[SeqRecord], iter(alignment)))


class TestDistanceValidation:
    """Reject malformed inputs and incompatible model configurations."""

    def test_rejects_wrong_alignment_type(self) -> None:
        """Require a Biopython multiple sequence alignment."""
        with pytest.raises(TypeError, match="MultipleSeqAlignment"):
            calculate_distances("invalid")  # pyright: ignore[reportArgumentType]

    def test_rejects_single_record(self) -> None:
        """Require at least two aligned sequences."""
        with pytest.raises(ValueError, match="at least two"):
            calculate_distances(make_alignment("ACGT"))

    def test_rejects_duplicate_identifiers(self) -> None:
        """Prevent duplicate leaf names in the distance matrix."""
        alignment = make_alignment("ACGT", "ACGT")
        records(alignment)[1].id = "SEQ_0"
        with pytest.raises(ValueError, match="duplicate"):
            calculate_distances(alignment)

    def test_rejects_blank_identifier(self) -> None:
        """Reject empty sequence identifiers."""
        alignment = make_alignment("ACGT", "ACGT")
        records(alignment)[1].id = " "
        with pytest.raises(ValueError, match="invalid sequence identifiers"):
            calculate_distances(alignment)

    @pytest.mark.parametrize("model", ["jc69", "k80", "tn93"])
    def test_rejects_nucleotide_models_on_proteins(self, model: str) -> None:
        """Require nucleotide input for nucleotide corrections."""
        with pytest.raises(ValueError, match="requires nucleotide"):
            calculate_distances(make_alignment("ACDE", "ACDF"), model=model, sequence_type="protein")  # pyright: ignore[reportArgumentType]

    @pytest.mark.parametrize("model", ["poisson", "blosum62", "pam250"])
    def test_rejects_protein_models_on_nucleotides(self, model: str) -> None:
        """Require protein input for protein-specific distances."""
        with pytest.raises(ValueError, match="requires protein"):
            calculate_distances(make_alignment("ACGT", "ACGA"), model=model)  # pyright: ignore[reportArgumentType]

    def test_rejects_unknown_model(self) -> None:
        """Reject unsupported distance models."""
        with pytest.raises(ValueError, match="Unsupported distance model"):
            calculate_distances(make_alignment("ACGT", "ACGT"), model="gtr")  # pyright: ignore[reportArgumentType]


class TestNucleotideDistances:
    """Verify nucleotide distances against independent analytic formulas."""

    def test_uncorrected_p_distance(self) -> None:
        """Count one mismatch among eight comparable sites."""
        matrix = calculate_distances(make_alignment("ACGTACGT", "AGGTACGT"))
        assert isinstance(matrix, DistanceMatrix)
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(1 / 8)

    def test_jc69_analytic_value(self) -> None:
        """Apply the JC69 correction to a known mismatch proportion."""
        matrix = calculate_distances(make_alignment("ACGTACGT", "AGGTACGT"), model="jc69")
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(-0.75 * log(1 - 4 * (1 / 8) / 3))

    def test_k80_transition_value(self) -> None:
        """Distinguish a single transition from a transversion."""
        matrix = calculate_distances(make_alignment("ACGTACGT", "ACATACGT"), model="k80")
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(-0.5 * log(1 - 2 / 8))

    def test_k80_transversion_value(self) -> None:
        """Calculate K80 with one transversion and no transitions."""
        matrix = calculate_distances(make_alignment("ACGTACGT", "AGGTACGT"), model="k80")
        q = 1 / 8
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(-0.5 * log(1 - q) - 0.25 * log(1 - 2 * q))

    def test_tn93_identical_sequences(self) -> None:
        """Return zero for identical sequences containing all four bases."""
        matrix = calculate_distances(make_alignment("ACGTACGT", "ACGTACGT"), model="tn93")
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(0)

    def test_tn93_equal_frequencies_reduces_to_k80(self) -> None:
        """Recover K80 when nucleotide frequencies are equal."""
        # The pooled composition is not exactly equal after the mutation;
        # use a balanced pair with a compensating reciprocal substitution.
        balanced = make_alignment("ACGTACGT", "AGCTACGT")
        tn93 = calculate_distances(balanced, model="tn93")
        k80 = calculate_distances(balanced, model="k80")
        assert tn93["SEQ_0", "SEQ_1"] == pytest.approx(k80["SEQ_0", "SEQ_1"]) # pyright: ignore[reportUnknownArgumentType]

    def test_jc69_saturation(self) -> None:
        """Reject distances beyond the JC69 correction domain."""
        with pytest.raises(ValueError, match="saturation"):
            calculate_distances(make_alignment("AAAA", "CCCC"), model="jc69")

    def test_tn93_missing_base_frequency(self) -> None:
        """Reject TN93 when a nucleotide frequency is zero."""
        with pytest.raises(ValueError, match="positive A/C/G/T"):
            calculate_distances(make_alignment("AAAA", "AAAG"), model="tn93")


class TestProteinDistances:
    """Verify protein corrections and scoring-matrix compatibility."""

    def test_protein_identity(self) -> None:
        """Count one protein mismatch among six positions."""
        matrix = calculate_distances(make_alignment("ACDEFG", "ACDEFA"), sequence_type="protein")
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(1 / 6)

    def test_poisson_analytic_value(self) -> None:
        """Apply the Poisson correction to a known mismatch proportion."""
        matrix = calculate_distances(make_alignment("ACDEFG", "ACDEFA"), model="poisson", sequence_type="protein")
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(-log(5 / 6))

    @pytest.mark.parametrize("model", ["blosum62", "pam250"])
    def test_scoring_matrix_returns_biopython_matrix(self, model: str) -> None:
        """Return finite nonnegative scoring distances from Biopython."""
        matrix = calculate_distances(make_alignment("ACDEFG", "ACDEFA"), model=model, sequence_type="protein")  # pyright: ignore[reportArgumentType]
        assert isinstance(matrix, DistanceMatrix)
        assert matrix["SEQ_0", "SEQ_1"] >= 0 # pyright: ignore[reportOperatorIssue]

    def test_poisson_saturation(self) -> None:
        """Reject completely dissimilar proteins under Poisson correction."""
        with pytest.raises(ValueError, match="saturation"):
            calculate_distances(make_alignment("AAAA", "CCCC"), model="poisson", sequence_type="protein")


class TestGapHandling:
    """Verify missing-site policies and matrix invariants."""

    def test_pairwise_deletion(self) -> None:
        """Exclude missing sites independently for each sequence pair."""
        matrix = calculate_distances(make_alignment("ACG-T", "ATGGT"))
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(1 / 4)

    def test_complete_deletion(self) -> None:
        """Exclude columns with gaps in any aligned record."""
        alignment = make_alignment("ACGT", "ATGT", "AC-T")
        matrix = calculate_distances(alignment, gap_policy="complete")
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(1 / 3)

    def test_error_policy_rejects_ambiguity(self) -> None:
        """Reject ambiguous symbols under strict site handling."""
        with pytest.raises(ValueError, match="noncanonical"):
            calculate_distances(make_alignment("ACNT", "ACGT"), gap_policy="error")

    def test_no_comparable_sites(self) -> None:
        """Reject sequence pairs without overlapping canonical sites."""
        with pytest.raises(ValueError, match="No comparable sites"):
            calculate_distances(make_alignment("AA--", "--TT"))

    def test_matrix_symmetry_and_order(self) -> None:
        """Preserve input ordering, symmetry, and zero diagonal."""
        matrix = calculate_distances(make_alignment("ACGT", "ACGA", "ACGG"))
        assert matrix.names == ["SEQ_0", "SEQ_1", "SEQ_2"] # pyright: ignore[reportUnknownMemberType]
        for name in matrix.names: # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
            assert matrix[name, name] == pytest.approx(0)
        assert matrix["SEQ_0", "SEQ_1"] == matrix["SEQ_1", "SEQ_0"]

    def test_input_alignment_unchanged(self) -> None:
        """Leave original records, order, and residues unchanged."""
        alignment = make_alignment("ACGT", "ACGA")
        before = deepcopy([(r.id, str(r.seq)) for r in records(alignment)])
        calculate_distances(alignment, model="jc69")
        assert [(r.id, str(r.seq)) for r in records(alignment)] == before 


class TestTN93Reference:
    """Compare TN93 calculations against the CDC implementation."""

class TestReferenceCrossChecks:
    """Cross-check distance models against independent reference implementations."""


    def test_tn93_matches_cdc_reference(self) -> None:
        """Compare TN93 calculations against the CDC implementation."""

        tn93 = pytest.importorskip("tn93.tn93")

        alignment = make_alignment(
            "ACGT" * 25,
            "AGGT" + "ACGT" * 24,
        )

        calculator = tn93.TN93(
            minimum_overlap=1,
        )

        aligned_records = records(alignment)

        reference_output = calculator.tn93_distance(
            aligned_records[0],
            aligned_records[1],
            "SKIP",
        )

        reference_distance = float(
            reference_output.rsplit(",", maxsplit=1)[-1]
        )

        our_matrix = calculate_distances(
            alignment,
            model="tn93",
            sequence_type="nucleotide",
            gap_policy="pairwise",
        )

        our_distance = our_matrix[ # pyright: ignore[reportUnknownVariableType]
            "SEQ_0",
            "SEQ_1",
        ]

        assert our_distance == pytest.approx(
            reference_distance,
            abs=1e-6,
        )

    def test_identity_matches_biopython(self) -> None:
        """Match Biopython's DistanceCalculator('identity') on gap-free sequences."""
        alignment = make_alignment("ACGTACGT", "AGGTACGA", "ACGTACGA")
        our_matrix = calculate_distances(
            alignment,
            model="identity",
            sequence_type="nucleotide",
            gap_policy="error",
        )
        bio_matrix = DistanceCalculator("identity").get_distance(alignment)  # pyright: ignore[reportUnknownMemberType]

        for i in range(3):
            for j in range(i + 1, 3):
                pair = (f"SEQ_{i}", f"SEQ_{j}")
                assert our_matrix[pair] == pytest.approx(bio_matrix[pair])  # pyright: ignore[reportUnknownArgumentType]

    def test_jc69_and_k80_match_skbio(self) -> None:
            """Match scikit-bio evolutionary distances on a gap-free alignment."""
            skbio = pytest.importorskip("skbio")
            from skbio.sequence.distance import jc69 as skbio_jc69  # pyright: ignore[reportUnknownVariableType, reportMissingTypeStubs]
            from skbio.sequence.distance import k2p as skbio_k2p  # pyright: ignore[reportUnknownVariableType, reportAttributeAccessIssue, reportMissingTypeStubs]

            seq_a = "ACGTACGTACGT"
            seq_b = "ACATAGGTACGA"  # transitions + transversions
            alignment = make_alignment(seq_a, seq_b)

            sk_a = skbio.DNA(seq_a)
            sk_b = skbio.DNA(seq_b)

            our_jc69 = calculate_distances(alignment, model="jc69")["SEQ_0", "SEQ_1"] # pyright: ignore[reportUnknownVariableType]
            our_k80 = calculate_distances(alignment, model="k80")["SEQ_0", "SEQ_1"] # pyright: ignore[reportUnknownVariableType]

            assert our_jc69 == pytest.approx(skbio_jc69(sk_a, sk_b), abs=1e-6)
            assert our_k80 == pytest.approx(skbio_k2p(sk_a, sk_b), abs=1e-6)

    def test_k80_mixed_transitions_and_transversions(self) -> None:
        """Verify K80 closed-form formula when both P and Q are nonzero."""
        # 12 sites: 1 transition (G->A at pos 2), 1 transversion (T->G at pos 7)
        alignment = make_alignment("ACGTACGTACGT", "ACATACGGACGT")
        p = 1 / 12
        q = 1 / 12
        expected = -0.5 * log(1.0 - 2.0 * p - q) - 0.25 * log(1.0 - 2.0 * q)

        matrix = calculate_distances(alignment, model="k80")
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(expected)

    def test_poisson_multiple_substitutions(self) -> None:
        """Verify Poisson closed-form formula across multiple mismatches."""
        # 10 sites, 3 mismatches -> p = 0.3
        alignment = make_alignment("ACDEFGHIKL", "ACDEFGHAAA")
        expected = -log(1.0 - 3 / 10)

        matrix = calculate_distances(
            alignment,
            model="poisson",
            sequence_type="protein",
        )
        assert matrix["SEQ_0", "SEQ_1"] == pytest.approx(expected)