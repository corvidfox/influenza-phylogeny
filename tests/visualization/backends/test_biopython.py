"""
Unit tests for influenza_phylogeny.visualization.backends.biopython.

Verifies Matplotlib rendering, accession-keyed highlighting, input
validation, and preservation of caller-owned trees and metadata.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from copy import deepcopy
from unittest.mock import Mock

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest
from Bio.Phylo.BaseTree import Clade, Tree
from matplotlib.colors import to_hex

from influenza_phylogeny.visualization.backends import biopython as backend
from influenza_phylogeny.visualization.backends.biopython import MatplotlibRenderedTree
from influenza_phylogeny.sequences.metadata import MetadataTable


def make_tree() -> Tree:
    """Create a small tree with named terminal branches."""
    return Tree(root=Clade(clades=[
        Clade(branch_length=0.2, clades=[
            Clade(name="ACC_A", branch_length=0.1),
            Clade(name="ACC_B", branch_length=0.15),
        ]),
        Clade(name="ACC_C", branch_length=0.3),
    ]), rooted=False)


def make_metadata() -> MetadataTable:
    """Provide vaccine flags with mixed case and whitespace."""
    return {
        "ACC_A": {"name": "Vaccine strain", "vaccine_component": " true "},
        "ACC_B": {"name": "Circulating strain", "vaccine_component": "FALSE"},
        "ACC_C": {"name": "Unknown status", "vaccine_component": None},
    }


@pytest.fixture
def capture_draw(monkeypatch: pytest.MonkeyPatch) -> Mock:
    """Capture the styled tree and arguments passed to Biopython drawing."""
    spy = Mock()
    monkeypatch.setattr(backend.Phylo, "draw", spy)
    return spy


class TestBiopythonRendering:
    """Verify backend output and the actual Matplotlib drawing path."""

    def test_returns_native_visualization(self) -> None:
        """Produce a usable figure and axes from a valid phylogeny."""
        rendered = backend.render(make_tree())
        try:
            assert isinstance(rendered, MatplotlibRenderedTree)
            assert rendered.axes.figure is rendered.figure
            assert rendered.backend == "biopython"
            assert len(rendered.axes.lines) + len(rendered.axes.collections) > 0
        finally:
            plt.close(rendered.figure)

    def test_highlights_only_selected_terminal_branches_and_labels(
        self, capture_draw: Mock
    ) -> None:
        """Style vaccine tips without coloring their ancestors or other tips."""
        rendered = backend.render(make_tree(), metadata=make_metadata())
        try:
            capture_draw.assert_called_once()
            styled = capture_draw.call_args.args[0]
            labels = capture_draw.call_args.kwargs["label_colors"]
            colors = {tip.name: tip.color.to_hex() for tip in styled.get_terminals()}
            assert colors["ACC_A"] == str(to_hex("#D55E00"))
            assert colors["ACC_B"] == str(to_hex("#333333"))
            assert colors["ACC_C"] == str(to_hex("#333333"))
            assert all(node.color.to_hex() == to_hex("#333333")
                       for node in styled.get_nonterminals())
            assert labels("Vaccine strain") == to_hex("#D55E00")
            assert labels("Circulating strain") == to_hex("#333333")
        finally:
            plt.close(rendered.figure)

    def test_custom_highlight_field_and_colors(self, capture_draw: Mock) -> None:
        """Support other metadata fields without changing backend logic."""
        metadata: MetadataTable = {
            "ACC_A": {"host": "avian"},
            "ACC_B": {"host": "human"},
            "ACC_C": {"host": None},
        }
        rendered = backend.render(
            make_tree(), metadata=metadata, highlight_field="host",
            highlight_value="avian", highlight_color="blue", default_color="black",
        )
        try:
            styled = capture_draw.call_args.args[0]
            colors = {tip.name: tip.color.to_hex() for tip in styled.get_terminals()}
            assert colors == {"ACC_A": "#0000ff", "ACC_B": "#000000", "ACC_C": "#000000"}
        finally:
            plt.close(rendered.figure)

    def test_missing_metadata_is_allowed(self, capture_draw: Mock) -> None:
        """Render unannotated trees and partial metadata without errors."""
        for metadata in (None, {"ACC_A": {"vaccine_component": "TRUE"}}):
            rendered = backend.render(make_tree(), metadata=metadata) # pyright: ignore[reportArgumentType]
            plt.close(rendered.figure)
        assert capture_draw.call_count == 2

    def test_does_not_mutate_inputs(self) -> None:
        """Leave original tree topology, branch styling, and metadata unchanged."""
        tree = make_tree()
        metadata = make_metadata()
        original_tree = deepcopy(tree)
        original_metadata = deepcopy(metadata)
        rendered = backend.render(tree, metadata=metadata)
        try:
            assert metadata == original_metadata
            assert [tip.name for tip in tree.get_terminals()] == [ # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
                tip.name for tip in original_tree.get_terminals() # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
            ]
            assert [tip.branch_length for tip in tree.get_terminals()] == [ # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
                tip.branch_length for tip in original_tree.get_terminals() # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
            ]
            assert all(node.color is None for node in tree.find_clades()) # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
        finally:
            plt.close(rendered.figure)

    def test_adds_legend_for_highlighted_metadata(self) -> None:
        """Show a legend when metadata-based highlighting is active."""
        rendered = backend.render(
            make_tree(),
            metadata=make_metadata(),
        )

        try:
            legend = rendered.axes.get_legend()

            assert legend is not None

            labels = [
                text.get_text()
                for text in legend.get_texts()
            ]

            assert labels == [
                "Vaccine component",
                "Other sampled strains",
            ]

        finally:
            plt.close(rendered.figure)            

    def test_omits_legend_without_highlighting(self) -> None:
        """Avoid displaying an unnecessary legend for unannotated trees."""
        rendered = backend.render(make_tree())

        try:
            assert rendered.axes.get_legend() is None

        finally:
            plt.close(rendered.figure)

    def test_custom_legend_labels(self) -> None:
        """Use caller-provided labels for metadata highlighting."""
        rendered = backend.render(
            make_tree(),
            metadata=make_metadata(),
            highlight_label="Selected vaccine strains",
            default_label="Other strains",
        )

        try:
            legend = rendered.axes.get_legend()

            assert legend is not None

            labels = [
                text.get_text()
                for text in legend.get_texts()
            ]

            assert labels == [
                "Selected vaccine strains",
                "Other strains",
            ]

        finally:
            plt.close(rendered.figure)

class TestBiopythonValidation:
    """Reject invalid rendering inputs before producing a figure."""

    @pytest.mark.parametrize("field,value", [("", "TRUE"), ("  ", "TRUE"), ("vaccine_component", "")])
    def test_rejects_blank_highlight_options(self, field: str, value: str) -> None:
        """Require meaningful highlight field and value settings."""
        with pytest.raises(ValueError, match="highlight_"):
            backend.render(make_tree(), highlight_field=field, highlight_value=value)

    @pytest.mark.parametrize("color_arg", ["highlight_color", "default_color"])
    def test_rejects_invalid_color(self, color_arg: str) -> None:
        """Reject colors Matplotlib cannot interpret."""
        with pytest.raises(ValueError):
            backend.render(make_tree(), **{color_arg: "not-a-color"}) # pyright: ignore[reportArgumentType]

    def test_rejects_invalid_tree(self) -> None:
        """Use the existing tree validator before drawing."""
        invalid = Tree(root=Clade(name="ACC_A"))
        with pytest.raises((ValueError, TypeError)):
            backend.render(invalid)

