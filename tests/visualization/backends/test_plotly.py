"""
/tests/visualization/backends/test_plotly.py

Unit tests for the Plotly interactive visualization backend.

Uses synthetic Biopython trees and mocks display/export operations.
No browser window, Kaleido binary, or external data service is required.
"""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
from typing import TYPE_CHECKING, cast
from unittest.mock import Mock

import plotly.graph_objects as go
import pytest
from Bio.Phylo.BaseTree import Clade, Tree

from influenza_phylogeny.visualization.backends import plotly
from influenza_phylogeny.visualization.backends.plotly import PlotlyRenderedTree
from influenza_phylogeny.visualization.models import BaseRenderedTree

if TYPE_CHECKING:
    from influenza_phylogeny.sequences.metadata import MetadataTable


def make_tree() -> Tree:
    """Build a small tree with named tips, distances, and support."""
    return Tree(
        root=Clade(
            clades=[
                Clade(branch_length=0.1, name="ACC_A"),
                Clade(
                    branch_length=0.2,
                    confidence=95,
                    clades=[
                        Clade(branch_length=0.3, name="ACC_B"),
                        Clade(branch_length=0.4, name="ACC_C"),
                    ],
                ),
            ]
        ),
        rooted=True,
    )


def make_metadata() -> MetadataTable:
    """Provide labels and mixed-case vaccine-component flags."""
    return {
        "ACC_A": {"name": "A/Vaccine/2007", "vaccine_component": " true "},
        "ACC_B": {"name": "A/Circulating/2007", "vaccine_component": "FALSE"},
        "ACC_C": {"name": "A/Vaccine/2008", "vaccine_component": "TRUE"},
    }


def tip_traces(rendered: PlotlyRenderedTree) -> list[go.Scatter]:
    """Return all marker+text scatter traces representing terminal tips."""
    return [
        cast(go.Scatter, trace)
        for trace in rendered.figure.data
        if getattr(trace, "mode", None) == "markers+text"
    ]


def branch_traces(rendered: PlotlyRenderedTree) -> list[go.Scatter]:
    """Return all line scatter traces representing tree branches."""
    return [
        cast(go.Scatter, trace)
        for trace in rendered.figure.data
        if getattr(trace, "mode", None) == "lines"
    ]


@pytest.fixture
def mocked_rendered_tree() -> tuple[PlotlyRenderedTree, Mock]:
    """Provide a rendered-tree wrapper with a mocked Plotly Figure."""
    mock_figure = Mock(spec=go.Figure)
    rendered = PlotlyRenderedTree(figure=mock_figure)
    return rendered, mock_figure


class TestPlotlyRendering:
    """Verify coordinate layout, labels, styling, hovertext, and non-mutation."""

    def test_returns_native_figure(self) -> None:
        """Return a reusable Plotly object implementing the shared contract."""
        rendered = plotly.render(make_tree(), metadata=make_metadata())
        assert isinstance(rendered, PlotlyRenderedTree)
        assert isinstance(rendered, BaseRenderedTree)
        assert isinstance(rendered.figure, go.Figure)
        assert rendered.backend == "plotly"
        assert len(branch_traces(rendered)) >= 1
        assert len(tip_traces(rendered)) == 2

    def test_does_not_mutate_input_tree_or_metadata(self) -> None:
        """Keep source tree and metadata unchanged after preparation."""
        tree = make_tree()
        metadata = make_metadata()
        original_tree = deepcopy(tree)
        original_metadata = deepcopy(metadata)

        plotly.render(tree, metadata=metadata)

        assert tree.root.clades[0].name == original_tree.root.clades[0].name  # pyright: ignore[reportUnknownMemberType]
        assert tree.root.clades[1].confidence == original_tree.root.clades[1].confidence  # pyright: ignore[reportUnknownMemberType]
        assert metadata == original_metadata

    def test_terminal_labels_colors_and_hovertext(self) -> None:
        """Apply metadata labels, colors, and hover info to terminal traces."""
        rendered = plotly.render(make_tree(), metadata=make_metadata())
        traces_by_name = {trace.name: trace for trace in tip_traces(rendered)}

        assert set(traces_by_name) == {"Vaccine component", "Other sampled strains"}

        vac_trace = traces_by_name["Vaccine component"]
        assert vac_trace.marker.color == "#d55e00"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
        assert vac_trace.textfont.color == "#d55e00"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
        assert [text.strip() for text in vac_trace.text] == [  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]
            "A/Vaccine/2007",
            "A/Vaccine/2008",
        ]
        assert any("ACC_A" in item for item in vac_trace.hovertext)  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]
        assert any("ACC_C" in item for item in vac_trace.hovertext)  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]

        other_trace = traces_by_name["Other sampled strains"]
        assert other_trace.marker.color == "#333333"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
        assert other_trace.textfont.color == "#333333"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
        assert [text.strip() for text in other_trace.text] == ["A/Circulating/2007"]  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]
        assert any("ACC_B" in item for item in other_trace.hovertext)  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]

    def test_fallback_accession_without_metadata(self) -> None:
        """Use accession IDs and default color when metadata is unavailable."""
        rendered = plotly.render(make_tree())
        traces = tip_traces(rendered)
        assert len(traces) == 1
        trace = traces[0]

        assert {text.strip() for text in trace.text} == {"ACC_A", "ACC_B", "ACC_C"}  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]
        assert trace.marker.color == "#333333"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
        assert trace.showlegend is False

    def test_legend_omitted_without_matches(self) -> None:
        """Hide legend entries when no terminal matches the requested value."""
        rendered = plotly.render(
            make_tree(),
            metadata=make_metadata(),
            highlight_value="NEVER",
        )
        traces = tip_traces(rendered)
        assert len(traces) == 1
        assert traces[0].showlegend is False

    def test_custom_highlighting(self) -> None:
        """Forward custom highlight field, value, colors, and legend labels."""
        metadata = make_metadata()
        metadata["ACC_B"]["group"] = "control"
        rendered = plotly.render(
            make_tree(),
            metadata=metadata,
            highlight_field="group",
            highlight_value=" CONTROL ",
            highlight_color="#008000",
            default_color="#000000",
            highlight_label="Controls",
            default_label="Others",
        )
        traces_by_name = {trace.name: trace for trace in tip_traces(rendered)}

        assert set(traces_by_name) == {"Controls", "Others"}
        assert traces_by_name["Controls"].marker.color == "#008000"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
        assert traces_by_name["Others"].marker.color == "#000000"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]

    @pytest.mark.parametrize(
        ("kwargs", "message"),
        [
            ({"highlight_field": " "}, "highlight_field"),
            ({"highlight_value": " "}, "highlight_value"),
            ({"highlight_label": " "}, "highlight_label"),
            ({"default_label": " "}, "default_label"),
            ({"highlight_color": "not-a-color"}, "Invalid"),
        ],
    )
    def test_rejects_invalid_configuration(
        self, kwargs: dict[str, str], message: str
    ) -> None:
        """Reject invalid rendering options before building a figure."""
        with pytest.raises(ValueError, match=message):
            plotly.render(make_tree(), **kwargs)  # pyright: ignore[reportArgumentType]


class TestPlotlyRenderedTree:
    """Verify display and export delegation without launching a browser or Kaleido."""

    def test_display_delegates_to_show(
        self,
        mocked_rendered_tree: tuple[PlotlyRenderedTree, Mock],
    ) -> None:
        """Delegate interactive display to Figure.show()."""
        rendered, mock_figure = mocked_rendered_tree

        rendered.display()

        mock_figure.show.assert_called_once_with()

    def test_write_html_delegates_to_figure(
        self,
        mocked_rendered_tree: tuple[PlotlyRenderedTree, Mock],
        tmp_path: Path,
    ) -> None:
        """Export an HTML file through the shared write interface."""
        rendered, mock_figure = mocked_rendered_tree
        destination = tmp_path / "figures" / "tree.html"

        result = rendered.write(destination)

        assert result == destination
        assert destination.parent.is_dir()
        mock_figure.write_html.assert_called_once_with(
            str(destination),
            include_plotlyjs="cdn",
        )
        mock_figure.write_image.assert_not_called()

    @pytest.mark.parametrize("ext", ["png", "svg", "pdf"])
    def test_write_static_image_delegates_to_figure(
        self,
        mocked_rendered_tree: tuple[PlotlyRenderedTree, Mock],
        tmp_path: Path,
        ext: str,
    ) -> None:
        """Export static image formats through Figure.write_image()."""
        rendered, mock_figure = mocked_rendered_tree
        destination = tmp_path / f"tree.{ext}"

        result = rendered.write(destination)

        assert result == destination
        mock_figure.write_image.assert_called_once_with(
            str(destination),
            format=ext,
        )
        mock_figure.write_html.assert_not_called()

    def test_rejects_unsupported_format(
        self,
        mocked_rendered_tree: tuple[PlotlyRenderedTree, Mock],
        tmp_path: Path,
    ) -> None:
        """Reject unsupported export formats before invoking Plotly."""
        rendered, mock_figure = mocked_rendered_tree

        with pytest.raises(ValueError, match="Unsupported Plotly export format"):
            rendered.write(tmp_path / "tree.tiff")

        mock_figure.write_html.assert_not_called()
        mock_figure.write_image.assert_not_called()

    def test_rejects_mismatched_extension_and_format(
        self,
        mocked_rendered_tree: tuple[PlotlyRenderedTree, Mock],
        tmp_path: Path,
    ) -> None:
        """Reject format arguments that disagree with the file extension."""
        rendered, mock_figure = mocked_rendered_tree

        with pytest.raises(ValueError, match="must match"):
            rendered.write(tmp_path / "tree.png", format="html")

        mock_figure.write_html.assert_not_called()
        mock_figure.write_image.assert_not_called()

    def test_overwrite_protection(
        self,
        mocked_rendered_tree: tuple[PlotlyRenderedTree, Mock],
        tmp_path: Path,
    ) -> None:
        """Require explicit permission to overwrite existing files."""
        rendered, mock_figure = mocked_rendered_tree
        destination = tmp_path / "tree.html"
        destination.write_text("existing", encoding="utf-8")

        with pytest.raises(FileExistsError):
            rendered.write(destination)

        mock_figure.write_html.assert_not_called()

        assert rendered.write(destination, overwrite=True) == destination
        mock_figure.write_html.assert_called_once()

