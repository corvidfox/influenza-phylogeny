"""
Unit tests for influenza_phylogeny.visualization.core.

Verifies backend dispatch, argument forwarding, public return types,
and the absence of implicit display or file export.
"""

from collections.abc import Iterator
from pathlib import Path
from typing import Literal, cast
from unittest.mock import Mock

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import plotly.graph_objects as go
import pytest
from Bio.Phylo.BaseTree import Clade, Tree
from ete4 import Tree as EteTree

from influenza_phylogeny.sequences.metadata import MetadataTable
from influenza_phylogeny.visualization import render
from influenza_phylogeny.visualization.backends import (
    biopython,
    ete4,
    plotly,
)
from influenza_phylogeny.visualization.backends.biopython import (
    MatplotlibRenderedTree,
)
from influenza_phylogeny.visualization.backends.ete4 import Ete4RenderedTree
from influenza_phylogeny.visualization.backends.plotly import PlotlyRenderedTree


def make_tree() -> Tree:
    """Create a valid synthetic phylogeny with stable accession names."""
    return Tree(
        root=Clade(
            clades=[
                Clade(name="ACC_A", branch_length=0.1),
                Clade(name="ACC_B", branch_length=0.2),
                Clade(name="ACC_C", branch_length=0.3),
            ]
        )
    )


def make_metadata() -> MetadataTable:
    """Provide accession-keyed vaccine status for dispatch tests."""
    return {
        "ACC_A": {"vaccine_component": "TRUE"},
        "ACC_B": {"vaccine_component": "FALSE"},
        "ACC_C": {"vaccine_component": None},
    }


@pytest.fixture
def fake_biopython_backend(
    monkeypatch: pytest.MonkeyPatch,
) -> Iterator[tuple[Mock, MatplotlibRenderedTree]]:
    """Replace Biopython rendering with a spy returning a real result container."""
    fig, ax = plt.subplots()
    result = MatplotlibRenderedTree(figure=fig, axes=ax)
    spy = Mock(return_value=result)
    monkeypatch.setattr(biopython, "render", spy)
    yield spy, result
    plt.close(fig)


@pytest.fixture
def fake_ete4_backend(
    monkeypatch: pytest.MonkeyPatch,
) -> tuple[Mock, Ete4RenderedTree]:
    """Replace ETE4 rendering with a spy returning a real result container."""
    mock_tree = Mock()
    result = Ete4RenderedTree(tree=cast(EteTree, mock_tree), layouts=())
    spy = Mock(return_value=result)
    monkeypatch.setattr(ete4, "render", spy)
    return spy, result


@pytest.fixture
def fake_plotly_backend(
    monkeypatch: pytest.MonkeyPatch,
) -> tuple[Mock, PlotlyRenderedTree]:
    """Replace Plotly rendering with a spy returning a real result container."""
    mock_figure = Mock(spec=go.Figure)
    result = PlotlyRenderedTree(figure=mock_figure)
    spy = Mock(return_value=result)
    monkeypatch.setattr(plotly, "render", spy)
    return spy, result


class TestBackendDispatch:
    """Verify public dispatch without duplicating backend rendering tests."""

    def test_default_backend(
        self,
        fake_biopython_backend: tuple[Mock, MatplotlibRenderedTree],
    ) -> None:
        """Dispatch to Biopython when no backend is specified."""
        spy, result = fake_biopython_backend
        tree = make_tree()
        assert render(tree) is result
        spy.assert_called_once_with(
            tree,
            metadata=None,
            highlight_field="vaccine_component",
            highlight_value="TRUE",
            highlight_color="#D55E00",
            default_color="#333333",
            highlight_label=None,
            default_label="Other sampled strains",
        )

    def test_rejects_unknown_backend(
        self,
        fake_biopython_backend: tuple[Mock, MatplotlibRenderedTree],
        fake_ete4_backend: tuple[Mock, Ete4RenderedTree],
        fake_plotly_backend: tuple[Mock, PlotlyRenderedTree],
    ) -> None:
        """Reject unsupported backends before calling any renderer."""
        bio_spy, _ = fake_biopython_backend
        ete4_spy, _ = fake_ete4_backend
        plotly_spy, _ = fake_plotly_backend
        with pytest.raises(ValueError, match="Unsupported visualization backend"):
            render(make_tree(), backend=cast(Literal["biopython"], "graphviz"))  # pyright: ignore[reportArgumentType]
        bio_spy.assert_not_called()
        ete4_spy.assert_not_called()
        plotly_spy.assert_not_called()

    def test_explicit_biopython_backend(
        self,
        fake_biopython_backend: tuple[Mock, MatplotlibRenderedTree],
    ) -> None:
        """Accept explicit selection of the biopython backend."""
        spy, result = fake_biopython_backend
        assert render(make_tree(), backend="biopython") is result
        spy.assert_called_once()

    def test_explicit_ete4_backend(
        self,
        fake_ete4_backend: tuple[Mock, Ete4RenderedTree],
    ) -> None:
        """Accept explicit selection of the ETE4 backend."""
        spy, result = fake_ete4_backend
        tree = make_tree()
        assert render(tree, backend="ete4") is result
        spy.assert_called_once_with(
            tree,
            metadata=None,
            highlight_field="vaccine_component",
            highlight_value="TRUE",
            highlight_color="#D55E00",
            default_color="#333333",
            highlight_label=None,
            default_label="Other sampled strains",
        )

    def test_explicit_plotly_backend(
        self,
        fake_plotly_backend: tuple[Mock, PlotlyRenderedTree],
    ) -> None:
        """Accept explicit selection of the Plotly backend."""
        spy, result = fake_plotly_backend
        tree = make_tree()
        assert render(tree, backend="plotly") is result
        spy.assert_called_once_with(
            tree,
            metadata=None,
            highlight_field="vaccine_component",
            highlight_value="TRUE",
            highlight_color="#D55E00",
            default_color="#333333",
            highlight_label=None,
            default_label="Other sampled strains",
        )


class TestDispatchBiopythonBackend:
    """Verify public biopython dispatch without duplicating backend rendering tests."""

    def test_biopython_forwards_metadata_and_styling_to_matplotlib(
        self,
        fake_biopython_backend: tuple[Mock, MatplotlibRenderedTree],
    ) -> None:
        """Forward all user options unchanged to the Biopython Matplotlib backend."""
        spy, result = fake_biopython_backend
        tree = make_tree()
        metadata = make_metadata()
        actual = render(
            tree,
            metadata=metadata,
            backend="biopython",
            highlight_field="vaccine_component",
            highlight_value="true",
            highlight_color="red",
            default_color="black",
            highlight_label=None,
            default_label="Other sampled strains",
        )
        assert actual is result
        spy.assert_called_once_with(
            tree,
            metadata=metadata,
            highlight_field="vaccine_component",
            highlight_value="true",
            highlight_color="red",
            default_color="black",
            highlight_label=None,
            default_label="Other sampled strains",
        )
        assert spy.call_args.kwargs["metadata"] is metadata

    def test_biopython_does_not_display_or_export(
        self,
        fake_biopython_backend: tuple[Mock, MatplotlibRenderedTree],
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        """Return a prepared object without calling its output methods."""
        _, result = fake_biopython_backend
        display_spy = Mock()
        write_spy = Mock()
        monkeypatch.setattr(MatplotlibRenderedTree, "display", display_spy)
        monkeypatch.setattr(MatplotlibRenderedTree, "write", write_spy)
        assert render(make_tree()) is result
        display_spy.assert_not_called()
        write_spy.assert_not_called()

    def test_biopython_forwards_custom_legend_labels(
        self,
        fake_biopython_backend: tuple[Mock, MatplotlibRenderedTree],
    ) -> None:
        """Forward custom legend descriptions to the selected backend."""
        spy, result = fake_biopython_backend

        actual = render(
            make_tree(),
            highlight_label="Vaccine strains",
            default_label="Circulating strains",
        )

        assert actual is result
        assert spy.call_args.kwargs["highlight_label"] == "Vaccine strains"
        assert spy.call_args.kwargs["default_label"] == "Circulating strains"


class TestDispatchEte4Backend:
    """Verify public ete4 dispatch without duplicating backend rendering tests."""

    def test_forwards_metadata_and_styling_to_ete4(
        self,
        fake_ete4_backend: tuple[Mock, Ete4RenderedTree],
    ) -> None:
        """Forward all user options unchanged to the ETE4 backend."""
        spy, result = fake_ete4_backend
        tree = make_tree()
        metadata = make_metadata()
        actual = render(
            tree,
            metadata=metadata,
            backend="ete4",
            highlight_field="vaccine_component",
            highlight_value="true",
            highlight_color="red",
            default_color="black",
            highlight_label="Vaccine strains",
            default_label="Circulating strains",
        )
        assert actual is result
        spy.assert_called_once_with(
            tree,
            metadata=metadata,
            highlight_field="vaccine_component",
            highlight_value="true",
            highlight_color="red",
            default_color="black",
            highlight_label="Vaccine strains",
            default_label="Circulating strains",
        )
        assert spy.call_args.kwargs["metadata"] is metadata

    def test_ete4_does_not_display_or_export(
        self,
        fake_ete4_backend: tuple[Mock, Ete4RenderedTree],
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        """Return a prepared ETE4 object without calling its output methods."""
        _, result = fake_ete4_backend
        display_spy = Mock()
        write_spy = Mock()
        monkeypatch.setattr(Ete4RenderedTree, "display", display_spy)
        monkeypatch.setattr(Ete4RenderedTree, "write", write_spy)
        assert render(make_tree(), backend="ete4") is result
        display_spy.assert_not_called()
        write_spy.assert_not_called()


class TestDispatchPlotlyBackend:
    """Verify public plotly dispatch without duplicating backend rendering tests."""

    def test_forwards_metadata_and_styling_to_plotly(
        self,
        fake_plotly_backend: tuple[Mock, PlotlyRenderedTree],
    ) -> None:
        """Forward all user options unchanged to the Plotly backend."""
        spy, result = fake_plotly_backend
        tree = make_tree()
        metadata = make_metadata()
        actual = render(
            tree,
            metadata=metadata,
            backend="plotly",
            highlight_field="vaccine_component",
            highlight_value="true",
            highlight_color="red",
            default_color="black",
            highlight_label="Vaccine strains",
            default_label="Circulating strains",
        )
        assert actual is result
        spy.assert_called_once_with(
            tree,
            metadata=metadata,
            highlight_field="vaccine_component",
            highlight_value="true",
            highlight_color="red",
            default_color="black",
            highlight_label="Vaccine strains",
            default_label="Circulating strains",
        )
        assert spy.call_args.kwargs["metadata"] is metadata

    def test_plotly_does_not_display_or_export(
        self,
        fake_plotly_backend: tuple[Mock, PlotlyRenderedTree],
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        """Return a prepared Plotly object without calling its output methods."""
        _, result = fake_plotly_backend
        display_spy = Mock()
        write_spy = Mock()
        monkeypatch.setattr(PlotlyRenderedTree, "display", display_spy)
        monkeypatch.setattr(PlotlyRenderedTree, "write", write_spy)
        assert render(make_tree(), backend="plotly") is result
        display_spy.assert_not_called()
        write_spy.assert_not_called()


class TestPublicPipeline:
    """Exercise the actual public renderer and reusable result object."""

    def test_biopython_render_customize_and_export(self, tmp_path: Path) -> None:
        """Render a metadata-styled tree, edit its axes, and write SVG."""
        rendered = render(make_tree(), metadata=make_metadata())
        try:
            assert isinstance(rendered, MatplotlibRenderedTree)
            assert rendered.axes.figure is rendered.figure
            rendered.axes.set_title("Influenza vaccine components")  # pyright: ignore[reportUnknownMemberType]
            assert rendered.axes.get_title() == "Influenza vaccine components"
            destination = tmp_path / "ha_tree.svg"
            assert rendered.write(destination) == destination
            assert destination.is_file()
            assert destination.stat().st_size > 0
        finally:
            plt.close(rendered.figure)

    def test_render_ete4_returns_prepared_tree(self) -> None:
        """Render a metadata-styled tree via ETE4 without launching Selenium."""
        rendered = render(make_tree(), metadata=make_metadata(), backend="ete4")
        assert isinstance(rendered, Ete4RenderedTree)
        assert isinstance(rendered.tree, EteTree)
        assert len(rendered.layouts) == 1
        assert {leaf.name for leaf in rendered.tree.leaves()} == {
            "ACC_A",
            "ACC_B",
            "ACC_C",
        }

    def test_plotly_render_customize_and_export(self, tmp_path: Path) -> None:
        """Render a metadata-styled tree via Plotly, edit layout, and write HTML."""
        rendered = render(make_tree(), metadata=make_metadata(), backend="plotly")
        assert isinstance(rendered, PlotlyRenderedTree)
        assert isinstance(rendered.figure, go.Figure)
        rendered.figure.update_layout(title="Influenza vaccine components")
        assert rendered.figure.layout.title.text == "Influenza vaccine components"
        destination = tmp_path / "ha_tree.html"
        assert rendered.write(destination) == destination
        assert destination.is_file()
        assert destination.stat().st_size > 0

        