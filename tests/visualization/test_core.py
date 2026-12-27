"""
Unit tests for influenza_phylogeny.visualization.core.

Verifies backend dispatch, argument forwarding, public return types,
and the absence of implicit display or file export.
"""

from collections.abc import Iterator
from pathlib import Path
from typing import cast, Literal
from unittest.mock import Mock

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest
from Bio.Phylo.BaseTree import Clade, Tree

from influenza_phylogeny.visualization import render
from influenza_phylogeny.visualization.backends import biopython
from influenza_phylogeny.visualization.backends.biopython import MatplotlibRenderedTree
from influenza_phylogeny.sequences.metadata import MetadataTable


def make_tree() -> Tree:
    """Create a valid synthetic phylogeny with stable accession names."""
    return Tree(root=Clade(clades=[
        Clade(name="ACC_A", branch_length=0.1),
        Clade(name="ACC_B", branch_length=0.2),
        Clade(name="ACC_C", branch_length=0.3),
    ]))


def make_metadata() -> MetadataTable:
    """Provide accession-keyed vaccine status for dispatch tests."""
    return {
        "ACC_A": {"vaccine_component": "TRUE"},
        "ACC_B": {"vaccine_component": "FALSE"},
        "ACC_C": {"vaccine_component": None},
    }


@pytest.fixture
def fake_backend(monkeypatch: pytest.MonkeyPatch) -> Iterator[tuple[Mock, MatplotlibRenderedTree]]:
    """Replace rendering with a spy returning a real result container."""
    fig, ax = plt.subplots()
    result = MatplotlibRenderedTree(figure=fig, axes=ax)
    spy = Mock(return_value=result)
    monkeypatch.setattr(biopython, "render", spy)
    yield spy, result
    plt.close(fig)


class TestBackendDispatch:
    """Verify public dispatch without duplicating backend rendering tests."""

    def test_default_backend(self, fake_backend: tuple[Mock, MatplotlibRenderedTree]) -> None:
        """Dispatch to Biopython when no backend is specified."""
        spy, result = fake_backend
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

    def test_explicit_backend(self, fake_backend: tuple[Mock, MatplotlibRenderedTree]) -> None:
        """Accept explicit selection of the supported backend."""
        spy, result = fake_backend
        assert render(make_tree(), backend="biopython") is result
        spy.assert_called_once()

    def test_forwards_metadata_and_styling(self, fake_backend: tuple[Mock, MatplotlibRenderedTree]) -> None:
        """Forward all user options unchanged to the backend."""
        spy, result = fake_backend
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

    def test_rejects_unknown_backend(self, fake_backend: tuple[Mock, MatplotlibRenderedTree]) -> None:
        """Reject unsupported backends before calling a renderer."""
        spy, _ = fake_backend
        with pytest.raises(ValueError, match="Unsupported visualization backend"):
            render(make_tree(), backend=cast(Literal["biopython"], "ete4"))  # pyright: ignore[reportArgumentType]
        spy.assert_not_called()

    def test_does_not_display_or_export(self, fake_backend: tuple[Mock, MatplotlibRenderedTree], monkeypatch: pytest.MonkeyPatch) -> None:
        """Return a prepared object without calling its output methods."""
        _, result = fake_backend
        display_spy = Mock()
        write_spy = Mock()
        monkeypatch.setattr(MatplotlibRenderedTree, "display", display_spy)
        monkeypatch.setattr(MatplotlibRenderedTree, "write", write_spy)
        assert render(make_tree()) is result
        display_spy.assert_not_called()
        write_spy.assert_not_called()

    def test_forwards_custom_legend_labels(
        self,
        fake_backend: tuple[Mock, MatplotlibRenderedTree],
    ) -> None:
        """Forward custom legend descriptions to the selected backend."""
        spy, result = fake_backend

        actual = render(
            make_tree(),
            highlight_label="Vaccine strains",
            default_label="Circulating strains",
        )

        assert actual is result

        assert spy.call_args.kwargs["highlight_label"] == "Vaccine strains"
        assert spy.call_args.kwargs["default_label"] == "Circulating strains"


class TestPublicPipeline:
    """Exercise the actual public renderer and reusable result object."""

    def test_render_customize_and_export(self, tmp_path: Path) -> None:
        """Render a metadata-styled tree, edit its axes, and write SVG."""
        rendered = render(make_tree(), metadata=make_metadata())
        try:
            assert isinstance(rendered, MatplotlibRenderedTree)
            assert rendered.axes.figure is rendered.figure
            rendered.axes.set_title("Influenza vaccine components") # pyright: ignore[reportUnknownMemberType]
            assert rendered.axes.get_title() == "Influenza vaccine components"
            destination = tmp_path / "ha_tree.svg"
            assert rendered.write(destination) == destination
            assert destination.is_file()
            assert destination.stat().st_size > 0
        finally:
            plt.close(rendered.figure)

