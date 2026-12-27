"""
Unit tests for influenza_phylogeny.visualization.models.

Verifies the rendered-tree contract, native Matplotlib access,
display behavior, and protected image export.
"""

from collections.abc import Iterator
from pathlib import Path
from unittest.mock import Mock

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from influenza_phylogeny.visualization.backends.biopython import MatplotlibRenderedTree
from influenza_phylogeny.visualization.models import BaseRenderedTree


@pytest.fixture
def rendered() -> Iterator[MatplotlibRenderedTree]:
    """Provide a Matplotlib visualization and close it after testing."""
    fig, ax = plt.subplots()
    result = MatplotlibRenderedTree(figure=fig, axes=ax)
    yield result
    plt.close(fig)


class TestRenderedTreeContract:
    """Verify the abstract interface and native backend objects."""

    def test_base_class_is_abstract(self) -> None:
        """Prevent incomplete visualization classes from being instantiated."""
        with pytest.raises(TypeError):
            BaseRenderedTree()  # pyright: ignore[reportAbstractUsage]

    def test_exposes_native_figure_and_axes(self, rendered: MatplotlibRenderedTree) -> None:
        """Allow users to customize the underlying Matplotlib objects."""
        assert isinstance(rendered.figure, Figure)
        assert isinstance(rendered.axes, Axes)
        assert rendered.axes.figure is rendered.figure
        assert rendered.backend == "biopython"
        rendered.axes.set_title("Custom influenza phylogeny") # pyright: ignore[reportUnknownMemberType]
        assert rendered.axes.get_title() == "Custom influenza phylogeny"

    def test_container_is_frozen(self, rendered: MatplotlibRenderedTree) -> None:
        """Prevent replacing the figure reference while allowing figure edits."""
        from dataclasses import FrozenInstanceError
        with pytest.raises(FrozenInstanceError):
            rendered.figure = rendered.figure  # pyright: ignore[reportAttributeAccessIssue]


class TestImageExport:
    """Verify file output and overwrite protection."""

    @pytest.mark.parametrize("extension", ["svg", "png", "pdf"])
    def test_write_supported_formats(
        self, rendered: MatplotlibRenderedTree, tmp_path: Path, extension: str
    ) -> None:
        """Write nonempty files using the extension-inferred format."""
        destination = tmp_path / "nested" / f"tree.{extension}"
        assert rendered.write(destination) == destination
        assert destination.is_file()
        assert destination.stat().st_size > 0

    def test_explicit_format(self, rendered: MatplotlibRenderedTree, tmp_path: Path) -> None:
        """Allow explicit format selection independently of the extension."""
        destination = tmp_path / "tree.output"
        rendered.write(destination, format="svg")
        assert destination.read_text(encoding="utf-8").lstrip().startswith("<?xml")

    def test_existing_file_is_protected(
        self, rendered: MatplotlibRenderedTree, tmp_path: Path
    ) -> None:
        """Refuse to replace existing output unless explicitly authorized."""
        destination = tmp_path / "tree.svg"
        destination.write_text("original", encoding="utf-8")
        with pytest.raises(FileExistsError, match="overwrite=True"):
            rendered.write(destination)
        assert destination.read_text(encoding="utf-8") == "original"
        assert rendered.write(destination, overwrite=True) == destination
        assert destination.stat().st_size > len("original")

    def test_directory_destination(self, rendered: MatplotlibRenderedTree, tmp_path: Path) -> None:
        """Reject an existing directory as an output file."""
        with pytest.raises(IsADirectoryError):
            rendered.write(tmp_path)

    def test_invalid_format(self, rendered: MatplotlibRenderedTree, tmp_path: Path) -> None:
        """Propagate backend errors for unsupported export formats."""
        with pytest.raises(ValueError):
            rendered.write(tmp_path / "tree.invalid", format="not_a_format")


class TestDisplay:
    """Verify notebook and non-notebook display dispatch."""

    def test_notebook_display(self, rendered: MatplotlibRenderedTree, monkeypatch: pytest.MonkeyPatch) -> None:
        """Display the specific figure when an IPython shell is active."""
        ipython = pytest.importorskip("IPython")
        display_module = pytest.importorskip("IPython.display")
        show = Mock()
        monkeypatch.setattr(ipython, "get_ipython", lambda: object())
        monkeypatch.setattr(display_module, "display", show)
        rendered.display()
        show.assert_called_once_with(rendered.figure)

    def test_non_notebook_display(self, rendered: MatplotlibRenderedTree, monkeypatch: pytest.MonkeyPatch) -> None:
        """Use pyplot when no IPython shell is present."""
        ipython = pytest.importorskip("IPython")
        monkeypatch.setattr(ipython, "get_ipython", lambda: None)
        show = Mock()
        monkeypatch.setattr(plt, "show", show)
        rendered.display()
        show.assert_called_once_with()

