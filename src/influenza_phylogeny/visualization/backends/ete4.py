"""
/visualization/backends/ete4.py

ETE4 Smartview visualization backend and rendered tree class.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, ClassVar, Iterator, cast
from collections.abc import Generator
import threading
from contextlib import contextmanager

from matplotlib.colors import to_hex

from influenza_phylogeny.phylogeny.validation import validate_tree
from influenza_phylogeny.visualization.models import BaseRenderedTree

if TYPE_CHECKING:
    from Bio.Phylo.BaseTree import Clade, Tree
    from influenza_phylogeny.sequences.metadata import MetadataTable
    from ete4 import Tree as EteTree
    from ete4.smartview import Layout

@dataclass(frozen=True)
class Ete4RenderedTree(BaseRenderedTree):
    """Prepared ETE4 Smartview tree and its reusable drawing layouts."""

    tree: EteTree
    layouts: tuple[Layout, ...]

    backend: ClassVar[str] = "ete4"

    def display(self) -> None:
        """Launch the interactive browser-based Smartview explorer."""
        from ete4 import Tree as EteTree # pyright: ignore[reportUnusedImport]

        ete_tree = cast(EteTree, self.tree) # pyright: ignore[reportUnnecessaryCast]
        ete_tree.explore(layouts=list(self.layouts))  # pyright: ignore[reportUnknownMemberType, reportUnknownArgumentType]

    def _write_file(
        self,
        destination: Path,
        *,
        format: str | None,
    ) -> None:
        """Export a PNG screenshot using ETE4 Smartview."""

        if destination.suffix.lower() != ".png":
            raise ValueError(
                "ETE4 Smartview export currently supports PNG only. "
                "Use a .png destination."
            )

        if format is not None and format.lower().lstrip(".") != "png":
            raise ValueError(
                "ETE4 Smartview export requires format='png'."
            )

        self.tree.render_sm(
            str(destination),
            layouts=list(self.layouts),
            w=1400,
            h=800
        )


@contextmanager
def suppress_ete4_socket_teardown() -> Generator[None]:
    """Ignore Windows WinError 10038 from ete4's closing HTTP server thread."""
    original_hook = threading.excepthook

    def hook(args: threading.ExceptHookArgs) -> None:
        is_socket_close_race = (
            isinstance(args.exc_value, OSError)
            and getattr(args.exc_value, "winerror", None) == 10038
            and args.thread is not None
            and "serve_forever" in args.thread.name
        )
        if is_socket_close_race:
            return
        original_hook(args)

    threading.excepthook = hook
    try:
        yield
    finally:
        threading.excepthook = original_hook


def _convert_clade(clade: Clade) -> EteTree:
    """Copy Biopython topology, names, distances, and support into ETE4."""
    from ete4 import Tree as EteTree # pyright: ignore[reportMissingTypeStubs]

    node = EteTree()
    if clade.name is not None: # pyright: ignore[reportUnknownMemberType]
        node.name = clade.name # pyright: ignore[reportUnknownMemberType]
    if clade.branch_length is not None: # pyright: ignore[reportUnknownMemberType]
        node.dist = float(clade.branch_length) # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
    if clade.confidence is not None: # pyright: ignore[reportUnknownMemberType]
        node.support = float(clade.confidence) # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]

    for child in clade.clades: # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
        node.add_child( _convert_clade(child)) # pyright: ignore[reportUnknownArgumentType]
    return node


def _build_layout(
    *,
    metadata: MetadataTable | None,
    highlight_field: str,
    highlight_value: str,
    highlight_color: str,
    default_color: str,
    highlight_label: str,
    default_label: str,
    show_legend: bool,
) -> Layout:
    """Construct a Smartview layout with terminal labels and color coding."""
    from ete4.smartview import Layout, LegendFace, TextFace

    target = highlight_value.strip().upper()

    def draw_node(
        node: object,
        collapsed: tuple[object, ...],
    ) -> Iterator[object]:
        """Style terminal branches and display strain names."""

        from ete4 import Tree as EteTree # pyright: ignore[reportUnusedImport]

        del collapsed

        leaf = cast(EteTree, node)

        # Suppress Smartview's default blue node markers.
        yield {
            "dot": {
                "shape": "none",
            }
        }

        if not leaf.is_leaf:
            return

        accession = leaf.name

        if not isinstance(accession, str): # pyright: ignore[reportUnnecessaryIsInstance]
            return

        fields = (
            metadata.get(accession, {})
            if metadata is not None
            else {}
        )

        raw_name = fields.get("name")

        label = (
            raw_name
            if raw_name and raw_name.strip()
            else accession
        )

        raw_value = fields.get(highlight_field)

        selected = (
            raw_value is not None
            and raw_value.strip().upper() == target
        )

        color = (
            highlight_color
            if selected
            else default_color
        )

        yield TextFace(
            label,
            fs_max=14,
            style={"fill": color},
            position="right",
            column=0,
        )

        yield {
            "hz-line": {
                "stroke": color,
                "strokeWidth": "2px",
            }
        }

    def draw_tree(tree: object) -> Iterator[object]:
        del tree
        if show_legend:
            yield LegendFace(
                "Strain classification",
                variable="discrete",
                colormap={
                    highlight_label: highlight_color,
                    default_label: default_color,
                },
            )

    return Layout(
        name="Influenza strain annotations",
        draw_node=draw_node,
        draw_tree=draw_tree,
    )


def render(
    tree: Tree,
    *,
    metadata: MetadataTable | None = None,
    highlight_field: str = "vaccine_component",
    highlight_value: str = "TRUE",
    highlight_color: str = "#D55E00",
    default_color: str = "#333333",
    highlight_label: str | None = None,
    default_label: str = "Other sampled strains",
) -> Ete4RenderedTree:
    """Prepare an ETE4 Smartview tree without displaying or saving it.

    Terminal labels use metadata ``name`` where available, falling back to
    accession IDs. Only terminal branches are classified/highlighted.
    The input Biopython tree and metadata are not modified.
    """
    validate_tree(tree)

    if not highlight_field or not highlight_field.strip():
        raise ValueError("highlight_field must be a nonempty string.")
    if not highlight_value or not highlight_value.strip():
        raise ValueError("highlight_value must be a nonempty string.")

    highlight_color = to_hex(highlight_color)
    default_color = to_hex(default_color)

    if highlight_label is None:
        highlight_label = (
            "Vaccine component"
            if highlight_field == "vaccine_component"
            else highlight_field.replace("_", " ").title()
        )
    if not highlight_label.strip():
        raise ValueError("highlight_label must be a nonempty string.")
    if not default_label.strip():
        raise ValueError("default_label must be a nonempty string.")

    selected_count = 0
    if metadata is not None:
        for tip in tree.get_terminals(): # pyright: ignore[reportUnknownVariableType]
            accession = tip.name # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
            if accession is None:
                continue
            value = metadata.get(accession, {}).get(highlight_field) # pyright: ignore[reportUnknownArgumentType]
            if value is not None and value.strip().upper() == highlight_value.strip().upper():
                selected_count += 1

    ete_tree = _convert_clade(tree.root) # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
    layout = _build_layout(
        metadata=metadata,
        highlight_field=highlight_field,
        highlight_value=highlight_value,
        highlight_color=highlight_color,
        default_color=default_color,
        highlight_label=highlight_label,
        default_label=default_label,
        show_legend=metadata is not None and selected_count > 0,
    )
    #from ete4 import Tree as EteTree
    #return Ete4RenderedTree(tree=cast(EteTree,ete_tree), layouts=(cast(Layout,layout),))
    return Ete4RenderedTree(tree=ete_tree, layouts=(layout,))
