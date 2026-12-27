"""
/visualization/backends/biopython.py

Biopython visualization backend and rendered tree class.
"""

from __future__ import annotations

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
from typing import TYPE_CHECKING, ClassVar

from Bio import Phylo
from matplotlib import pyplot as plt
from matplotlib.colors import to_hex
from matplotlib.lines import Line2D

from influenza_phylogeny.phylogeny.validation import validate_tree
from influenza_phylogeny.visualization.models import BaseRenderedTree

if TYPE_CHECKING:
    from Bio.Phylo.BaseTree import Tree, Clade
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from influenza_phylogeny.sequences.metadata import MetadataTable


@dataclass(frozen=True)
class MatplotlibRenderedTree(BaseRenderedTree):
    """Phylogenetic visualization backed by Matplotlib."""

    figure: Figure
    axes: Axes

    backend: ClassVar[str] = "biopython"

    def display(self) -> None:
        try:
            from IPython import get_ipython
            from IPython.display import display as ipy_display # pyright: ignore[reportUnknownVariableType]

            if get_ipython() is not None:
                ipy_display(self.figure)
                return
        except ImportError:
            pass

        import matplotlib.pyplot as plt
        plt.show() # pyright: ignore[reportUnknownMemberType]

    def _write_file(self, destination: Path, *, format: str | None) -> None:
        self.figure.savefig(destination, format=format, bbox_inches="tight") # pyright: ignore[reportUnknownMemberType]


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
) -> MatplotlibRenderedTree:
    """Render a Biopython phylogeny using Matplotlib.

    Parameters
    ----------
    tree : Tree
        Biopython phylogenetic tree to visualize.
    metadata : MetadataTable | None, optional
        Accession-keyed metadata used to identify highlighted terminals.
    highlight_field : str, default "vaccine_component"
        Metadata field used to select highlighted terminals.
    highlight_value : str, default "TRUE"
        Value identifying terminals to highlight, compared without regard
        to case or surrounding whitespace.
    highlight_color : str, default "#D55E00"
        Color assigned to highlighted terminal branches and labels.
    default_color : str, default "#333333"
        Color assigned to other branches and labels.

    Returns
    -------
    MatplotlibRenderedTree
        Prepared visualization containing the native Matplotlib figure
        and axes.

    Notes
    -----
    Styling is applied to a deep copy of the input tree. The original
    tree and metadata are not modified.

    Only terminal branches are highlighted. Internal branches are not
    classified according to their descendant vaccine-component status.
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

    styled_tree = deepcopy(tree)

    def label_func(clade: Clade) -> str | None:
        """Display strain names for terminals and hide internal node labels."""
        if not clade.is_terminal():
            return None

        accession = clade.name # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]

        if accession is None:
            return None

        if metadata is not None:
            fields = metadata.get(accession, {}) # pyright: ignore[reportUnknownArgumentType]
            name = fields.get("name")

            if name and name.strip():
                return name

        return accession # pyright: ignore[reportUnknownVariableType]

    highlighted: set[str] = set()

    if metadata is not None:
        for terminal in styled_tree.get_terminals(): # pyright: ignore[reportUnknownVariableType]
            accession = terminal.name # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]

            if accession is None:
                continue

            fields = metadata.get(accession, {}) # pyright: ignore[reportUnknownArgumentType]
            value = fields.get(highlight_field)

            if (
                value is not None
                and value.strip().upper()
                == highlight_value.strip().upper()
            ):
                highlighted.add(accession) # pyright: ignore[reportUnknownArgumentType]

    # Apply default styling to every branch.
    for clade in styled_tree.find_clades(): # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
        clade.color = default_color

    # Highlight only the branches leading directly to selected terminals.
    for terminal in styled_tree.get_terminals(): # pyright: ignore[reportUnknownVariableType]
        if terminal.name in highlighted: # pyright: ignore[reportUnknownMemberType]
            terminal.color = highlight_color

    label_color_map: dict[str, str] = {}

    for terminal in styled_tree.get_terminals(): # pyright: ignore[reportUnknownVariableType]
        label = label_func(terminal) # pyright: ignore[reportUnknownArgumentType]

        if label is None:
            continue

        label_color_map[label] = (
            highlight_color
            if terminal.name in highlighted # pyright: ignore[reportUnknownMemberType]
            else default_color
        )


    def label_colors(label: str) -> str:
        """Return the color associated with a displayed terminal label."""
        return label_color_map.get(label, default_color)

    fig, ax = plt.subplots(figsize=(12, 6))

    try:
        Phylo.draw( # pyright: ignore[reportUnknownMemberType, reportPrivateImportUsage]
            styled_tree,
            axes=ax,
            do_show=False,
            label_func=label_func, # pyright: ignore[reportArgumentType]
            label_colors=label_colors,
        )

        if metadata is not None and highlighted:
            legend_handles = [
                Line2D(
                    [0],
                    [0],
                    color=highlight_color,
                    linewidth=2,
                    label=highlight_label,
                ),
                Line2D(
                    [0],
                    [0],
                    color=default_color,
                    linewidth=2,
                    label=default_label,
                ),
            ]

            ax.legend( # pyright: ignore[reportUnknownMemberType]
                handles=legend_handles,
                loc="upper left",
                frameon=False,
            )

        fig.tight_layout()

    except Exception:
        plt.close(fig)
        raise

    plt.close(fig)
    
    return MatplotlibRenderedTree(
        figure=fig,
        axes=ax,
    )


