"""
/visualization/core.py

Public interface for phylogenetic tree visualization.

Dispatches rendering to the selected backend while preserving access
to backend-specific visualization objects.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal, TypeAlias, overload

from influenza_phylogeny.visualization.models import BaseRenderedTree
from influenza_phylogeny.visualization.backends import biopython
from influenza_phylogeny.visualization.backends.biopython import (
    MatplotlibRenderedTree,
)


if TYPE_CHECKING:
    from Bio.Phylo.BaseTree import Tree

    from influenza_phylogeny.sequences.metadata import MetadataTable


VisualizationBackend: TypeAlias = Literal["biopython"]


@overload
def render( # pyright: ignore[reportInconsistentOverload] (TEMPORARY)
    tree: Tree,
    *,
    metadata: MetadataTable | None = ...,
    backend: Literal["biopython"] = ...,
    highlight_field: str = ...,
    highlight_value: str = ...,
    highlight_color: str = ...,
    default_color: str = ...,
    highlight_label: str | None = ...,
    default_label: str = ...,
) -> MatplotlibRenderedTree:
    ...


def render(
    tree: Tree,
    *,
    metadata: MetadataTable | None = None,
    backend: VisualizationBackend = "biopython",
    highlight_field: str = "vaccine_component",
    highlight_value: str = "TRUE",
    highlight_color: str = "#D55E00",
    default_color: str = "#333333",
    highlight_label: str | None = None,
    default_label: str = "Other sampled strains",
) -> BaseRenderedTree:
    """Render a phylogenetic tree using the selected visualization backend.

    Parameters
    ----------
    tree : Tree
        Biopython phylogenetic tree to visualize.
    metadata : MetadataTable | None, optional
        Accession-keyed metadata used for terminal highlighting.
    backend : {"biopython"}, default "biopython"
        Visualization backend to use.
    highlight_field : str, default "vaccine_component"
        Metadata field used to select highlighted terminals.
    highlight_value : str, default "TRUE"
        Metadata value identifying terminals to highlight.
    highlight_color : str, default "#D55E00"
        Color applied to highlighted terminal branches and labels.
    default_color : str, default "#333333"
        Color applied to other branches and labels.

    Returns
    -------
    MatplotlibRenderedTree
        Matplotlib-backed visualization containing the native figure
        and axes, with display and export methods.

    Raises
    ------
    ValueError
        If the requested visualization backend is unsupported.

    Notes
    -----
    Rendering does not automatically display or save the visualization.
    The caller controls those operations through the returned object.

    The original phylogenetic tree and metadata are not modified.
    """
    match backend:
        case "biopython":
            return biopython.render(
                tree,
                metadata=metadata,
                highlight_field=highlight_field,
                highlight_value=highlight_value,
                highlight_color=highlight_color,
                default_color=default_color,
                highlight_label=highlight_label,
                default_label=default_label,
            )
        case _: 
            raise ValueError(
                f"Unsupported visualization backend: {backend!r}."
            )