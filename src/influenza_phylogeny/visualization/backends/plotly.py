"""
/visualization/backends/plotly.py

Plotly interactive visualization backend and rendered tree class.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, ClassVar, cast

import plotly.graph_objects as go
from matplotlib.colors import to_hex

from influenza_phylogeny.phylogeny.validation import validate_tree
from influenza_phylogeny.visualization.models import BaseRenderedTree

if TYPE_CHECKING:
    from Bio.Phylo.BaseTree import Clade, Tree
    from influenza_phylogeny.sequences.metadata import MetadataTable


_SUPPORTED_FORMATS = {"html", "png", "svg", "pdf"}


@dataclass(frozen=True)
class PlotlyRenderedTree(BaseRenderedTree):
    """Prepared Plotly phylogenetic tree figure with display and export methods."""

    figure: go.Figure

    backend: ClassVar[str] = "plotly"

    def display(self) -> None:
        """Display the interactive Plotly figure."""
        self.figure.show()

    def _write_file(
        self,
        destination: Path,
        *,
        format: str | None,
    ) -> None:
        """Export the figure as interactive HTML or a static image (via kaleido)."""
        ext = destination.suffix.lower().lstrip(".")
        fmt = format.lower().lstrip(".") if format is not None else ext

        if fmt not in _SUPPORTED_FORMATS:
            raise ValueError(
                f"Unsupported Plotly export format: {fmt!r}. "
                f"Supported formats: {sorted(_SUPPORTED_FORMATS)}."
            )
        if ext and ext != fmt:
            raise ValueError(
                f"Plotly export format ({fmt!r}) must match "
                f"destination extension ({destination.suffix!r})."
            )

        if fmt == "html":
            self.figure.write_html(cast(Path,str(destination)), include_plotlyjs="cdn")
        else:
            # Requires kaleido installed for static image export.
            self.figure.write_image(cast(Path,str(destination)), format=fmt)


@dataclass
class _TipGroup:
    x: list[float] = field(default_factory=lambda: [])
    y: list[float] = field(default_factory=lambda: [])
    text: list[str] = field(default_factory=lambda: [])
    hover: list[str] = field(default_factory=lambda: [])


def _compute_coordinates(
    tree: Tree,
) -> tuple[dict[Clade, float], dict[Clade, float]]:
    """Compute rectangular phylogram (x, y) coordinates for every clade."""
    terminals: list[Clade] = list(tree.get_terminals())  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
    y_coords: dict[Clade, float] = {
        tip: float(idx) for idx, tip in enumerate(reversed(terminals))
    }

    def assign_y(clade: Clade) -> float:
        if clade in y_coords:
            return y_coords[clade]
        child_ys = [assign_y(child) for child in clade.clades]  # pyright: ignore[reportUnknownArgumentType, reportUnknownVariableType, reportUnknownMemberType]
        y_coords[clade] = sum(child_ys) / len(child_ys)
        return y_coords[clade]

    x_coords: dict[Clade, float] = {}

    def assign_x(clade: Clade, current_x: float) -> None:
        length = float(clade.branch_length) if clade.branch_length is not None else 0.0  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
        x = current_x + length
        x_coords[clade] = x
        for child in clade.clades:  # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
            assign_x(child, x) # pyright: ignore[reportUnknownArgumentType]

    assign_y(tree.root)  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
    assign_x(tree.root, 0.0)  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
    return x_coords, y_coords


def _build_hover_text(
    accession: str,
    label: str,
    fields: dict[str, str | None],
    branch_length: float | None,
) -> str:
    """Build an informative HTML hover tooltip for a terminal node."""
    lines = [f"<b>{label}</b>", f"Accession: {accession}"]
    if branch_length is not None:
        lines.append(f"Branch length: {branch_length:.5f}")
    for key in ("taxonomy_id", "host", "collection_date", "country"):
        value = fields.get(key)
        if value:
            nice_key = key.replace("_", " ").title()
            lines.append(f"{nice_key}: {value}")
    return "<br>".join(lines)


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
) -> PlotlyRenderedTree:
    """Prepare an interactive Plotly phylogram without displaying or saving it.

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

    target = highlight_value.strip().upper()
    x_coords, y_coords = _compute_coordinates(tree)

    internal_x: list[float] = []
    internal_y: list[float] = []

    highlight_branch_x: list[float] = []
    highlight_branch_y: list[float] = []
    default_branch_x: list[float] = []
    default_branch_y: list[float] = []

    highlight_tips = _TipGroup()
    default_tips = _TipGroup()

    def collect_segments(clade: Clade) -> None:
        px, py = x_coords[clade], y_coords[clade]
        for child in clade.clades:  # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
            cx, cy = x_coords[child], y_coords[child]
            # Vertical connector from parent y to child y
            internal_x.extend([px, px, float("nan")])
            internal_y.extend([py, cy, float("nan")])

            if child.is_terminal():  # pyright: ignore[reportUnknownMemberType]
                accession = str(child.name) if child.name is not None else ""  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
                fields = metadata.get(accession, {}) if metadata is not None else {}
                raw_name = fields.get("name")
                label = raw_name if raw_name and raw_name.strip() else accession
                raw_value = fields.get(highlight_field)
                selected = (
                    raw_value is not None
                    and raw_value.strip().upper() == target
                )
                hover = _build_hover_text(
                    accession,
                    label,
                    dict(fields),
                    child.branch_length,  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]
                )

                if selected:
                    highlight_branch_x.extend([px, cx, float("nan")])
                    highlight_branch_y.extend([cy, cy, float("nan")])
                    highlight_tips.x.append(cx)
                    highlight_tips.y.append(cy)
                    highlight_tips.text.append(f"  {label}")
                    highlight_tips.hover.append(hover)
                else:
                    default_branch_x.extend([px, cx, float("nan")])
                    default_branch_y.extend([cy, cy, float("nan")])
                    default_tips.x.append(cx)
                    default_tips.y.append(cy)
                    default_tips.text.append(f"  {label}")
                    default_tips.hover.append(hover)
            else:
                # Horizontal branch to internal node
                internal_x.extend([px, cx, float("nan")])
                internal_y.extend([cy, cy, float("nan")])
                collect_segments(child) # pyright: ignore[reportUnknownArgumentType]

    collect_segments(tree.root)  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType]

    fig = go.Figure()

    # 1. Internal branches
    if internal_x:
        fig.add_trace(
            go.Scatter(
                x=internal_x,
                y=internal_y,
                mode="lines",
                line={"color": default_color, "width": 1.5},
                hoverinfo="skip",
                showlegend=False,
            )
        )

    # 2. Default terminal branches + labeled tips
    if default_branch_x:
        fig.add_trace(
            go.Scatter(
                x=default_branch_x,
                y=default_branch_y,
                mode="lines",
                line={"color": default_color, "width": 1.8},
                hoverinfo="skip",
                showlegend=False,
            )
        )
    if default_tips.x:
        fig.add_trace(
            go.Scatter(
                x=default_tips.x,
                y=default_tips.y,
                mode="markers+text",
                marker={"color": default_color, "size": 6},
                text=default_tips.text,
                textposition="middle right",
                textfont={"color": default_color, "size": 12},
                hovertext=default_tips.hover,
                hoverinfo="text",
                name=default_label,
                showlegend=bool(highlight_tips.x),
            )
        )

    # 3. Highlighted terminal branches + labeled tips
    if highlight_branch_x:
        fig.add_trace(
            go.Scatter(
                x=highlight_branch_x,
                y=highlight_branch_y,
                mode="lines",
                line={"color": highlight_color, "width": 2.4},
                hoverinfo="skip",
                showlegend=False,
            )
        )
    if highlight_tips.x:
        fig.add_trace(
            go.Scatter(
                x=highlight_tips.x,
                y=highlight_tips.y,
                mode="markers+text",
                marker={"color": highlight_color, "size": 8},
                text=highlight_tips.text,
                textposition="middle right",
                textfont={"color": highlight_color, "size": 12},
                hovertext=highlight_tips.hover,
                hoverinfo="text",
                name=highlight_label,
                showlegend=True,
            )
        )

    max_x = max(x_coords.values(), default=1.0)
    pad_x = max(max_x * 0.45, 0.05)
    n_tips = len(list(tree.get_terminals())) # pyright: ignore[reportUnknownArgumentType]

    fig.update_layout(
        template="simple_white",
        font={"family": "Arial, sans-serif"},
        xaxis={"title": "Branch length", "range": [-0.02, max_x + pad_x], "zeroline": False},
        yaxis={"visible": False, "range": [-0.6, n_tips - 0.4]},
        legend={"title": {"text": "Strain classification"}},
        margin={"l": 30, "r": 30, "t": 60, "b": 50},
        hovermode="closest",
    )

    return PlotlyRenderedTree(figure=fig)