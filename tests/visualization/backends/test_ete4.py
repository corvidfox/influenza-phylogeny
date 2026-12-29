"""
/tests/visualization/backends/test_ete4.py

Unit tests for the ETE4 Smartview visualization backend.

Uses synthetic Biopython trees and mocks browser/server operations.
No Selenium session, browser, or external data service is required.
"""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast
from unittest.mock import Mock

import pytest
from Bio.Phylo.BaseTree import Clade, Tree
from ete4 import Tree as EteTree
from ete4.smartview import LegendFace, TextFace
from ete4.smartview.faces import eval_as_str # pyright: ignore[reportMissingTypeStubs, reportUnknownVariableType]

from influenza_phylogeny.visualization.backends import ete4
from influenza_phylogeny.visualization.backends.ete4 import Ete4RenderedTree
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


def node_elements(rendered: Ete4RenderedTree, accession: str) -> list[object]:
    """Evaluate the Smartview callback without launching its web server."""
    leaf = next(node for node in rendered.tree.leaves() if node.name == accession)
    return list(rendered.layouts[0].draw_node(leaf, ()))


def find_text_face(elements: list[object]) -> TextFace:
    """Find the single terminal label face in a callback result."""
    faces = [item for item in elements if isinstance(item, TextFace)]
    assert len(faces) == 1
    return faces[0]


def get_ete_leaf(
    rendered: Ete4RenderedTree,
    accession: str,
) -> EteTree:
    """Retrieve an ETE4 terminal by accession identifier."""
    return next(
        node
        for node in rendered.tree.leaves()
        if node.name == accession
    )


@pytest.fixture
def mocked_rendered_tree() -> tuple[Ete4RenderedTree, Mock]:
    """Provide a rendered-tree wrapper with a mocked ETE4 tree."""
    mock_tree = Mock()

    rendered = Ete4RenderedTree(
        tree=cast(EteTree, mock_tree),
        layouts=(),
    )

    return rendered, mock_tree


class TestEte4Rendering:
    """Verify tree conversion, labels, styling, and non-mutation."""

    def test_returns_native_tree_and_layout(self) -> None:
        """Return a reusable ETE4 object implementing the shared contract."""
        rendered = ete4.render(make_tree(), metadata=make_metadata())
        assert isinstance(rendered, Ete4RenderedTree)
        assert isinstance(rendered, BaseRenderedTree)
        assert isinstance(rendered.tree, EteTree)
        assert rendered.backend == "ete4"
        assert len(rendered.layouts) == 1
        assert {leaf.name for leaf in rendered.tree.leaves()} == {
            "ACC_A", "ACC_B", "ACC_C"
        }

    def test_preserves_topology_distances_and_support(self) -> None:
        """Copy the nested clades without Newick serialization."""
        rendered = ete4.render(make_tree())
        root = rendered.tree
        assert len(root.children) == 2 # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType, reportAttributeAccessIssue]
        first, internal = root.children # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType, reportUnknownVariableType]
        assert first.name == "ACC_A" # pyright: ignore[reportUnknownMemberType]
        assert first.dist == pytest.approx(0.1) # pyright: ignore[reportUnknownMemberType]
        assert internal.dist == pytest.approx(0.2) # pyright: ignore[reportUnknownMemberType]
        assert internal.support == pytest.approx(95) # pyright: ignore[reportUnknownMemberType]
        assert [(child.name, child.dist) for child in internal.children] == [ # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
            ("ACC_B", pytest.approx(0.3)),
            ("ACC_C", pytest.approx(0.4)),
        ]

    def test_does_not_mutate_input_tree_or_metadata(self) -> None:
        """Keep source tree and metadata unchanged after preparation."""
        tree = make_tree()
        metadata = make_metadata()
        original_tree = deepcopy(tree)
        original_metadata = deepcopy(metadata)
        ete4.render(tree, metadata=metadata)
        assert tree.root.clades[0].name == original_tree.root.clades[0].name # pyright: ignore[reportUnknownMemberType]
        assert tree.root.clades[1].confidence == original_tree.root.clades[1].confidence # pyright: ignore[reportUnknownMemberType]
        assert metadata == original_metadata

    @pytest.mark.parametrize(
        ("accession", "expected_color", "expected_label"),
        [
            ("ACC_A", "#d55e00", "A/Vaccine/2007"),
            ("ACC_B", "#333333", "A/Circulating/2007"),
            ("ACC_C", "#d55e00", "A/Vaccine/2008"),
        ],
    )
    def test_terminal_labels_and_colors(
        self, accession: str, expected_color: str, expected_label: str
    ) -> None:
        """Apply metadata labels and color only selected terminal branches."""
        rendered = ete4.render(make_tree(), metadata=make_metadata())
        elements = node_elements(rendered, accession)
        leaf = next(
            node
            for node in rendered.tree.leaves()
            if node.name == accession
        )
        styles = [item for item in elements if isinstance(item, dict)] # pyright: ignore[reportUnknownVariableType]
        assert any(
            cast(dict[str, Any], style).get("hz-line", {}).get("stroke")
            == expected_color
            for style in styles # pyright: ignore[reportUnknownVariableType]
        )
        face = find_text_face(elements)
        assert face.position == "right"
        assert face.column == 0
        assert face.style == {"fill": expected_color} # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
        # TextFace encodes the label as an expression internally.
        assert eval_as_str(face.code, leaf) == expected_label # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType, reportAttributeAccessIssue]

    def test_fallback_accession_without_metadata(self) -> None:
        """Use accession IDs when strain metadata is unavailable."""
        rendered = ete4.render(make_tree())

        leaf = next(
            node
            for node in rendered.tree.leaves()
            if node.name == "ACC_A"
        )

        elements = list(
            rendered.layouts[0].draw_node(leaf, ())
        )

        face = find_text_face(elements)

        assert eval_as_str(face.code, leaf) == "ACC_A" # pyright: ignore[reportUnknownMemberType, reportUnknownArgumentType, reportAttributeAccessIssue]
        assert face.style == {"fill": "#333333"} # pyright: ignore[reportUnknownMemberType, reportAttributeAccessIssue]

    def test_internal_nodes_have_no_labels(self) -> None:
        """Avoid displaying names on internal nodes."""
        rendered = ete4.render(make_tree(), metadata=make_metadata())
        internal = rendered.tree.children[1] # pyright: ignore[reportUnknownVariableType, reportAttributeAccessIssue, reportUnknownMemberType]
        elements = list(rendered.layouts[0].draw_node(internal, ())) # pyright: ignore[reportUnknownArgumentType]
        assert not any(isinstance(item, TextFace) for item in elements)

    def test_legend_matches_highlighted_metadata(self) -> None:
        """Provide a discrete legend only when at least one tip matches."""
        rendered = ete4.render(make_tree(), metadata=make_metadata())
        elements = list(rendered.layouts[0].draw_tree(rendered.tree))
        legends = [item for item in elements if isinstance(item, LegendFace)]
        assert len(legends) == 1
        assert legends[0].colormap == { # pyright: ignore[reportUnknownMemberType, reportAttributeAccessIssue]
            "Vaccine component": "#d55e00",
            "Other sampled strains": "#333333",
        }

    def test_no_legend_without_matches(self) -> None:
        """Omit the legend when no terminal matches the requested value."""
        rendered = ete4.render(
            make_tree(), metadata=make_metadata(), highlight_value="NEVER"
        )
        elements = list(rendered.layouts[0].draw_tree(rendered.tree))
        assert not any(isinstance(item, LegendFace) for item in elements)

    def test_custom_highlighting(self) -> None:
        """Forward custom highlight field, value, colors, and legend labels."""
        metadata = make_metadata()
        metadata["ACC_B"]["group"] = "control"
        rendered = ete4.render(
            make_tree(), metadata=metadata,
            highlight_field="group", highlight_value=" CONTROL ",
            highlight_color="#008000", default_color="#000000",
            highlight_label="Controls", default_label="Others",
        )
        face = find_text_face(node_elements(rendered, "ACC_B"))
        assert face.style == {"fill": "#008000"} # pyright: ignore[reportUnknownMemberType, reportAttributeAccessIssue]
        legends = [x for x in rendered.layouts[0].draw_tree(rendered.tree)
                   if isinstance(x, LegendFace)]
        assert legends[0].colormap == {"Controls": "#008000", "Others": "#000000"} # pyright: ignore[reportUnknownMemberType, reportAttributeAccessIssue]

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
        """Reject invalid rendering options before opening Smartview."""
        with pytest.raises(ValueError, match=message):
            ete4.render(make_tree(), **kwargs)  # pyright: ignore[reportArgumentType]


class TestEte4RenderedTree:
    """Verify browser and export delegation without starting Selenium."""

    def test_display_delegates_to_explore(
        self,
        mocked_rendered_tree: tuple[Ete4RenderedTree, Mock],
    ) -> None:
        """Pass the prepared layouts to ETE4's interactive viewer."""
        rendered, mock_tree = mocked_rendered_tree

        rendered.display()

        mock_tree.explore.assert_called_once_with(
            layouts=list(rendered.layouts)
        )

    def test_write_delegates_to_render_sm(
        self,
        mocked_rendered_tree: tuple[Ete4RenderedTree, Mock],
        tmp_path: Path,
    ) -> None:
        """Export a PNG through the shared write interface."""
        rendered, mock_tree = mocked_rendered_tree

        destination = tmp_path / "figures" / "tree.png"

        result = rendered.write(destination)

        assert result == destination
        assert destination.parent.is_dir()

        mock_tree.render_sm.assert_called_once_with(
            str(destination),
            layouts=list(rendered.layouts),
            w=1400,
            h=800,
        )

    def test_rejects_non_png_extension(
        self,
        mocked_rendered_tree: tuple[Ete4RenderedTree, Mock],
        tmp_path: Path,
    ) -> None:
        """Reject unsupported formats before invoking Smartview."""
        rendered, mock_tree = mocked_rendered_tree

        with pytest.raises(ValueError, match="PNG"):
            rendered.write(tmp_path / "tree.svg")

        mock_tree.render_sm.assert_not_called()

    def test_overwrite_protection(
        self,
        mocked_rendered_tree: tuple[Ete4RenderedTree, Mock],
        tmp_path: Path,
    ) -> None:
        """Require explicit permission to overwrite existing files."""
        rendered, mock_tree = mocked_rendered_tree

        destination = tmp_path / "tree.png"
        destination.write_bytes(b"existing")

        with pytest.raises(FileExistsError):
            rendered.write(destination)

        mock_tree.render_sm.assert_not_called()

        assert rendered.write(
            destination,
            overwrite=True,
        ) == destination

        mock_tree.render_sm.assert_called_once()

