"""
Integration tests for influenza_phylogeny visualization workflows.

Exercises the public distance, construction, annotation, tree I/O,
and visualization interfaces using synthetic influenza-like sequences.
No live Entrez requests or external alignment backends are required.
"""

"""
Note on type checking: Biopython's Bio.Phylo tree-construction APIs ship
with incomplete/partially unknown upstream type annotations (producing
"partially unknown" errors under Pylance strict mode). Targeted
`# pyright: ignore[...]` suppressions are used below to keep strict
checking intact for the rest of this module.
"""

from copy import deepcopy
from pathlib import Path
from typing import cast

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Phylo.BaseTree import Tree

from influenza_phylogeny.phylogeny import (
    annotate_tree,
    calculate_distances,
    construct_tree,
    get_tree_annotations,
    read_tree,
    validate_tree,
    write_tree,
)
from influenza_phylogeny.sequences.metadata import MetadataTable
from influenza_phylogeny.visualization import (
    Ete4RenderedTree,
    MatplotlibRenderedTree,
    PlotlyRenderedTree,
    render,
)

from ete4.smartview import LegendFace, TextFace
from ete4.smartview.faces import eval_as_str  # pyright: ignore[reportMissingTypeStubs, reportUnknownVariableType]
import plotly.graph_objects as go


def make_alignment() -> MultipleSeqAlignment:
    """Create aligned HA-like proteins with modest, nonsaturated differences."""
    return MultipleSeqAlignment([
        SeqRecord(Seq("ACDEFGHIKLMNPQRSTVWY"), id="ACC_A"),
        SeqRecord(Seq("ACDEFGHIKLMNPQRSTVWV"), id="ACC_B"),
        SeqRecord(Seq("ACDEFGHIKLMNPQRSAVWY"), id="ACC_C"),
        SeqRecord(Seq("ACDEFGHIKLMNPQRTTVWY"), id="ACC_D"),
    ])


def make_metadata() -> MetadataTable:
    """Associate strain labels and vaccine flags with protein accessions."""
    return {
        "ACC_A": {"name": "A/Vaccine/2007", "vaccine_component": "TRUE"},
        "ACC_B": {"name": "A/Circulating/2007", "vaccine_component": "FALSE"},
        "ACC_C": {"name": "A/Vaccine/2008", "vaccine_component": "TRUE"},
        "ACC_D": {"name": "A/Circulating/2008", "vaccine_component": "FALSE"},
    }


def make_inferred_tree() -> Tree:
    """Infer a neighbor-joining tree through the public distance interface."""
    matrix = calculate_distances(
        make_alignment(), model="poisson", sequence_type="protein", gap_policy="pairwise"
    )
    return construct_tree(matrix, method="nj")


@pytest.mark.integration
class TestVisualizationIntegration:
    """Verify inference and metadata produce a reusable rendered figure."""

    def test_inference_to_biopython_custom_svg(self, tmp_path: Path) -> None:
        """Infer, annotate, render, customize, and export a protein tree with biopython back end."""
        tree = make_inferred_tree()
        metadata = make_metadata()
        expected_ids = list(metadata)
        assert validate_tree(tree, expected_ids=expected_ids) is tree
        original = deepcopy(tree)
        annotated = annotate_tree(tree, metadata)
        assert get_tree_annotations(annotated) == metadata
        assert get_tree_annotations(tree) == {key: {} for key in expected_ids}

        rendered = render(annotated, metadata=metadata, backend="biopython")
        try:
            assert isinstance(rendered, MatplotlibRenderedTree)
            labels = [
                text.get_text().strip()
                for text in rendered.axes.texts
            ]
            assert all(metadata[key]["name"] in labels for key in expected_ids)
            assert not any(label.startswith("Inner") for label in labels)

            legend = rendered.axes.get_legend()
            assert legend is not None
            assert [text.get_text() for text in legend.get_texts()] == [
                "Vaccine component", "Other sampled strains"
            ]

            rendered.axes.set_title("HA protein phylogeny | NJ + Poisson") # pyright: ignore[reportUnknownMemberType]
            destination = tmp_path / "figures" / "ha_protein.svg"
            assert rendered.write(destination) == destination
            assert destination.is_file() and destination.stat().st_size > 0
            assert "<svg" in destination.read_text(encoding="utf-8")

            with pytest.raises(FileExistsError):
                rendered.write(destination)
            assert rendered.write(destination, overwrite=True) == destination
        finally: 
            plt.close(rendered.figure)

        assert [tip.name for tip in tree.get_terminals()] == [ # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
            tip.name for tip in original.get_terminals() # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
        ]  # pyright: ignore[reportUnknownVariableType, reportUnknownMemberType]
        assert get_tree_annotations(tree) == {key: {} for key in expected_ids}

    def test_newick_reload_reannotation_to_visualization(self, tmp_path: Path) -> None:
        """Restore metadata after Newick persistence and render highlighted tips."""
        metadata = make_metadata()
        annotated = annotate_tree(make_inferred_tree(), metadata)
        newick_path = tmp_path / "inferred.nwk"
        assert write_tree(annotated, newick_path) == newick_path

        reloaded = read_tree(newick_path, expected_ids=list(metadata))
        assert get_tree_annotations(reloaded) == {key: {} for key in metadata}
        restored = annotate_tree(reloaded, metadata)
        assert get_tree_annotations(restored) == get_tree_annotations(annotated)

        rendered = render(restored, metadata=get_tree_annotations(restored))
        try:
            legend = rendered.axes.get_legend()
            assert legend is not None
            labels = [
                text.get_text().strip()
                for text in rendered.axes.texts
            ] 
            assert "A/Vaccine/2007" in labels
            assert "A/Vaccine/2008" in labels
            path = tmp_path / "restored.png"
            assert rendered.write(path) == path
            assert path.stat().st_size > 0
        finally:
            plt.close(rendered.figure)

    def test_inference_to_ete4_layout(self) -> None:
            """Infer, annotate, and prepare an ETE4 visualization without Selenium."""
            tree = make_inferred_tree()
            metadata = make_metadata()
            expected_ids = list(metadata)
            assert validate_tree(tree, expected_ids=expected_ids) is tree

            annotated = annotate_tree(tree, metadata)
            rendered = render(annotated, metadata=metadata, backend="ete4")

            assert isinstance(rendered, Ete4RenderedTree)
            assert len(rendered.layouts) == 1

            layout = rendered.layouts[0]
            leaves = {leaf.name: leaf for leaf in rendered.tree.leaves()}
            assert set(leaves) == set(expected_ids)

            for accession, leaf in leaves.items():
                elements = list(layout.draw_node(leaf, ()))
                faces = [item for item in elements if isinstance(item, TextFace)]
                assert len(faces) == 1
                assert eval_as_str(faces[0].code, leaf) == metadata[accession]["name"]  # pyright: ignore[reportUnknownArgumentType, reportUnknownMemberType, reportAttributeAccessIssue]

                expected_color = (
                    "#d55e00"
                    if metadata[accession]["vaccine_component"] == "TRUE"
                    else "#333333"
                )
                assert faces[0].style == {"fill": expected_color}  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]

            legends = [
                item
                for item in layout.draw_tree(rendered.tree)
                if isinstance(item, LegendFace)
            ]
            assert len(legends) == 1
            assert legends[0].colormap == {  # pyright: ignore[reportUnknownMemberType, reportAttributeAccessIssue]
                "Vaccine component": "#d55e00",
                "Other sampled strains": "#333333",
            }
            assert get_tree_annotations(tree) == {key: {} for key in expected_ids}

    def test_inference_to_plotly_custom_html(self, tmp_path: Path) -> None:
            """Infer, annotate, render, customize, and export a protein tree with Plotly."""
            tree = make_inferred_tree()
            metadata = make_metadata()
            expected_ids = list(metadata)
            assert validate_tree(tree, expected_ids=expected_ids) is tree
            original = deepcopy(tree)

            annotated = annotate_tree(tree, metadata)
            rendered = render(annotated, metadata=metadata, backend="plotly")

            assert isinstance(rendered, PlotlyRenderedTree)
            assert isinstance(rendered.figure, go.Figure)

            tip_traces = { # pyright: ignore[reportUnknownVariableType]
                trace.name: cast(go.Scatter, trace) # pyright: ignore[reportUnknownMemberType, reportAttributeAccessIssue]
                for trace in rendered.figure.data
                if getattr(trace, "mode", None) == "markers+text"
            }
            assert set(tip_traces) == {"Vaccine component", "Other sampled strains"} # pyright: ignore[reportUnknownArgumentType]

            vac_trace = tip_traces["Vaccine component"]
            other_trace = tip_traces["Other sampled strains"]
            assert vac_trace.marker.color == "#d55e00"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
            assert other_trace.marker.color == "#333333"  # pyright: ignore[reportAttributeAccessIssue, reportUnknownMemberType]
            assert {text.strip() for text in vac_trace.text} == {  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]
                "A/Vaccine/2007",
                "A/Vaccine/2008",
            }
            assert {text.strip() for text in other_trace.text} == {  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType, reportOptionalIterable]
                "A/Circulating/2007",
                "A/Circulating/2008",
            }

            rendered.figure.update_layout(title="HA protein phylogeny | NJ + Poisson")
            assert rendered.figure.layout.title.text == "HA protein phylogeny | NJ + Poisson"

            destination = tmp_path / "figures" / "ha_protein.html"
            assert rendered.write(destination) == destination
            assert destination.is_file() and destination.stat().st_size > 0
            assert "HA protein phylogeny | NJ + Poisson" in destination.read_text(
                encoding="utf-8"
            )

            with pytest.raises(FileExistsError):
                rendered.write(destination)
            assert rendered.write(destination, overwrite=True) == destination

            assert [tip.name for tip in tree.get_terminals()] == [  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
                tip.name for tip in original.get_terminals()  # pyright: ignore[reportUnknownMemberType, reportUnknownVariableType]
            ]
            assert get_tree_annotations(tree) == {key: {} for key in expected_ids}
            
