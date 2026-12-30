"""
Phylogenetic tree visualization and rendering.
"""

from influenza_phylogeny.visualization.core import (
    VisualizationBackend,
    render,
)

from influenza_phylogeny.visualization.models import BaseRenderedTree

from influenza_phylogeny.visualization.backends.biopython import (
    MatplotlibRenderedTree,
)

from influenza_phylogeny.visualization.backends.ete4 import (
    Ete4RenderedTree,
    suppress_ete4_socket_teardown,
)

from influenza_phylogeny.visualization.backends.plotly import (
    PlotlyRenderedTree,
)

__all__ = [
    "VisualizationBackend",
    "render",
    "BaseRenderedTree",
    "MatplotlibRenderedTree",
    "Ete4RenderedTree",
    "suppress_ete4_socket_teardown",
    "PlotlyRenderedTree",
]