"""
/visualization/models.py

Base visualization contract rendered tree classes.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from pathlib import Path


class BaseRenderedTree(ABC):
    """Abstract base class for all rendered phylogenetic visualizations."""

    @abstractmethod
    def display(self) -> None:
        """Display the visualization in the current environment."""
        ...

    def write(
        self,
        path: str | Path,
        *,
        format: str | None = None,
        overwrite: bool = False,
    ) -> Path:
        """Export the visualization to a file with overwrite protection."""
        destination = Path(path)

        if destination.is_dir():
            raise IsADirectoryError(
                f"Destination is a directory: {destination}."
            )

        if destination.exists() and not overwrite:
            raise FileExistsError(
                f"Destination already exists: {destination}. "
                "Pass overwrite=True to replace it."
            )

        destination.parent.mkdir(parents=True, exist_ok=True)

        self._write_file(destination, format=format)

        return destination

    @abstractmethod
    def _write_file(self, destination: Path, *, format: str | None) -> None:
        """Backend-specific file export logic."""
        ...

