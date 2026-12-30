"""Minimal project-local ETE4 Smartview typing surface."""

from collections.abc import Callable, Iterable
from typing import Any, Literal, TypeAlias
from ete4 import Tree

Style: TypeAlias = str | dict[str, Any] | list[Any]
Position: TypeAlias = Literal["top", "bottom", "left", "right", "aligned", "header"]

class Layout:
    name: str
    active: bool
    cache_size: int | None
    draw_tree: Callable[[Tree], list[object]]
    draw_node: Callable[[Tree, tuple[Tree, ...]], list[object]]
    def __init__(self, name: str, draw_tree: Callable[[Tree], Iterable[object]] | dict[str, Any] | None = ..., draw_node: Callable[..., Iterable[object]] | None = ..., cache_size: int | None = ..., active: bool = ...) -> None: ...

class TextFace:
    position: Position
    column: int
    anchor: tuple[float | None, float | None]
    def __init__(self, text: str, fs_min: int = ..., fs_max: int = ..., rotation: int = ..., style: Style = ..., position: Position = ..., column: int = ..., anchor: tuple[float | None, float | None] | None = ...) -> None: ...

class LegendFace:
    def __init__(self, title: str, variable: Literal["discrete", "continuous"], colormap: dict[str, str] | None = ..., value_range: tuple[float, float] | None = ..., color_range: tuple[str, str] | None = ...) -> None: ...
