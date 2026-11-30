"""Safe YAML with explicit duplicate declarations rejected before construction.

YAML merge keys retain their documented precedence; an explicit declaration may
override an inherited value. Duplicate keys written in the same mapping are not
such an override and must not silently select a physical target or quality tier.
"""

from __future__ import annotations

from collections.abc import Hashable
from typing import Any, TextIO

import yaml
from yaml.constructor import ConstructorError
from yaml.nodes import MappingNode, ScalarNode, SequenceNode

BaseSafeLoader: Any = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
SafeDumper: Any = getattr(yaml, "CSafeDumper", yaml.SafeDumper)

_MERGE_KEY = object()


class SafeLoader(BaseSafeLoader):
    def __init__(self, stream: str | bytes | TextIO) -> None:
        super().__init__(stream)
        self._checked_mappings: set[MappingNode] = set()

    def flatten_mapping(self, node: MappingNode) -> None:
        if node in self._checked_mappings:
            return
        self._checked_mappings.add(node)
        self._check_explicit_keys(node)
        merges = [value for key, value in node.value if key.tag == "tag:yaml.org,2002:merge"]
        if not merges:
            return
        explicit = [pair for pair in node.value if pair[0].tag != "tag:yaml.org,2002:merge"]
        # A recursive alias sees only this mapping's explicit declarations.
        node.value = explicit
        inherited = []
        for merge in merges:
            for source in self._merge_sources(merge, node):
                self.flatten_mapping(source)
                inherited.extend(source.value)
        # YAML merge: earlier sequence sources win, and explicit keys win over
        # all inherited keys (https://yaml.org/type/merge.html). Store each key
        # once so repeated aliases cannot amplify flattened lists exponentially.
        effective = {}
        for key_node, value_node in (*inherited, *explicit):
            effective[self.construct_object(key_node)] = (key_node, value_node)
        node.value = list(effective.values())

    def _check_explicit_keys(self, node: MappingNode) -> None:
        keys: dict[Hashable, Any] = {}
        for key_node, _ in node.value:
            if key_node.tag == "tag:yaml.org,2002:merge":
                key: Hashable = _MERGE_KEY
            else:
                if key_node.tag == "tag:yaml.org,2002:value":
                    key_node.tag = "tag:yaml.org,2002:str"
                key = self.construct_object(key_node)
                if not isinstance(key, Hashable):
                    raise ConstructorError(
                        "while constructing a mapping",
                        node.start_mark,
                        "found unhashable key",
                        key_node.start_mark,
                    )
            if key in keys:
                raise ConstructorError(
                    "while constructing a mapping",
                    keys[key],
                    f"duplicate key {key_node.value!r}",
                    key_node.start_mark,
                )
            keys[key] = key_node.start_mark

    @staticmethod
    def _merge_sources(
        value: MappingNode | SequenceNode | ScalarNode, parent: MappingNode
    ) -> tuple[MappingNode, ...]:
        if isinstance(value, MappingNode):
            return (value,)
        if isinstance(value, SequenceNode):
            for source in value.value:
                if not isinstance(source, MappingNode):
                    raise ConstructorError(
                        "while constructing a mapping",
                        parent.start_mark,
                        f"expected a mapping for merging, but found {source.id}",
                        source.start_mark,
                    )
            return tuple(reversed(value.value))
        raise ConstructorError(
            "while constructing a mapping",
            parent.start_mark,
            f"expected a mapping or list of mappings for merging, but found {value.id}",
            value.start_mark,
        )


def load(stream: str | bytes | TextIO) -> Any:
    """Read one document without arbitrary Python tags or silent key overrides."""
    loader = SafeLoader(stream)
    try:
        return loader.get_single_data()
    finally:
        loader.dispose()


def dump(data: Any, **options: Any) -> str:
    """Serialize ordinary data using the available safe emitter."""
    return yaml.dump(data, Dumper=SafeDumper, **options)


def mapping(value: object, name: str, allowed: set[str]) -> dict:
    """Validate the fields of a declared input section."""
    if not isinstance(value, dict):
        raise ValueError(f"{name} must be a mapping")
    unexpected = set(value) - allowed
    if unexpected:
        raise ValueError(f"{name}: unsupported fields: {', '.join(sorted(map(str, unexpected)))}")
    return value
