from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree


DEFAULT_POPULATION_CONFIG_PATH = Path(__file__).resolve().with_name(
    "population_configurations.xml"
)


@dataclass(frozen=True)
class PopulationConfiguration:
    name: str
    sources: tuple[str, ...]
    outgroups: tuple[str, ...]
    rotate_sources: bool = False
    rotation_source_groups: tuple[tuple[str, ...], ...] = ()


def load_population_configurations(
    config_path: Path = DEFAULT_POPULATION_CONFIG_PATH,
) -> tuple[PopulationConfiguration, ...]:
    root = ElementTree.parse(config_path).getroot()
    configurations = []
    for config_element in root.findall("configuration"):
        name = (config_element.get("name") or "").strip()
        sources = _parse_population_entries(config_element.find("sources"))
        outgroups = _parse_population_entries(config_element.find("outgroups"))
        rotate_sources = _parse_bool(config_element.get("rotateSources"))
        rotation_source_groups = _parse_rotation_source_groups(
            config_element.find("rotationSourceGroups")
        )

        if not name:
            raise ValueError(f"Population config in {config_path} is missing a name.")
        if not sources:
            raise ValueError(f"Population config '{name}' in {config_path} has no sources.")
        if not outgroups:
            raise ValueError(f"Population config '{name}' in {config_path} has no outgroups.")

        configurations.append(
            PopulationConfiguration(
                name=name,
                sources=sources,
                outgroups=outgroups,
                rotate_sources=rotate_sources,
                rotation_source_groups=rotation_source_groups,
            )
        )

    return tuple(configurations)


def _parse_population_entries(container: ElementTree.Element | None) -> tuple[str, ...]:
    if container is None:
        return ()
    return tuple(
        population_text
        for population_element in container.findall("population")
        if (population_text := (population_element.text or "").strip())
    )


def _parse_rotation_source_groups(
    container: ElementTree.Element | None,
) -> tuple[tuple[str, ...], ...]:
    if container is None:
        return ()
    return tuple(
        population_group
        for group_element in container.findall("group")
        if (population_group := _parse_population_entries(group_element))
    )


def _parse_bool(value: str | None) -> bool:
    return (value or "").strip().lower() in {"1", "true", "yes", "on"}
