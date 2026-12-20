#!/usr/bin/env python3
"""Generate a reduced OpenMC depletion chain for a fusion breeder blanket.

The stock OpenMC depletion chain does not include the tritium-producing 
lithium reactions. This script preserves the relevant decay data from the 
stock chain and adds:

    Li-6(n,t)He-4 + H-3       (MT=105)
    Li-7(n,Xt) + H-3          (MT=205, inclusive channel)
    He-3(n,p)H-3              (MT=103)
    H-3 beta-minus decay to He-3

The custom ``(n,Xt)`` reaction is registered with OpenMC at runtime because
OpenMC 0.16 does not include MT=205 in its built-in depletion reaction map.
The registration must also be performed by any depletion driver before it
loads the generated chain.
"""

from __future__ import annotations

import argparse
import copy
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import h5py
from openmc import Element
from openmc.deplete import Chain
from openmc.deplete.chain import REACTIONS, ReactionInfo


# ENDF MT=205 is an inclusive tritium-production channel.  There is no
# single residual nuclide to track, so the residual target is left as None;
# H-3 is represented as a light-particle secondary.
REACTIONS["(n,Xt)"] = ReactionInfo({205}, ("H3",))


DEFAULT_KEEP = {
    # Lithium breeder isotopes and the tritium decay pair
    "Li6",
    "Li7",
    "H3",
    "He3",
    # Products/decay daughters needed by the lithium reaction paths
    "He4",
    "He6",
    "Li8",
}

# Nuclides that must exist in the base chain because build_chain attaches the
# breeder reactions to them (Li6, Li7, He3) or reports on them (H3).
REQUIRED_BASE_NUCLIDES = ("Li6", "Li7", "H3", "He3")

# Nuclides whose neutron reactions are never pruned: Li6 and Li7 drive the
# tritium breeding, so the build must fail rather than lose them.
NEVER_PRUNED = frozenset({"Li6", "Li7"})

# Neutron-data reactions that the breeder paths added by build_chain rely on.
# If the library lacks them, OpenMC tallies a zero rate and the chain silently
# produces no tritium (or, for He3(n,p), no tritium regeneration).
BREEDER_REACTION_MTS = {"Li6": 105, "Li7": 205, "He3": 103}
REACTION_LABELS = {103: "(n,p)", 105: "(n,t)", 205: "(n,Xt)"}


def _xml_value(element: ET.Element, key: str) -> str | None:
    """Return an XML attribute, or the text of a child tag of the same name.

    OpenMC accepts both ``<nuclide name="Li6"/>`` and
    ``<nuclide><name>Li6</name></nuclide>``.
    """

    value = element.get(key)
    if value is None:
        child = element.find(key)
        if child is not None and child.text:
            value = child.text.strip()
    return value or None


def _expand_element(
    xml_element: ET.Element, cross_sections_file: Path | None
) -> set[str]:
    """Expand an ``<element>`` entry into the nuclide names OpenMC would use."""

    symbol = _xml_value(xml_element, "name")
    if not symbol:
        return set()

    try:
        kwargs = {}
        enrichment = _xml_value(xml_element, "enrichment")
        if enrichment is not None:
            kwargs["enrichment"] = float(enrichment)
        enrichment_target = _xml_value(xml_element, "enrichment_target")
        if enrichment_target:
            kwargs["enrichment_target"] = enrichment_target
        enrichment_type = _xml_value(xml_element, "enrichment_type")
        if enrichment_type:
            kwargs["enrichment_type"] = enrichment_type
        if cross_sections_file is not None:
            kwargs["cross_sections"] = str(cross_sections_file)

        expanded = Element(symbol).expand(1.0, "ao", **kwargs)
    except (ValueError, KeyError, OSError) as error:
        raise RuntimeError(
            f"Could not expand element '{symbol}' into nuclides: {error}"
        ) from error

    return {item[0] for item in expanded}


def read_material_nuclides(
    materials_file: Path, cross_sections_file: Path | None = None
) -> set[str]:
    """Return all nuclide names used by an OpenMC materials XML file.

    Both ``<nuclide>`` and ``<element>`` entries are handled. Elements are
    expanded to their natural (or enriched) isotopes with OpenMC, restricted to
    the nuclides present in ``cross_sections_file`` when it is given, exactly as
    OpenMC does when it builds the model. A combined ``model.xml`` is also
    accepted.
    """

    try:
        root = ET.parse(materials_file).getroot()
    except (ET.ParseError, OSError) as error:
        raise RuntimeError(
            f"Could not read materials file {materials_file}: {error}"
        ) from error

    names = {
        name
        for name in (_xml_value(element, "name") for element in root.iter("nuclide"))
        if name
    }
    for element in root.iter("element"):
        names |= _expand_element(element, cross_sections_file)

    if not names:
        raise RuntimeError(
            f"No <nuclide> or <element> entries found in {materials_file}"
        )
    return names


def read_neutron_library(cross_sections_file: Path) -> dict[str, Path]:
    """Read the nuclide-to-file map from an OpenMC cross_sections.xml file."""

    root = ET.parse(cross_sections_file).getroot()
    library = {}
    for element in root.findall("library"):
        if element.get("type") != "neutron":
            continue
        materials = element.get("materials", "")
        path = element.get("path")
        if not path:
            continue
        data_path = Path(path)
        if not data_path.is_absolute():
            data_path = cross_sections_file.parent / data_path
        for name in re.split(r"[\s,]+", materials.strip()):
            if name:
                library[name] = data_path
    return library


def check_neutron_data(
    material_nuclides: set[str], cross_sections_file: Path,
    required_nuclides: set[str] | None = None,
) -> None:
    """Fail if required nuclides lack indexed neutron library files.

    ``required_nuclides`` defaults to ``None``, meaning check
    ``material_nuclides``. An explicit empty set means nothing is required.
    """

    neutron_library = read_neutron_library(cross_sections_file)
    names_to_check = (
        material_nuclides if required_nuclides is None else required_nuclides
    )
    missing = sorted(name for name in names_to_check if name not in neutron_library)
    missing_files = sorted({
        str(neutron_library[name])
        for name in names_to_check
        if name in neutron_library and not neutron_library[name].is_file()
    })

    if missing or missing_files:
        message = [
            f"Neutron-data check failed for {cross_sections_file}.",
        ]
        if missing:
            message.append("Nuclides absent from the neutron library index:")
            message.extend(f"  - {name}" for name in missing)
        if missing_files:
            message.append("Indexed neutron-data files that do not exist:")
            message.extend(f"  - {path}" for path in missing_files)
        raise RuntimeError("\n".join(message))


def find_nuclides_without_data(
    names: set[str], cross_sections_file: Path
) -> set[str]:
    """Return the names that lack a usable neutron data file in the library.

    A nuclide counts as lacking data if it is absent from the library index or
    if its indexed file does not exist.
    """

    library = read_neutron_library(cross_sections_file)
    return {
        name
        for name in names
        if name not in library or not library[name].is_file()
    }


def check_reaction_data(
    cross_sections_file: Path,
    required_reactions: dict[str, int] | None = None,
) -> None:
    """Fail if the neutron library lacks the breeder reactions.

    Opens the HDF5 file of each nuclide in ``required_reactions`` (default:
    Li6 MT=105, Li7 MT=205 and He3 MT=103) and checks that the reaction is
    present.
    """

    if required_reactions is None:
        required_reactions = BREEDER_REACTION_MTS

    library = read_neutron_library(cross_sections_file)
    problems = []

    for name, mt in sorted(required_reactions.items()):
        label = REACTION_LABELS.get(mt, "")
        path = library.get(name)
        if path is None:
            problems.append(f"  - {name}: not in the neutron library index")
            continue

        try:
            with h5py.File(path, "r") as handle:
                # OpenMC data files hold one top-level group per nuclide.
                group = next(iter(handle.values()), None)
                reactions = group.get("reactions") if group is not None else None
                found = reactions is not None and f"reaction_{mt:03d}" in reactions
        except OSError as error:
            problems.append(
                f"  - {name}: {path} could not be read as HDF5 ({error})"
            )
            continue

        if not found:
            problems.append(
                f"  - {name}: MT={mt} {label} not found in {path}"
            )

    if problems:
        raise RuntimeError(
            f"Breeder reaction check failed for {cross_sections_file}.\n"
            "The generated chain would produce no tritium from these "
            "nuclides because the library lacks the reaction:\n"
            + "\n".join(problems)
            + "\nUse a library that provides them, or skip this check "
            "(--skip-reaction-check / check_reactions=False)."
        )


def find_daughter_closure(base: Chain, seed_nuclides: set[str]) -> set[str]:
    """Find all nuclides reachable through decay and reaction paths."""

    keep = set(seed_nuclides)
    changed = True

    while changed:
        changed = False
        for name in list(keep):
            if name not in base:
                continue

            nuclide = base[name]

            for decay in nuclide.decay_modes:
                if decay.target and decay.target not in keep:
                    keep.add(decay.target)
                    changed = True

            for reaction in nuclide.reactions:
                if reaction.target and reaction.target not in keep:
                    keep.add(reaction.target)
                    changed = True

                reaction_info = REACTIONS.get(reaction.type)
                if reaction_info:
                    for secondary in reaction_info.secondaries:
                        if secondary not in keep:
                            keep.add(secondary)
                            changed = True

    return keep


def build_chain(
    base_file: Path,
    materials_file: Path,
    cross_sections_file: Path,
    output_file: Path,
    include_all_nuclides: bool = False,
    check_reactions: bool = True,
    prune_missing_data: bool = False,
) -> None:
    """Build and export a fusion-breeder depletion chain.

    If ``include_all_nuclides`` is true, every nuclide in the base chain is
    retained, regardless of which nuclides appear in ``materials.xml``.

    If ``check_reactions`` is true (the default), the neutron library must
    contain Li6 MT=105, Li7 MT=205 and He3 MT=103 (He3 is skipped if its
    reactions were pruned), otherwise ``RuntimeError`` is raised.

    If ``prune_missing_data`` is true, nuclides that are not in the materials
    file (decay daughters and reaction targets pulled in by the closure) and
    that lack neutron data have their neutron reactions removed instead of
    aborting the build. They stay in the chain as decay-only nuclides, and
    nuclides that were reachable only through the removed reactions are
    dropped. Nuclides listed in the materials file, Li6 and Li7 are never
    pruned, since the simulation itself needs their data. He3 can be pruned,
    in which case the He3(n,p)H3 reaction is omitted.
    """

    material_nuclides = read_material_nuclides(materials_file, cross_sections_file)
    base = Chain.from_xml(str(base_file))

    # The breeder reactions are attached to Li6/Li7, so fail with a clear
    # message rather than a bare KeyError if the base chain lacks them.
    missing_required = [
        name for name in REQUIRED_BASE_NUCLIDES if name not in base
    ]
    if missing_required:
        raise RuntimeError(
            f"Base chain {base_file} lacks nuclides required for the lithium "
            "breeder reactions: " + ", ".join(missing_required)
        )

    # Add the fusion-breeder reactions before computing the closure so their
    # products, especially H-3, are included automatically.
    if not any(rx.type == "(n,t)" for rx in base["Li6"].reactions):
        base["Li6"].add_reaction("(n,t)", "He4", 4.783388e6, 1.0)
    if not any(rx.type == "(n,Xt)" for rx in base["Li7"].reactions):
        base["Li7"].add_reaction("(n,Xt)", None, 0.0, 1.0)
    # He-3 from tritium decay is a strong neutron absorber and, through
    # He3(n,p)H3 (Q ~ 0.764 MeV), regenerates tritium.
    if not any(rx.type == "(n,p)" for rx in base["He3"].reactions):
        base["He3"].add_reaction("(n,p)", "H3", 7.638e5, 1.0)

    if include_all_nuclides:
        seeds = set(base.nuclide_dict) | DEFAULT_KEEP
    else:
        seeds = DEFAULT_KEEP | material_nuclides
    keep = find_daughter_closure(base, seeds)

    if prune_missing_data:
        protected = material_nuclides | NEVER_PRUNED
        with_reactions = {
            name for name in keep if name in base and base[name].reactions
        }
        to_prune = (
            find_nuclides_without_data(with_reactions, cross_sections_file)
            - protected
        )
        if to_prune:
            # ``base`` is only the in-memory copy; the input file is untouched.
            for name in to_prune:
                base[name].reactions = []
            # Removing reactions can only shrink the closure, so a single
            # recomputation is enough.
            keep = find_daughter_closure(base, seeds)
            pruned = sorted(to_prune & keep)
            shown = ", ".join(pruned[:20])
            if len(pruned) > 20:
                shown += f", ... and {len(pruned) - 20} more"
            print(
                f"Pruned neutron reactions from {len(pruned)} nuclides "
                f"without neutron data: {shown}"
            )

    missing = sorted(name for name in keep if name not in base)
    if missing:
        from_materials = sorted(set(missing) & material_nuclides)
        message = (
            f"The following requested nuclides are absent from the base chain "
            f"{base_file}: " + ", ".join(missing)
        )
        if from_materials:
            message += (
                "\nOf these, listed in the materials file: "
                + ", ".join(from_materials)
            )
        raise RuntimeError(message)

    # Every target and daughter is in keep, so copy the paths unchanged.
    # This preserves the complete depletion/activation inventory.
    chain = Chain()
    for name in sorted(keep):
        nuclide = copy.deepcopy(base[name])
        chain.add_nuclide(nuclide)

    neutron_nuclides = {
        name for name in keep if chain[name].reactions
    }
    try:
        check_neutron_data(
            material_nuclides,
            cross_sections_file,
            required_nuclides=neutron_nuclides,
        )
    except RuntimeError as error:
        if prune_missing_data:
            raise
        raise RuntimeError(
            f"{error}\nIf the missing nuclides are only decay daughters or "
            "reaction targets (not in your materials file), use "
            "prune_missing_data=True / --prune-missing-data to drop their "
            "reactions instead of failing."
        ) from error
    if check_reactions:
        required_reactions = {
            name: mt
            for name, mt in BREEDER_REACTION_MTS.items()
            if chain[name].reactions
        }
        check_reaction_data(cross_sections_file, required_reactions)

    chain.validate(strict=True)
    chain.export_to_xml(str(output_file))

    print(f"Wrote {output_file}")
    print(f"Nuclides: {len(chain.nuclides)}")
    print("Reactions: " + ", ".join(chain.reactions))
    print("H3 decay modes: " + ", ".join(
        f"{mode.type}->{mode.target}" for mode in chain["H3"].decay_modes
    ))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--materials",
        type=Path,
        required=True,
        help="OpenMC materials.xml file",
    )
    parser.add_argument(
        "--base",
        type=Path,
        required=True,
        help="Base depletion chain XML file",
    )
    parser.add_argument(
        "--cross-sections",
        type=Path,
        default=None,
        help=(
            "OpenMC cross_sections.xml file. If omitted, use the "
            "OPENMC_CROSS_SECTIONS environment variable."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("chain_fusion_breeder.xml"),
        help=(
            "Output depletion chain XML "
            "(default: chain_fusion_breeder.xml in the current directory)"
        ),
    )
    parser.add_argument(
        "--include-all-nuclides",
        action="store_true",
        help="Include every nuclide in the base depletion chain",
    )
    parser.add_argument(
        "--skip-reaction-check",
        action="store_true",
        help=(
            "Do not require Li6 MT=105, Li7 MT=205 and He3 MT=103 in the "
            "neutron library"
        ),
    )
    parser.add_argument(
        "--prune-missing-data",
        action="store_true",
        help=(
            "Drop the neutron reactions of daughter/target nuclides that lack "
            "neutron data instead of failing. Nuclides in the materials file "
            "are never pruned."
        ),
    )
    args = parser.parse_args()

    cross_sections = args.cross_sections
    if cross_sections is None:
        configured = os.environ.get("OPENMC_CROSS_SECTIONS")
        if configured:
            cross_sections = Path(configured)
        else:
            parser.error(
                "Specify --cross-sections or set OPENMC_CROSS_SECTIONS."
            )

    for path, label in (
        (args.materials, "materials XML"),
        (args.base, "base chain XML"),
        (cross_sections, "cross_sections XML"),
    ):
        if not path.is_file():
            parser.error(f"{label} does not exist: {path}")

    try:
        build_chain(
            args.base,
            args.materials,
            cross_sections,
            args.output,
            include_all_nuclides=args.include_all_nuclides,
            check_reactions=not args.skip_reaction_check,
            prune_missing_data=args.prune_missing_data,
        )
    except RuntimeError as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
