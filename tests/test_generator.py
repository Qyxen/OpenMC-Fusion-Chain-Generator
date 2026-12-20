import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import h5py

from openmc_fusion_chain_generator import (
    build_chain,
    check_neutron_data,
    check_reaction_data,
    find_daughter_closure,
    find_nuclides_without_data,
    main,
    read_material_nuclides,
)
from openmc.deplete import Chain
from openmc.deplete.chain import REACTIONS


BASE_CHAIN = """<?xml version="1.0"?>
<depletion_chain>
  <nuclide name="Be9" reactions="0"/>
  <nuclide name="H3" half_life="388789600.0" decay_modes="1" decay_energy="5690.0" reactions="0">
    <decay type="beta-" target="He3" branching_ratio="1.0"/>
  </nuclide>
  <nuclide name="He3" reactions="0"/>
  <nuclide name="He4" reactions="0"/>
  <nuclide name="He6" reactions="0"/>
  <nuclide name="H1" reactions="0"/>
  <nuclide name="Li6" reactions="0"/>
  <nuclide name="Li7" reactions="0"/>
  <nuclide name="Li8" reactions="0"/>
  <nuclide name="Po209" half_life="12500000000.0" decay_modes="1" decay_energy="0.0" reactions="0">
    <decay type="alpha" target="Tl205" branching_ratio="1.0"/>
  </nuclide>
  <nuclide name="Tl205" reactions="0"/>
</depletion_chain>
"""


def write_neutron_file(path, nuclide, mts):
    """Write a minimal OpenMC-style HDF5 neutron file with empty reactions."""

    with h5py.File(path, "w") as handle:
        reactions = handle.create_group(nuclide).create_group("reactions")
        for mt in mts:
            reactions.create_group(f"reaction_{mt:03d}")


def write_breeder_library(root, li6_mts, li7_mts, he3_mts=(103,)):
    """Write Li6/Li7/He3 data files plus a cross_sections.xml indexing them.

    Pass ``he3_mts=None`` to leave He3 out of the library entirely.
    """

    write_neutron_file(root / "Li6.h5", "Li6", li6_mts)
    write_neutron_file(root / "Li7.h5", "Li7", li7_mts)
    entries = (
        '<library type="neutron" materials="Li6" path="Li6.h5"/>'
        '<library type="neutron" materials="Li7" path="Li7.h5"/>'
    )
    if he3_mts is not None:
        write_neutron_file(root / "He3.h5", "He3", he3_mts)
        entries += '<library type="neutron" materials="He3" path="He3.h5"/>'
    cross_sections = root / "cross_sections.xml"
    cross_sections.write_text(f"<cross_sections>{entries}</cross_sections>\n")
    return cross_sections


class GeneratorTests(unittest.TestCase):
    def test_build_chain_and_validate_neutron_data(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            cross_sections = root / "cross_sections.xml"
            base = root / "base_chain.xml"
            output = root / "fusion_chain.xml"

            materials.write_text(
                """<materials>
  <material id="1">
    <nuclide name="Li6" ao="0.5"/>
    <nuclide name="Li7" ao="0.4"/>
    <nuclide name="Be9" ao="0.1"/>
  </material>
</materials>\n"""
            )
            base.write_text(BASE_CHAIN)

            # The validator checks both the index and referenced file paths.
            write_neutron_file(root / "Li6.h5", "Li6", [105])
            write_neutron_file(root / "Li7.h5", "Li7", [205])
            write_neutron_file(root / "Be9.h5", "Be9", [])
            write_neutron_file(root / "He3.h5", "He3", [103])
            cross_sections.write_text(
                """<cross_sections>
  <library type="neutron" materials="Li6" path="Li6.h5"/>
  <library type="neutron" materials="Li7" path="Li7.h5"/>
  <library type="neutron" materials="Be9" path="Be9.h5"/>
  <library type="neutron" materials="He3" path="He3.h5"/>
</cross_sections>\n"""
            )

            self.assertEqual(
                read_material_nuclides(materials), {"Li6", "Li7", "Be9"}
            )
            check_neutron_data({"Li6", "Li7", "Be9"}, cross_sections)
            build_chain(base, materials, cross_sections, output)

            result = output.read_text()
            self.assertIn('type="(n,t)"', result)
            self.assertIn('type="(n,Xt)"', result)
            self.assertIn('type="(n,p)"', result)
            self.assertIn('target="He3"', result)

    def test_daughter_closure_includes_decay_daughters(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory) / "base_chain.xml"
            base.write_text(BASE_CHAIN)
            chain = Chain.from_xml(str(base))

            closure = find_daughter_closure(chain, {"Po209"})

            self.assertIn("Po209", closure)
            self.assertIn("Tl205", closure)

    def test_include_all_nuclides_retains_base_chain(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            cross_sections = root / "cross_sections.xml"
            base = root / "base_chain.xml"
            output = root / "all_chain.xml"

            materials.write_text(
                '<materials><material id="1">'
                '<nuclide name="Li6" ao="1.0"/>'
                '</material></materials>\n'
            )
            base.write_text(BASE_CHAIN)
            write_breeder_library(root, [105], [205])

            build_chain(
                base,
                materials,
                cross_sections,
                output,
                include_all_nuclides=True,
            )

            result = output.read_text()
            self.assertIn('name="Be9"', result)
            self.assertIn('name="Po209"', result)
            self.assertIn('name="Tl205"', result)

    def test_missing_base_chain_nuclide_raises(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            cross_sections = root / "cross_sections.xml"
            base = root / "base_chain.xml"

            materials.write_text(
                '<materials><material id="1">'
                '<nuclide name="Li6" ao="1.0"/>'
                '</material></materials>\n'
            )
            base.write_text(
                BASE_CHAIN.replace(
                    '  <nuclide name="He3" reactions="0"/>\n', ""
                )
            )
            (root / "Li6.h5").touch()
            cross_sections.write_text(
                '<cross_sections><library type="neutron" '
                'materials="Li6" path="Li6.h5"/></cross_sections>'
            )

            with self.assertRaisesRegex(RuntimeError, "He3"):
                build_chain(base, materials, cross_sections, root / "out.xml")

    def test_missing_neutron_data_raises(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cross_sections = root / "cross_sections.xml"
            cross_sections.write_text(
                '<cross_sections><library type="neutron" '
                'materials="Li6" path="Li6.h5"/></cross_sections>'
            )

            with self.assertRaisesRegex(RuntimeError, "Li7"):
                check_neutron_data({"Li6", "Li7"}, cross_sections)

    def test_missing_neutron_data_file_raises(self):
        with tempfile.TemporaryDirectory() as directory:
            cross_sections = Path(directory) / "cross_sections.xml"
            cross_sections.write_text(
                '<cross_sections><library type="neutron" '
                'materials="Li6" path="missing/Li6.h5"/>'
                '</cross_sections>'
            )

            with self.assertRaisesRegex(RuntimeError, "Li6.h5"):
                check_neutron_data({"Li6"}, cross_sections)

    def test_empty_required_set_checks_nothing(self):
        with tempfile.TemporaryDirectory() as directory:
            cross_sections = Path(directory) / "cross_sections.xml"
            cross_sections.write_text("<cross_sections></cross_sections>")

            # An explicit empty set means nothing is required; it must not
            # fall back to checking the material nuclides.
            check_neutron_data({"Li6"}, cross_sections, required_nuclides=set())

            with self.assertRaisesRegex(RuntimeError, "Li6"):
                check_neutron_data({"Li6"}, cross_sections, required_nuclides=None)

    def test_read_material_nuclides_expands_elements(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            cross_sections = root / "cross_sections.xml"
            materials.write_text(
                '<materials><material id="1">'
                '<nuclide name="Be9" ao="0.5"/>'
                '<element name="Li" ao="0.5"/>'
                '</material></materials>\n'
            )
            for name in ("Li6", "Li7", "Be9"):
                (root / f"{name}.h5").touch()
            cross_sections.write_text(
                '<cross_sections>'
                '<library type="neutron" materials="Li6" path="Li6.h5"/>'
                '<library type="neutron" materials="Li7" path="Li7.h5"/>'
                '<library type="neutron" materials="Be9" path="Be9.h5"/>'
                '</cross_sections>\n'
            )

            self.assertEqual(
                read_material_nuclides(materials, cross_sections),
                {"Be9", "Li6", "Li7"},
            )

    def test_unparseable_materials_file_raises(self):
        with tempfile.TemporaryDirectory() as directory:
            materials = Path(directory) / "materials.xml"
            materials.write_text("<materials")

            with self.assertRaisesRegex(RuntimeError, "Could not read"):
                read_material_nuclides(materials)

    def test_base_chain_without_lithium_raises_clear_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            cross_sections = root / "cross_sections.xml"
            base = root / "base_chain.xml"

            materials.write_text(
                '<materials><material id="1">'
                '<nuclide name="Be9" ao="1.0"/>'
                '</material></materials>\n'
            )
            base.write_text(
                BASE_CHAIN.replace(
                    '  <nuclide name="Li6" reactions="0"/>\n', ""
                )
            )
            (root / "Be9.h5").touch()
            cross_sections.write_text(
                '<cross_sections><library type="neutron" '
                'materials="Be9" path="Be9.h5"/></cross_sections>'
            )

            with self.assertRaisesRegex(RuntimeError, "required.*Li6"):
                build_chain(base, materials, cross_sections, root / "out.xml")

    def test_reaction_check_passes_with_breeder_reactions(self):
        with tempfile.TemporaryDirectory() as directory:
            cross_sections = write_breeder_library(Path(directory), [105], [205])

            check_reaction_data(cross_sections)

    def test_reaction_check_fails_without_li7_mt205(self):
        with tempfile.TemporaryDirectory() as directory:
            cross_sections = write_breeder_library(Path(directory), [105], [16])

            with self.assertRaisesRegex(RuntimeError, "Li7.*205"):
                check_reaction_data(cross_sections)

    def test_reaction_check_fails_without_li6_mt105(self):
        with tempfile.TemporaryDirectory() as directory:
            cross_sections = write_breeder_library(Path(directory), [], [205])

            with self.assertRaisesRegex(RuntimeError, "Li6.*105"):
                check_reaction_data(cross_sections)

    def test_reaction_check_fails_without_he3_mt103(self):
        with tempfile.TemporaryDirectory() as directory:
            cross_sections = write_breeder_library(
                Path(directory), [105], [205], he3_mts=[16]
            )

            with self.assertRaisesRegex(RuntimeError, "He3.*103"):
                check_reaction_data(cross_sections)

    def test_he3_n_p_reaction_added_to_chain(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            base = root / "base_chain.xml"
            output = root / "out.xml"
            materials.write_text(
                '<materials><material id="1">'
                '<nuclide name="Li6" ao="1.0"/>'
                '</material></materials>\n'
            )
            base.write_text(BASE_CHAIN)
            cross_sections = write_breeder_library(root, [105], [205])

            build_chain(base, materials, cross_sections, output)

            chain = Chain.from_xml(str(output))
            reaction = next(
                rx for rx in chain["He3"].reactions if rx.type == "(n,p)"
            )
            self.assertEqual(reaction.target, "H3")
            self.assertIn("H1", chain)

    def test_he3_without_data_fails_then_prunes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            base = root / "base_chain.xml"
            output = root / "out.xml"
            materials.write_text(
                '<materials><material id="1">'
                '<nuclide name="Li6" ao="1.0"/>'
                '</material></materials>\n'
            )
            base.write_text(BASE_CHAIN)
            cross_sections = write_breeder_library(
                root, [105], [205], he3_mts=None
            )

            with self.assertRaisesRegex(RuntimeError, "He3"):
                build_chain(base, materials, cross_sections, output)

            build_chain(
                base,
                materials,
                cross_sections,
                output,
                prune_missing_data=True,
            )
            chain = Chain.from_xml(str(output))
            self.assertEqual(chain["He3"].reactions, [])

    def test_reaction_check_fails_for_non_hdf5_file(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cross_sections = write_breeder_library(root, [105], [205])
            (root / "Li6.h5").write_text("not an hdf5 file")

            with self.assertRaisesRegex(RuntimeError, "Li6.*HDF5"):
                check_reaction_data(cross_sections)

    def test_build_chain_fails_when_library_lacks_mt205(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            materials = root / "materials.xml"
            base = root / "base_chain.xml"
            materials.write_text(
                '<materials><material id="1">'
                '<nuclide name="Li6" ao="0.5"/>'
                '<nuclide name="Li7" ao="0.5"/>'
                '</material></materials>\n'
            )
            base.write_text(BASE_CHAIN)
            cross_sections = write_breeder_library(root, [105], [])

            with self.assertRaisesRegex(RuntimeError, "Li7.*205"):
                build_chain(base, materials, cross_sections, root / "out.xml")

            # The check can be skipped explicitly.
            build_chain(
                base,
                materials,
                cross_sections,
                root / "out.xml",
                check_reactions=False,
            )

    def _write_pruning_case(self, root, material_nuclide):
        """Chain where Po209 -> Tl205 and Tl205 has (n,gamma) -> Tl206.

        The library has Li6/Li7 data only, so Tl205 lacks neutron data.
        """

        materials = root / "materials.xml"
        base = root / "base_chain.xml"
        materials.write_text(
            '<materials><material id="1">'
            f'<nuclide name="{material_nuclide}" ao="1.0"/>'
            '</material></materials>\n'
        )
        base.write_text(
            BASE_CHAIN.replace(
                '<nuclide name="Tl205" reactions="0"/>',
                '<nuclide name="Tl205" reactions="1">'
                '<reaction type="(n,gamma)" Q="0.0" target="Tl206"/>'
                '</nuclide>\n'
                '  <nuclide name="Tl206" reactions="0"/>',
            )
        )
        cross_sections = write_breeder_library(root, [105], [205])
        return base, materials, cross_sections

    def test_missing_daughter_data_fails_without_pruning(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = self._write_pruning_case(
                root, "Po209"
            )

            with self.assertRaisesRegex(RuntimeError, "Tl205") as context:
                build_chain(base, materials, cross_sections, root / "out.xml")
            self.assertIn("--prune-missing-data", str(context.exception))

    def test_pruning_drops_reactions_of_daughters_without_data(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = self._write_pruning_case(
                root, "Po209"
            )
            output = root / "out.xml"

            build_chain(
                base,
                materials,
                cross_sections,
                output,
                prune_missing_data=True,
            )

            chain = Chain.from_xml(str(output))
            self.assertIn("Tl205", chain)
            self.assertEqual(chain["Tl205"].reactions, [])
            # Tl206 was reachable only through the pruned reaction.
            self.assertNotIn("Tl206", chain)
            # The breeder reactions are untouched.
            self.assertTrue(
                any(rx.type == "(n,Xt)" for rx in chain["Li7"].reactions)
            )

    def test_pruning_never_drops_material_nuclides(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = self._write_pruning_case(
                root, "Tl205"
            )

            with self.assertRaisesRegex(RuntimeError, "Tl205"):
                build_chain(
                    base,
                    materials,
                    cross_sections,
                    root / "out.xml",
                    prune_missing_data=True,
                )

    def test_find_nuclides_without_data(self):
        with tempfile.TemporaryDirectory() as directory:
            cross_sections = write_breeder_library(Path(directory), [105], [205])

            self.assertEqual(
                find_nuclides_without_data({"Li6", "Tl205"}, cross_sections),
                {"Tl205"},
            )


def write_basic_case(root):
    """Write materials, base chain and library for a minimal valid build."""

    materials = root / "materials.xml"
    base = root / "base_chain.xml"
    materials.write_text(
        '<materials><material id="1">'
        '<nuclide name="Li6" ao="1.0"/>'
        '</material></materials>\n'
    )
    base.write_text(BASE_CHAIN)
    cross_sections = write_breeder_library(root, [105], [205])
    return base, materials, cross_sections


def run_cli(*args):
    """Run the CLI in-process; return (exit code, stdout, stderr)."""

    argv = ["openmc-fusion-chain-generator", *(str(arg) for arg in args)]
    stdout, stderr = io.StringIO(), io.StringIO()
    code = 0
    with mock.patch.object(sys, "argv", argv), \
            contextlib.redirect_stdout(stdout), \
            contextlib.redirect_stderr(stderr):
        try:
            main()
        except SystemExit as error:
            code = error.code
    return code, stdout.getvalue(), stderr.getvalue()


class CommandLineTests(unittest.TestCase):
    def test_cli_builds_chain(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = write_basic_case(root)
            output = root / "chain.xml"

            code, out, _ = run_cli(
                "--materials", materials,
                "--base", base,
                "--cross-sections", cross_sections,
                "--output", output,
            )

            self.assertEqual(code, 0)
            self.assertIn("Wrote", out)
            self.assertIn("Li6", Chain.from_xml(str(output)))

    def test_default_output_is_in_current_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = write_basic_case(root)

            original = Path.cwd()
            os.chdir(root)
            try:
                code, _, _ = run_cli(
                    "--materials", materials,
                    "--base", base,
                    "--cross-sections", cross_sections,
                )
            finally:
                os.chdir(original)

            self.assertEqual(code, 0)
            self.assertTrue((root / "chain_fusion_breeder.xml").is_file())

    def test_cross_sections_taken_from_environment(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = write_basic_case(root)
            output = root / "chain.xml"

            with mock.patch.dict(
                os.environ, {"OPENMC_CROSS_SECTIONS": str(cross_sections)}
            ):
                code, _, _ = run_cli(
                    "--materials", materials,
                    "--base", base,
                    "--output", output,
                )

            self.assertEqual(code, 0)
            self.assertTrue(output.is_file())

    def test_missing_cross_sections_is_an_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, _ = write_basic_case(root)

            with mock.patch.dict(os.environ):
                os.environ.pop("OPENMC_CROSS_SECTIONS", None)
                code, _, err = run_cli(
                    "--materials", materials,
                    "--base", base,
                    "--output", root / "chain.xml",
                )

            self.assertEqual(code, 2)
            self.assertIn("--cross-sections", err)

    def test_missing_input_file_is_an_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, _, cross_sections = write_basic_case(root)

            code, _, err = run_cli(
                "--materials", root / "nope.xml",
                "--base", base,
                "--cross-sections", cross_sections,
                "--output", root / "chain.xml",
            )

            self.assertEqual(code, 2)
            self.assertIn("does not exist", err)

    def test_build_errors_become_cli_errors_and_flag_skips_check(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, _ = write_basic_case(root)
            # Library without Li7 MT=205.
            cross_sections = write_breeder_library(root, [105], [])
            output = root / "chain.xml"
            args = (
                "--materials", materials,
                "--base", base,
                "--cross-sections", cross_sections,
                "--output", output,
            )

            code, _, err = run_cli(*args)
            self.assertEqual(code, 2)
            self.assertRegex(err, "Li7.*205")
            self.assertFalse(output.exists())

            code, _, _ = run_cli(*args, "--skip-reaction-check")
            self.assertEqual(code, 0)
            self.assertTrue(output.is_file())

    def test_prune_missing_data_flag(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, _ = write_basic_case(root)
            # Library without any He3 data.
            cross_sections = write_breeder_library(
                root, [105], [205], he3_mts=None
            )
            output = root / "chain.xml"
            args = (
                "--materials", materials,
                "--base", base,
                "--cross-sections", cross_sections,
                "--output", output,
            )

            code, _, err = run_cli(*args)
            self.assertEqual(code, 2)
            self.assertIn("He3", err)

            code, out, _ = run_cli(*args, "--prune-missing-data")
            self.assertEqual(code, 0)
            self.assertIn("Pruned", out)

    def test_include_all_nuclides_flag(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = write_basic_case(root)
            output = root / "chain.xml"

            code, _, _ = run_cli(
                "--materials", materials,
                "--base", base,
                "--cross-sections", cross_sections,
                "--output", output,
                "--include-all-nuclides",
            )

            self.assertEqual(code, 0)
            self.assertIn('name="Po209"', output.read_text())


class RoundTripTests(unittest.TestCase):
    def test_exported_chain_reloads_with_breeder_reactions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = write_basic_case(root)
            output = root / "chain.xml"

            build_chain(base, materials, cross_sections, output)
            chain = Chain.from_xml(str(output))

            li6 = {rx.type: rx for rx in chain["Li6"].reactions}
            self.assertEqual(li6["(n,t)"].target, "He4")
            self.assertAlmostEqual(li6["(n,t)"].Q, 4.783388e6)

            li7 = {rx.type: rx for rx in chain["Li7"].reactions}
            self.assertIsNone(li7["(n,Xt)"].target)

            he3 = {rx.type: rx for rx in chain["He3"].reactions}
            self.assertEqual(he3["(n,p)"].target, "H3")

            self.assertEqual(
                [(mode.type, mode.target) for mode in chain["H3"].decay_modes],
                [("beta-", "He3")],
            )
            self.assertIn("(n,Xt)", chain.reactions)

    def test_rebuilding_from_generated_chain_does_not_duplicate_reactions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            base, materials, cross_sections = write_basic_case(root)
            first = root / "first.xml"
            second = root / "second.xml"

            build_chain(base, materials, cross_sections, first)
            build_chain(first, materials, cross_sections, second)
            chain = Chain.from_xml(str(second))

            for name, reaction in (("Li6", "(n,t)"), ("Li7", "(n,Xt)"),
                                   ("He3", "(n,p)")):
                types = [rx.type for rx in chain[name].reactions]
                self.assertEqual(types.count(reaction), 1, (name, types))

    def test_custom_reaction_is_registered_on_import(self):
        self.assertIn("(n,Xt)", REACTIONS)

        # A fresh interpreter must register it merely by importing the package,
        # as the README tells users to rely on.
        result = subprocess.run(
            [
                sys.executable,
                "-c",
                "import openmc_fusion_chain_generator;"
                "from openmc.deplete.chain import REACTIONS;"
                "assert '(n,Xt)' in REACTIONS",
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
