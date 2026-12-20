# Changelog

## 0.1.1 - 2026-12-20

### Added

- He-3 `(n,p)` (MT=103) reaction targeting H-3, so tritium is regenerated from
  the He-3 produced by tritium decay.
- Support for `<element>` entries in the materials file. Elements are expanded
  to natural or enriched isotopes using the selected `cross_sections.xml`.
- `check_reaction_data` and an automatic check that the neutron library
  contains Li-6 MT=105, Li-7 MT=205 and He-3 MT=103. Bypass with
  `check_reactions=False` or `--skip-reaction-check`.
- `prune_missing_data` / `--prune-missing-data`: drop the neutron reactions of
  daughter and target nuclides that lack neutron data instead of failing.
  Nuclides in the materials file, Li-6 and Li-7 are never pruned.
- `find_nuclides_without_data` helper.
- CLI tests, round-trip tests and tests for the new checks.

### Changed

- The He-3 reaction means the base chain must contain H1 and He3, and the
  neutron library must have He-3 data (or use `--prune-missing-data`).
- `read_material_nuclides` accepts an optional `cross_sections_file`.
- Clearer errors: a base chain missing Li6, Li7, H3 or He3, an unreadable
  materials file, and base-chain nuclides absent from the chain (the message
  now names the base file and which nuclides came from the materials).
- The README documents the new options and limitations.

### Fixed

- The default `--output` was written next to the installed module (inside
  site-packages). It is now `chain_fusion_breeder.xml` in the current
  directory.
- `check_neutron_data` treated an explicit empty `required_nuclides` set as
  "not given".

## 0.1.0

- Initial release.
