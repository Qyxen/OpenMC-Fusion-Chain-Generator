# OpenMC Fusion Chain Generator

Creates a reduced OpenMC depletion chain for fusion blanket materials.
The generator reads the nuclides in an OpenMC `materials.xml`, checks that
each nuclide has neutron data in the selected `cross_sections.xml`, and
combines them with the lithium breeder reaction paths.

The generated chain includes:

- Li-6 `(n,t)` production of H-3
- Li-7 MT=205 `(n,Xt)` tritium production
- He-3 `(n,p)` (MT=103), which regenerates H-3 from the He-3 that tritium
  decay produces
- H-3 beta-minus decay to He-3
- All nuclides found in the supplied materials file and their complete
  decay/reaction daughter closure. Both `<nuclide>` and `<element>` entries
  are supported; elements are expanded to their natural (or enriched)
  isotopes using the selected `cross_sections.xml`, as OpenMC does.

## Requirements

- OpenMC 0.16 or newer
- Python with the OpenMC package available
- A base OpenMC depletion-chain XML file
- An OpenMC `materials.xml` file
- An OpenMC `cross_sections.xml` file

## Installation

Install the released package with:

```bash
pip install openmc-fusion-chain-generator
```

For development from a local checkout:

```bash
pip install -e .
```

OpenMC is installed separately because it is distributed through conda-forge
rather than the PyPI package index used for this project:

```bash
conda install -c conda-forge openmc
```

After installation, the generator can be imported from any working directory:

```python
import openmc_fusion_chain_generator
```

## Python API

The main user-facing function is `build_chain`:

```python
from pathlib import Path
from openmc_fusion_chain_generator import build_chain

build_chain(
    base_file=Path("/path/to/chain_endfb81_fast.xml"),
    materials_file=Path("/path/to/materials.xml"),
    cross_sections_file=Path("/path/to/cross_sections.xml"),
    output_file=Path("chain_fusion_breeder.xml"),
    include_all_nuclides=False,
)
```

To retain every nuclide from the base chain, independently of the nuclides
listed in `materials.xml`, use:

```python
build_chain(
    base_file=Path("chain_endfb81_fast.xml"),
    materials_file=Path("materials.xml"),
    cross_sections_file=Path("cross_sections.xml"),
    output_file=Path("chain_all_nuclides.xml"),
    include_all_nuclides=True,
)
```

The helper functions are also available:

```python
from openmc_fusion_chain_generator import (
    read_material_nuclides,
    read_neutron_library,
    check_neutron_data,
)

nuclides = read_material_nuclides(Path("materials.xml"))
library = read_neutron_library(Path("cross_sections.xml"))
check_neutron_data(nuclides, Path("cross_sections.xml"))
```

`build_chain` recursively includes every decay daughter, neutron-reaction
target, and tracked light-particle secondary reachable from the material
nuclides. It validates neutron-data availability for every retained nuclide
that has neutron reactions before writing the output. It raises `RuntimeError`
with the missing nuclide or data-file paths when the selected library is
incomplete.

It also checks that the neutron library actually contains the reactions the
breeder paths depend on: Li-6 MT=105 `(n,t)`, Li-7 MT=205 `(n,Xt)` and He-3
MT=103 `(n,p)`. If any is absent, OpenMC would tally a zero rate for it and the
chain would silently miss that reaction, so `build_chain` raises `RuntimeError`
instead. The check reads the
HDF5 files directly (via `h5py`, installed with OpenMC). To bypass it, pass
`check_reactions=False` in Python or `--skip-reaction-check` on the command
line. The check is also available on its own as `check_reaction_data`.

### Libraries with incomplete neutron data

Because the chain includes the complete daughter closure, it often contains
nuclides (short-lived daughters, activation products) that the selected neutron
library has no data for, and the build stops with an error. If the missing
nuclides are only decay daughters or reaction targets, and not nuclides in your
materials, you can prune instead:

```python
build_chain(
    base_file=Path("chain_endfb81_fast.xml"),
    materials_file=Path("materials.xml"),
    cross_sections_file=Path("cross_sections.xml"),
    output_file=Path("chain_fusion_breeder.xml"),
    prune_missing_data=True,   # CLI: --prune-missing-data
)
```

Nuclides without neutron data keep their decay modes but lose their neutron
reactions, so they can still be produced and decay but are not transmuted
further. Nuclides that were reachable only through the removed reactions are
dropped from the chain. The pruned nuclides are listed when the chain is
written. Nuclides in your materials file, Li-6 and Li-7 are never pruned: if
they lack data the build still fails, because the transport calculation needs
them. He-3 can be pruned (the He-3 `(n,p)` reaction is then omitted). Pruning ignores a reaction path for a nuclide that has no data, so the
resulting inventory omits those paths, which is usually small for
short-lived daughters but worth checking for your case.

The command-line equivalent of `build_chain` is:

```bash
openmc-fusion-chain-generator \
  --materials /path/to/materials.xml \
  --base /path/to/chain.xml \
  --cross-sections /path/to/cross_sections.xml \
  --output chain_all_nuclides.xml \
  --include-all-nuclides
```

## Using the generated chain

MT=205 is represented by the custom `(n,Xt)` reaction. Import the generator
module before creating the depletion operator so that this reaction is
registered with OpenMC:

```python
import sys
sys.path.insert(0, "/path/to/OpenMC-Fusion-Depletion-Chain-Generator")
import openmc_fusion_chain_generator  # registers (n,Xt)

operator = openmc.deplete.CoupledOperator(
    model,
    "chain_fusion_breeder.xml",
    normalization_mode="source-rate",
)
```

The generator does not modify the input materials, cross-section library, or
base chain files.

## Citation

Citation metadata is provided in [CITATION.cff](CITATION.cff).
