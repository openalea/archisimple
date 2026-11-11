# ArchiSimple

ArchiSimple (Pagès et al., 2014) is a simple model of how a root system grows. Each root tip elongates in proportion
to its diameter, for a time set by that diameter; new roots branch at regular distances behind the tips, thinner than
the root that bears them; old roots may thicken, and roots eventually die. With few parameters, it is calibrated for
several species (pea, maize, peach, wheat).

This package is ArchiSimple in Python, ready to be combined with other plant and soil models
([metafspm](https://github.com/openalea/metafspm)).

Pagès L., Bécel C., Boukcim H., Moreau D., Nguyen C., Voisin A.-S. (2014). Calibration and evaluation of ArchiSimple,
a simple model of root system architecture. *Ecological Modelling* 290, 76–84.

## Installation

ArchiSimple's environment brings [metafspm](https://github.com/openalea/metafspm) (`openalea.metafspm`, from
`openalea3`) and, through it, encoding3d; ArchiSimple is installed from its clone.
Until metafspm's `release2026` and encoding3d are published on `openalea3`, the environment's `openalea.metafspm`
is an older version: install the two from their clones over it, as below (`--no-deps`: the environment already has
their dependencies). Once they are published, the clones and those two lines are no longer needed.

```bash
mkdir fspm && cd fspm
git clone -b release2026 https://github.com/openalea/metafspm.git metafspm
git clone -b other_platforms_bindings https://github.com/openalea/encoding3d.git encoding3d
git clone -b develop https://github.com/openalea/archisimple.git archisimple

mamba env create -f archisimple/conda/environment.yml
mamba activate archisimple
pip install -e encoding3d --no-deps                      # until encoding3d is published
pip install -e metafspm --no-deps                        # until metafspm's release2026 is published
pip install -e archisimple
```

## Getting started

Grow a root system for 10 days with the default parameters (a wheat), and look at it:

```python
from openalea.archisimple.simulation import simulate

result = simulate(days=10)
print(result.summary)                         # per day: root length, depth, root tips, mass
result.draw()                                 # the root system seen from the side
result = simulate({"EL": 8e-4}, days=10)      # with a faster elongation
result = simulate(days=10, outputs="outputs")  # and the run's files: run.json, scenario.json, summaries, frames.fspm.zip
```

`simulate(..., compute=Compute(...))` (`from openalea.metafspm import Compute`) sets how the run uses the machine:
the threads of numba's kernels, of the linear solves' blocks and of a reduction's kinds (`threads="auto"` by
default: the processors, each part taking those that pay, the results the same at any number; BLAS stays at one),
the device (`"cpu"`, or `"cuda"` with CuPy, experimental: it should work on suitable hardware but has not been tested on a GPU yet), the memory policy and
the graph systems' sparse solver (`linear_solver="superlu"` by default: one backend for every system, or a mapping
giving each its own, by its qualified name `"Component._system"`, else a property it declares such as `"symmetric"`,
else `"default"`; CHOLMOD, PARDISO and MUMPS optional, checked when the Scene is built). The default
`Compute()` suits a laptop; metafspm's user guide (`docs/user.md`, *The run configuration*) and *Running on a GPU*
(`docs/gpu.md`) give the details. Several plants on several cores: `Compute(processes=2)` (or `"auto"`) runs each population of the scene
(`planting(..., population=[...])`, one name per plant) in its own process, with the bits of one process; it
pays for several heavy plants (steps of a second or more), the default `processes=1` otherwise (metafspm's
`docs/user.md`, *Populations in processes*).

### User tutorials

Step by step, for newcomers to the model, to plant models or to Python modelling, in `example/tutorials/user/`:

1. [Your first root system](example/tutorials/user/01_first_run.ipynb): run the model, read and plot its results;
2. [Change a parameter](example/tutorials/user/02_change_a_parameter.ipynb): the parameters, the species, chance;
3. [Combine parameters](example/tutorials/user/03_combine_parameters.ipynb): two parameters together;
4. [Sensitivity analysis](example/tutorials/user/04_sensitivity_analysis.ipynb): which parameters matter most;
5. [Experimental data](example/tutorials/user/05_experimental_data.ipynb): measured inputs, observations, fitting.

## What the port does not carry yet

- The published model's tropism term G: the roots bend by the placement's gravitropism instead.
- The soil's effect on root elongation: of the soil, the port reads only its temperature.
- The features left to RhizoDep's `RootGrowth`: the probabilistic growth duration classes, the thickening of nodules
  and the hexose supply. RhizoDep is on hold, so no active package carries them for now.

The register of departures is in `docs/legacy.rst`.

## For developers

This package implements ArchiSimple as a [metafspm](https://github.com/openalea/metafspm) StructuralComponent,
`openalea.archisimple.architecture.RootArchitecture`: the root system lives in metafspm's multiscale plant graph
(MPG), its steps vectorised on the DataStructure's arrays, so that plants of a population grow together in one graph.
It is the architecture that [RhizoDep](https://github.com/openalea/rhizodep)'s root growth specialises (growth
limited by resources, root hairs). In the model's terms: each apex elongates in proportion to its diameter, for a
growth duration set by its diameter (determinate laterals); laterals form at a regular distance behind the apices,
their diameters drawn from their bearer's; older roots thicken by the pipe model; and the root system's growth is the
potential one times a satisfaction coefficient, the structural mass offered over the mass the potential growth demands.

### Developer tutorials

In `example/tutorials/developer/`, after the first user tutorial:

0. [Overview](example/tutorials/developer/00_overview.ipynb): the modules, the original model, the validation;
1. [ArchiSimple in metafspm](example/tutorials/developer/01_archisimple_in_metafspm.ipynb): the component
   formalism on RootArchitecture, plant models and scenarios, the plant graph, forcings and a translator link,
   populations, the roots in space, on another model's plant (anchors and sites);
2. [Extend the component](example/tutorials/developer/02_extend_the_component.ipynb): a new variable and process.

The component run alone and its records (what the tests use):

```python
from openalea.archisimple.parameter_sets import MAIZE
from openalea.archisimple.run import run
from openalea.archisimple.drawing import totals

result = run(MAIZE, n_steps=24 * 10)          # 10 days, hourly: RootArchitecture alone
print(totals(result.steps[-1]))
```

On a plant another model builds too (metafspm's use case 1: a shoot model's seed, crown and phytomers), three
declarations let ArchiSimple grow its roots there: its `entities` (its steps see its roots only, metafspm's entity
view), an **anchor** (the plant's scenario entry `root_anchor = {"label": "Seed"}`: its seminal roots `'+'` on the
seed another initiator built) and **sites** (the input `nodal_axes_requested`, the cumulative number of nodal roots a
rule component asks for on each phytomer: each grows `'+'` on the element at the phytomer's node, none lost or
repeated, starting at that node, metafspm's `data_structure.position("Phytomer", at="end")` from the elements' topological ends).
`parameter_sets.WHEAT_ON_A_SHOOT` gives wheat's six seminal roots and leaves the nodal ones to the sites. The developer
tutorial 1 (section 9) and `docs/equations.rst` show how.

Docs: the components' declarations, the equations, the original model and every departure from it, the
performance (`docs/`). Examples: `example/species.py`, `example/profile_population.py`. Tests: `pytest test` (the
ensembles in `test/reference` are the statistical reference of the architecture).
