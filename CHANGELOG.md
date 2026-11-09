# Changelog

## Unreleased

- `run.scene` and `run.run`: the default time step is the duration `"1 h"` (a number is still seconds); developer
  tutorial 1 plants with metafspm's `stand` and `Planting()` (its own `side_by_side` gone) and gives the Scenes
  `time_step="1 h"` (re-run).
- metafspm fix-B (a packed run's frames folder removed once its archive is checked): `simulate(outputs=)` packs the
  frames into `frames.fspm.zip` when the run finishes (`SceneRecorder(pack_at_finish=True)`: the archive checked,
  then `frames/` removed); `example/exchange/export_frames.py` packs both of its exports and validates the archives,
  `import_frames.py` reads `outputs/frames.fspm.zip`; user tutorial 1 lists `frames.fspm.zip` (re-run).
- metafspm QG-3 (devplan_generic_kernels): metafspm's process pool and `Compute.workers` are removed; the README and
  `simulate`'s docstring describe `Compute(threads=)` alone (a reduction's kinds in its threads).
- metafspm GK-2 (devplan_generic_kernels): `RootArchitecture._distance_from_tip` is a reverse scan of the lengths
  along the axes cut at the apices and nodules (metafspm's `ds.chain_scan(..., cut=)`), not a level-by-level fold:
  the successor's distance plus the element's length, in the fold's order, so bit-identical; the axis' apex id from
  the same scan.
- metafspm P1 (the MPG's properties as columns): `RootArchitecture`'s initiator writes the axis apex ids and the
  plant's `total_living_struct_mass` with `g.set_values`, and the apices are read from `g.column("label")`;
  `g.property(name)` is metafspm's read-only mapping now, so the tests read per vertex with `g.view`.
- Nodal roots grow on the element at their phytomer's node (metafspm's `ds.bearer`: its internode's top) and start
  at that element's end, like any root borne by another model's element: the site-node special case of
  `RootArchitecture._bearer_ends` is gone; `test_sites` checks the bearer and `check_connectivity`.
- metafspm O-12 (part b): a root grown on a site (roots asked for on it) starts at the site's node, metafspm's
  `ds.position("Phytomer", at="end")` from the elements' topological ends; the inputs `site_x`, `site_y`, `site_z`
  are removed. `run.plant_model` declares its component as a part (`parts={"growth": component}`).
- metafspm O-12 (part b): the seedling's parameters come from metafspm's `plant_parameters` (within their bounds;
  `RootArchitecture`'s own `plant_parameters` is gone), and the seedling is built with the MPG's `add_organ` and
  `add_element`.
- Breaking (metafspm O-12, part b): metafspm's `Planting(x, y, depth, rotation)` replaces `Planting(x, y, z,
  rotation)`; the depth is positive downwards (the plant's z is the soil surface minus the depth), so a former
  `Planting(x, y, -0.02)` is now `Planting(x, y, 0.02)`, with no alias. The tests use `Planting(depth=)`.
- Breaking (metafspm O-12, part a): `simulate(time_step="1 h", every="1 d")`: the step and the summary's period are
  durations (a number is seconds; `every` a whole number of steps), replacing `time_step=3600.` in seconds and
  `every=1.` in days. The frames' period is a duration too (`"1 d"`, in `simulate(outputs=)` and
  `example/exchange/export_frames.py`; was 24 steps).
- metafspm O-5 (its numba kernels in one module): the turtle's `follow_parents` and `roll_right` are imported from
  `openalea.metafspm.kernels` (were `openalea.metafspm.coupling.geometry`).
- metafspm O-10 (weighted summaries, forcings over the step): the segments' intensive variables (radii, ages, angles,
  distances) are declared with their weight, the length; `simulate`'s per-day mass supply (`offered_mass`) gives an
  exact mean over a step.
- metafspm O-1: `simulate(compute=)` and `run.scene(compute=)` forward metafspm's `Compute` (the Scene's run
  configuration: its threads, its memory trim; None: `Compute()`) to the Scene.
- The package, ported from rhizodep onto metafspm: `RootArchitecture` (ArchiSimple's root architecture as a metafspm
  StructuralComponent; the root hairs and the probabilistic duration classes left to RhizoDep's RootGrowth), its
  parameter sets (pea, maize, peach, and a wheat in ArchiSimple's form), the roots' placement as state (a
  `_placement` step writing each element's start, end and frame at each call, PlantGL a test-only dependency); the
  roots on another model's plant (its own entities, `root_anchor`, the sites `nodal_axes_requested` and
  `nodal_axes_emerged`, `parameter_sets.WHEAT_ON_A_SHOOT`); `openalea.archisimple.simulation`, the users' entry
  point (`simulate`, its summary, and `parameters()`), with user tutorials 01-05 and developer tutorials 00-02; the
  exchange examples (`example/exchange`: `export_frames.py`, a filtered export for logging, `import_frames.py`)
  through encoding3d (formerly fspm-TF).
