===========
Performance
===========

The timings recorded during the development of the architecture, first in RhizoDep (where ``RootArchitecture`` was
written) and then in this package. Each number gives the commit it was measured on or recorded in, the output file
that shows it, or, when neither carries it, the date it was measured. None comes from a dedicated benchmark machine: on
24 October 2026 the machine also ran Wheat-BRIDGES simulations, which made timings about three times slower, the
ratios between versions unchanged; the rows below say where a run was made on a loaded machine.


Where the time goes
===================

A call runs every step on all the elements of a population at once (:doc:`equations`): array operations in the
potential and actual stages, a fold up the tree for the pipe model, a reverse scan along the axes for the distances
from the tip (metafspm's ``chain_scan``, cut at the apices and nodules; since archisimple 38698fc, 8 November 2026,
before which it was a fold up the tree too), one batch of new elements created in the multiscale plant graph by
segmentation (``NewNodes``), and the placement (``follow_parents``, a compiled loop over the elements in pre-order,
and ``roll_right``, both from ``openalea.metafspm.kernels`` since archisimple c2508a7, 6 November 2026).

- **The placement**: 40 ms per step for 15,000 elements (8 plants, 10 days, the machine loaded), half of the
  postsegmentation stage (measured on archisimple 1beb380, 25 October 2026). Every element is placed again at each
  call, an O(n) pass; an incremental placement (only the subtrees whose angles or lengths changed) is left for when
  profiling shows it matters. ``placement=False`` (a setting) skips the step.
- **Segmentation**, before it was vectorised, was about 45 % of a step, through the synchronisation between the
  DataStructure and the graph around a step written element by element, with a fixed cost of about 15 ms per step
  (RhizoDep's ``RootGrowth``, measured on 24 October 2026, before rhizodep 407e071). Vectorised (rhizodep 407e071), it
  was still the largest stage of ``RootGrowth``: 4.4 s of a 15-day wheat run of 11.2 s, then 4 times faster once
  metafspm cached its coarse scales' names and stored the carried variables directly in ``update_topology`` (metafspm
  ee409ef, whose message records the factor).
- **The former drawing**: RhizoDep's PlantGL turtle, element by element in Python, cost about 15 µs per element:
  10 ms for 610 elements (a model step then took 24 ms), 37 ms for 2,559 (a step 30 ms), an estimated 0.3 s per step
  at 20,000 elements (measured on 24 October 2026, on rhizodep 43a0ff1's drawing). It is why the placement was written
  as a compiled function rather than called through PlantGL at each step.


Populations
===========

A population's plants grow in one call per step; grown one by one, each plant is its own Scene and its own calls.
``example/profile_population.py`` times both (wheat, cv. Soissons, by default).

**This package.**

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - run
     - recorded
     - source
   * - 16 plants, 3 days
     - one population 6.8 times faster than the plants one by one
     - measured on archisimple d6486d3, 24 October 2026
   * - 1 to 32 plants, 7 days, wheat
     - 32 plants: one population 7.0 times faster; per plant, about 0.8–0.9 s one by one at every size, and from
       about 0.8 s (1 plant) down to about 0.13 s (32 plants) as one population (read from the figure)
     - ``example/outputs/population_7days.png`` (written 24 October 2026, before the placement step)

The tutorial (``example/tutorials/developer/01_archisimple_in_metafspm.ipynb``, its population section) times 16
wheat plants over 10 days, 30,457 elements, as one population and one by one. Its recorded outputs, by the commit that holds them:

.. list-table::
   :header-rows: 1
   :widths: 30 20 20 15 15

   * - commit
     - one population
     - one by one
     - ratio
     - placement
   * - d6486d3 (24 October)
     - 7.2 s
     - 33.1 s
     - 4.6
     - no
   * - ffc0b50 (24 October)
     - 7.0 s
     - 26.1 s
     - 3.7
     - no
   * - d36cdb8 (25 October)
     - 22.6 s
     - 61.4 s
     - 2.7
     - no
   * - 1beb380 (25 October)
     - 44.4 s
     - 156.4 s
     - 3.5
     - yes

The four runs grew the same number of elements. The machine's load at each execution was not recorded, so the
differences between these runs, in particular the threefold one between ffc0b50 and d36cdb8 (between which the
component's steps changed form, metafspm's plain forms, 4f5e6fa), are not attributed.

**In RhizoDep, before the architecture moved** (``RootGrowth``, with the hexose given, against RhizoDep's original
growth grown plant by plant):

.. list-table::
   :header-rows: 1
   :widths: 40 35 25

   * - run
     - recorded
     - source
   * - 16 plants, 5 days (the tutorial)
     - about 21 s against 102.5 s: 4.9 times faster
     - rhizodep e7314ef (its tutorial's output; the port bit for bit)
   * - 32 plants, 7 days, the machine loaded
     - 73 s against 328 s: 4.5 times faster
     - measured on rhizodep e7314ef, 24 October 2026
   * - 1, 2, 4, 8, 16, 32 plants, 7 days, the machine shared
     - the original against the port: 3.0 / 5.6 s, 6.2 / 5.9 s, 32 / 17 s, 58 / 27 s, 163 / 23 s, 200 / 45 s
     - measured on rhizodep e7314ef, 24 October 2026
   * - 16 plants, 10 days (the tutorial)
     - 5.7 s against 114 s: 20 times faster (4.4 times before the vectorised segmentation, rhizodep 68bace2's
       tutorial output)
     - rhizodep 407e071 (its tutorial's output: 114.2 s, 20.2 times)

A single plant was slower in the port than in the original before the vectorised segmentation (its fixed cost per
step), and faster after it (below).


A single plant
==============

RhizoDep's ``RootGrowth`` on its wheat calibration, against RhizoDep's original growth:

.. list-table::
   :header-rows: 1
   :widths: 40 35 25

   * - run
     - recorded
     - source
   * - 20 days, 27,035 elements (bit for bit)
     - 63 s against 173 s
     - rhizodep a396872 (its message: 27,035 elements, 2.7 times faster)
   * - about 6,000 and 27,000 elements
     - 2.5 and 2.7 times faster
     - ``example/comparison/profile_growth.py`` (rhizodep fc38846), 24 October 2026
   * - 10 days
     - 3.3 s (about 9 s before the vectorised segmentation)
     - measured on rhizodep 407e071, 24 October 2026
   * - 15 days
     - 11.2 s against 21.8 s (1.9 times)
     - measured on rhizodep 407e071, 24 October 2026
   * - 15 days, after metafspm's ee409ef
     - 7.6 s against 22.2 s (2.9 times)
     - measured on 24 October 2026 (rhizodep 407e071 with metafspm ee409ef)

No single-plant timing of ``RootArchitecture`` alone in this package is recorded.
