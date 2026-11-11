=====================================
The legacy: algorithms and departures
=====================================

``openalea.archisimple`` is ArchiSimple (Pagès et al., 2014) as RhizoDep implemented it, ported to metafspm and then
reworked. This page describes the implementations it comes from, its algorithms as it implements them, then registers
each departure, quirk or difference from them, with what the package does about it. The equations are in
:doc:`equations`, the timings in :doc:`performance`.

Pagès L., Bécel C., Boukcim H., Moreau D., Nguyen C., Voisin A.-S. (2014). Calibration and evaluation of ArchiSimple,
a simple model of root system architecture. *Ecological Modelling* 290, 76–84.

What the port does not carry yet:

- the published model's tropism term G (the roots bend by the placement's gravitropism instead);
- the soil's effect on root elongation (of the soil, the port reads only its temperature);
- the features left to RhizoDep's ``RootGrowth``: the probabilistic growth duration classes (g4), the thickening of
  nodules (g5) and the hexose supply (g7, g9, g23). RhizoDep is on hold, so no active package carries them for now.


The lineage
===========

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - version
     - what it is
   * - ArchiSimple (Pagès et al., 2014)
     - the published model: the tip diameter drives each root; elongation EL·D; growth duration GDs·D² (determinate
       laterals, Eq. 2); the laterals' diameters from their mother's, with CVDD; acropetal branching every IPD after an
       emergence delay; the pipe model with SGC; death after a life duration LDs·D²·RTD (Eq. 3); one satisfaction
       coefficient per plant scaling the potential growth of length and radius; a tropism G and soil effects. Its
       calibrations (Table 3): *Musa*, peach, pea, *Teucrium*, *Thlaspi*, maize.
   * - RhizoDep's ``main`` (``model.py``)
     - ArchiSimple inside RhizoDep's carbon model, with two flags: ``ArchiSimple`` (growth free of carbon, automatic
       emergence, unlimited thickening) and ``simple_growth_duration`` (the GDs·D² rule, on by default). Its default:
       growth limited by carbon with GDs·D² durations. Its ArchiSimple mode computes the satisfaction coefficient from
       the offer over the demand of elongation and thickening, clipped to [0, 1].
   * - RhizoDep's growth, ``root_growth.py`` (branch ``to_metafspm``, frozen in ``openalea.rhizodep.legacy``)
     - the port of ``main`` to the first metafspm (``RootGrowthModel``). The two flags merged into
       ``simple_growth_duration`` (off by default), so that no setting reproduces ``main``'s default. Carbon limits
       growth even with the flag on; the carbon-free growth with the satisfaction coefficient (``ArchiSimple_growth``,
       ``satisfaction_coefficient``) is in the file but never called. Other changes from ``main``: the growth durations
       multiplied by 100 (``main_roots_growth_extender``), a new tissue density (0.14e6 against 0.10e6 g m⁻³), new
       defaults (EL, RMD, IPD, Dmin, emergence delay, soil temperature), the zero-length supports' guards removed, and
       a segmentation bug (g1). It re-seeds numpy's global generator from the vertex ids before each draw.
   * - RhizoDep's port (tag ``port-exact``)
     - ``RootGrowth``, a metafspm StructuralComponent on a multiscale plant graph, bit for bit the frozen growth (and
       Root_BRIDGES' nitrogen version) on its states and whole runs; then split into ``RootArchitecture`` (carbon-free,
       ArchiSimple with its satisfaction coefficient) and ``RootGrowth(RootArchitecture)`` (limited by resources); the
       reviewed fixes g1–g22 as options defaulting to the fix, with ``LEGACY`` presets (rhizodep b7d5c60 to
       e7314ef, 23–24 October 2026; the split 027b775, the fixes 2d75d63 and e7314ef).
   * - RhizoDep's port after the exactness (D-X1 to D-X11)
     - the ``legacy_*`` options and presets removed (D-X6, rhizodep af22d7c); validation by ensembles over seeds
       against the tag ``port-exact`` (D-X2, 1306bb6); draws keyed by lineage keys, segmentation as one array step
       creating its elements in bulk (``NewNodes``, metafspm 5586295), no supports, the seminal and nodal roots
       branched on the base, the MPG's ids, simpler kernels (D-X3 to D-X5, 407e071).
   * - ``openalea.archisimple``
     - ``RootArchitecture`` moved into its own package (archisimple d6486d3, rhizodep 2daa1c4); the root hairs and the probabilistic growth duration classes
       left to RhizoDep's ``RootGrowth``; the nodules and the tables of emergence events kept as RhizoDep's
       extensions; the parameter sets of the paper (``PEA``, ``MAIZE``, ``PEACH``) and a ``WHEAT``; the roots' placement
       as state (``_placement``, on metafspm's ``follow_parents``; archisimple 1beb380, metafspm 22182ff).

The comparison with the paper and with ``main`` is the one made during RhizoDep's port (a review of ``main``'s
``model.py`` and of the paper's principles, 24 October 2026, which gave the departures g18–g22, rhizodep e7314ef); the
original ArchiSimple program was not compared line by line.
The bit-for-bit comparisons with RhizoDep's frozen growth are kept by RhizoDep's tag ``port-exact`` only; this
package's reference is statistical (``test/reference/ensembles.json``: pea and maize, 10 days, 8 seeds, computed on
``port-exact``).


The algorithms as implemented
=============================

**The plant's structure.** Each plant lives in metafspm's multiscale plant graph (MPG): a Plant; an Axis per
first-order root (the primary, each seminal, each nodal root) with its laterals; an Organ per root axis (its ``<``
chain of elements); its elements (SubOrgans): ``RootSegment``, or ``RootApex`` for an axis' tip. A lateral is a new
Organ of its bearer's Axis, its first element branched (``+``) on its bearer. The base segment stands for the seed:
the primary root continues it (``<``), the seminal and nodal roots branch on it (``+``). Elements are identified by
their MPG ids (``axis_apex_id``, ``lateral_primordium_index``). ``initiate_plant`` builds a plant's seedling
(``seedling``) under its Plant vertex, from the class's defaults overridden by the plant's scenario
(``plant_parameters``).

**A call** runs the four stages of :doc:`equations`, each step on every element at once:

1. **potential** (``RootGrowthModel.potential_growth``): the step's start (initial values copied, the fluxes zeroed,
   the temperature factor); the apices' state machine as masked branches (before emergence, emerging, growing, just
   stopped, stopped, just dead, dead) and their potential length; then the segments, children first: their axis
   apex's stop, their death when all their children are dead, the pipe model;
2. **actual** (``ArchiSimple_growth``): every growing element by its potential increments times its plant's
   satisfaction coefficient; the elongated apices marked for segmentation; the primordia that elongated emerged;
3. **segmentation** (``segmentation_and_primordia_formation``): the marked apices cut into segments and a new apex,
   lateral primordia on the sites past IPD, nodules; all of a step's new elements created in one batch;
4. **postsegmentation** (``post_growth_updating``): the distance from the tip and the axis apex, the living mass and
   its plant total, the placement.

The names in parentheses are RhizoDep's functions each stage comes from.

**Draws.** Every random value is a hash of the element's lineage key and a stream name (:doc:`equations`, *Random
draws*). A plant's root system depends on its own parameters and ``random_choice`` only: grown in a population, it is
bit for bit the same plant grown alone (``test/test_population.py``), but for its position.

**Populations.** The plants of a stand are one population: one model, one DataStructure, their elements in the same
arrays, each step one call for all. The plants differ by their numeric parameters, stored per plant; a switch (a
setting, such as ``nodules``) is the population's.

**Coupling.** With other components, their variables are shared between the elements once per call
(``repartition = "end_of_call"``, metafspm's conservative repartition) by the living structural mass, against the
living mass at the call's start. The structural mass offered to growth (``struct_mass_input``) is a Plant-scale input, a rate
(g s⁻¹) times the time step, infinite by default (no limitation).

**Placement.** At the end of each call, every element is placed by PlantGL's turtle as RhizoDep's drawing used it
(``tools.plot_mtg``), computed by metafspm's ``follow_parents`` without PlantGL; PlantGL is needed by the tests only.
The whole root system is placed again at each call: segmentation changes the ``angle_roll`` of former apices, which
turns their descendants.


The registry
============

Each departure from the versions above, quirk or difference, with what the package does: **reproduced** (kept as
the earlier version computes it), **fixed** (a bug corrected; the fixed behaviour is the only one, the earlier one
kept by RhizoDep's tag ``port-exact``), **option** (both behaviours, by the named parameter), **kept** (a deliberate
choice, documented), **dropped** (not in this package), **added** (not in the earlier versions). The IDs g1–g23 and
D-X1–D-X11 are those RhizoDep's port gave them (some of its commit messages name them: e7314ef, 1306bb6, af22d7c,
407e071, c3a93c0); the fixes g1–g16 were made in rhizodep 2d75d63, g17 in 8789e1d, g18–g22 in e7314ef. The IDs AS01
onwards are this page's.

Against the paper and ``main``
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 8 52 40

   * - ID
     - departure
     - this package
   * - g10
     - RhizoDep's growth merged ``main``'s ``ArchiSimple`` and ``simple_growth_duration`` flags; with the merged flag
       on, carbon still limits actual growth; the carbon-free growth with the satisfaction coefficient is never called
     - fixed: ``RootArchitecture`` is the carbon-free model (``resource_limited = False``,
       ``growth_duration_rule = "simple"``), its growth ArchiSimple's with the satisfaction coefficient
   * - g18
     - the ×100 ``main_roots_growth_extender`` also multiplies the laterals' growth durations: no determinate
       laterals (against Eq. 2); ``main`` has no extender
     - fixed: the extender on the first-order roots only (``test_determinate_laterals``); 100 by default, 1 in the
       parameter sets but ``WHEAT``
   * - g19
     - the lateral's test compares its radius with Dmin, a diameter: the threshold is in effect 2·Dmin (RhizoDep's
       growth and ``main``)
     - fixed: diameters compared (``test_laterals_by_their_diameter``)
   * - g20
     - a lateral too thin does not use its branching position: the branching density no longer falls with the
       mother's diameter (RhizoDep's growth and ``main``)
     - fixed: the position used whether the primordium forms or not (no test of its own)
   * - g21
     - the life duration linear in the diameter (Eq. 3: D²), in ``main`` too
     - option: ``life_duration_diameter_exponent``, 1 by default (RhizoDep's, its LDs calibrated for it), 2 in the
       parameter sets (``test_life_duration_exponent``)
   * - —
     - the laterals' mean diameter Dmin + RMD (D − Dmin), not RMD·D (``main`` too)
     - kept, documented (:doc:`equations`)
   * - —
     - the satisfaction coefficient scales the increments of length and radius alike; the offer is a structural mass
       (converted from carbon by the model giving it)
     - kept (the paper and ``main``)
   * - —
     - the paper's tropism G and the soil's effects on elongation
     - dropped: the placement bends the roots by PlantGL's turtle's elasticity (``gravitropism``), not by G; the soil
       is another component's
   * - —
     - the defaults: EL 6.5e-4 s⁻¹ (56 mm mm⁻¹ d⁻¹, ``main`` 27.8), RMD 0.57 (0.3), Dmin 0.122 mm (0.1), IPD 4.74 mm (5),
       emergence delay 3.27 d (3), GDs 800 d mm⁻² (the paper's calibrations: 50 to 150)
     - kept as the class's defaults (RhizoDep's); the parameter sets give the paper's calibrations
   * - AS01
     - the soil temperature defaults to 15 °C and the temperature factor to 0.05·T: rates and durations, calibrated
       per day, run at 0.75 of their nominal values unless the soil temperature is 20 °C
     - kept: the parameter sets' durations are in thermal time at the soil temperature's factor (documented in
       ``parameter_sets``)

RhizoDep's growth (the frozen ``root_growth.py``)
-------------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 8 52 40

   * - ID
     - quirk
     - this package
   * - g1
     - segmentation shares its amounts by the mass fraction relative to the mass before growth: the shares do not sum
       to the total
     - fixed: shared by the mass after growth (``SHARED``)
   * - g2
     - ``time_step`` ignored (always 3600 s)
     - fixed: the component's time step; the root system at 3600 s and 900 s within 2 % over 5 days
       (``test_the_time_step_does_not_matter``)
   * - g3
     - new elements' soil temperature hard-coded at 7.8 °C
     - fixed: a new element's is its mother's (the input's ``on_grow="inherit"``) until its provider (a soil model, a
       forcing) writes it; the seedling's the input's default
   * - g4
     - ``GD_by_frequency``: ``if``/``if`` and an unassigned branch
     - dropped: the probabilistic duration classes are RhizoDep's ``RootGrowth``
   * - g5
     - the nodule's radius ignores its volume
     - dropped: the nodules do not thicken in the architecture (the hook ``thicken_nodules`` does nothing);
       ``RootGrowth``'s
   * - g6
     - divisions by zero at 0 °C (thermal times to actual times)
     - fixed: an actual time is 0 when the factor is 0 (``test_actual_time_at_zero_temperature``)
   * - g7, g9, g23
     - the supply zones of hexose (overlapping zones, the collar's supply, the hourly step capped by the zone's stock)
     - dropped: no resources in the architecture (``RootGrowth``'s)
   * - g8, g14
     - the root hairs' and the growing zone's declarations
     - dropped: ``RootGrowth``'s
   * - g11
     - the zero-length supports' guards removed: the supports stop and die with the primary apex
     - dropped with the supports (D-X4)
   * - g12
     - numpy's global generator re-seeded before each draw (other modules' draws affected)
     - fixed: lineage-key streams (D-X3), no global state
   * - g13
     - the scheduler bound to the first model built
     - dropped: metafspm binds per instance
   * - g15
     - one root per event: every seminal root, and every nodal root, gets the same seed, so the same radius and
       angles
     - fixed: each root its own key (``test_each_seminal_root_its_own_draws``)
   * - g16
     - the pipe model compares ``child.edge_type``, a method, with ``<`` and ``+``: no child counts, roots never
       thicken
     - fixed: the children's sections by their edges (pea and peach, SGC 0.9, thicken)
   * - g17
     - the coupled repartition is not conservative
     - fixed: metafspm's repartition, once per call, by the living mass
   * - g22
     - dead elements' mass counted as living
     - fixed (``test_the_dead_have_no_living_mass``)
   * - —
     - ``ArchiSimple_growth`` never marks the elongated apices for segmentation, and its primordia never emerge: the
       carbon-free path cannot grow a root system
     - fixed: completed as RhizoDep's actual growth (rhizodep 027b775; ``test_the_root_system_develops``)
   * - —
     - every new segment of one apex shares the same pair of angle draws
     - reproduced: one draw per cut apex and step
   * - —
     - a zero-length apex takes its parent's soil temperature at the step's start
     - reproduced
   * - —
     - a nodule's structural mass is its volume times the tissue density times ``struct_mass_C_content`` (mol g⁻¹):
       the product is in mol of carbon, stored as g
     - reproduced (RhizoDep's ``root_growth.py``, its nodule's ``struct_mass``)
   * - —
     - the vertex numbering (``vertex_index``, ``parent_id``), the supports, the per-vertex lists of the supply zone
     - dropped (D-X4, rhizodep 407e071): the MPG's ids and parents
   * - —
     - the root hairs and the probabilistic growth duration classes (``GD_*``, ``GD_by_frequency``)
     - dropped: RhizoDep's ``RootGrowth`` (archisimple d6486d3, rhizodep 2daa1c4)
   * - —
     - the nodules and the seminal and nodal emergence events read from tables
     - kept as options (``nodules``; ``input_file_path``, ``*_roots_events_file``), RhizoDep's extensions
       (archisimple d6486d3)

RhizoDep's port and its rework
------------------------------

.. list-table::
   :header-rows: 1
   :widths: 8 52 40

   * - ID
     - difference
     - this package
   * - D-X1, D-X6
     - the bit-for-bit reproduction of RhizoDep's growth (its numbering, its stream, Python's ``pow`` and ``sum``, the
       ``legacy_*`` branches)
     - dropped (rhizodep af22d7c): kept by the tag ``port-exact``; the results differ from it in the last bits and in the draws
   * - D-X2
     - validation by bitwise equality
     - replaced (rhizodep 1306bb6, 407e071): ensembles over seeds against ``port-exact`` (``test_ensembles``: means within three standard errors
       of the difference), invariants (``test_invariants``), ArchiSimple's properties (``test_architecture``,
       ``test_fixes``)
   * - D-X3
     - draws by the vertex ids in creation order
     - lineage keys (``seed_keys``, ``child_keys``; rhizodep 407e071)
   * - D-X4
     - the seminal and nodal roots on zero-length supports along the primary
     - branched on the base segment (rhizodep 407e071); their direction around the base by a drawn ``azimuth``, a roll of the base's
       frame before their ``angle_down``
   * - —
     - after D-X4, the azimuth was in each root's own roll, after its pitch: every first-order root leaned towards −x
       (a mistake of the port)
     - fixed: ``azimuth`` (rhizodep 3087d26; ``test_the_first_order_roots_leave_the_base_all_around``, ``test_no_lean``)
   * - —
     - no positions during the run: the drawing placed a recorded root system afterwards, with PlantGL
     - added: ``_placement`` at every call (the setting ``placement``, on by default), ``gravitropism`` per plant (0.06), the plant's
       ``rotation`` rolling its base frame, the frames stored (``heading_*``, ``up_*``), the elasticity from the
       original radius over the plant base's (as RhizoDep's drawing; archisimple 1beb380)
   * - —
     - without gravitropism, the former drawing used a turtle of its own, mirrored in x from PlantGL's
     - fixed: PlantGL's turtle in both cases (archisimple 1beb380; ``test_as_the_former_drawing``, to 1e-10 m)
   * - —
     - PlantGL's turtle applies no tropism to a zero-length ``F``
     - reproduced (``follow_parents``)

Noted while writing this page, not reviewed
-------------------------------------------

What the code does, found by reading it; whether the earlier versions do the same was not checked.

.. list-table::
   :header-rows: 1
   :widths: 8 52 40

   * - ID
     - behaviour
     - this package
   * - AS02
     - a seminal or nodal primordium emerges when its thermal time reaches its delay (``≥``), a lateral primordium
       when it exceeds the ``emergence_delay`` (``>``)
     - as found
   * - AS03
     - the stopped elements do not grow, in length or radius, but the satisfaction coefficient's demand sums the
       potential increments of every element, theirs included
     - as found
   * - AS04
     - an apex that stops grows in that step (type "just stopped") but is not segmented: segmentation takes the
       emerged apices only, so its last elongation stays in the apex and forms no lateral
     - as found
   * - AS05
     - a first-order root's radius is drawn as :math:`|\mathcal{N}|`; a lateral's is not folded, a negative draw
       giving no lateral (its diameter below Dmin), and is capped by its bearer's
     - as found
   * - AS06
     - the seminal roots are emitted at the nodal roots' rate ER (one every 1/ER from the start); ``n_seminal_roots`` counts the primary
     - as found
   * - AS07
     - the segments' angles, :math:`\mathcal{N}(0°, 5°)`, may be negative; the laterals' are folded
       (:math:`|\mathcal{N}|`)
     - as found
   * - AS08
     - a seedling root's radius and ``angle_down`` and the radius and ``angle_down`` of a lateral formed on its first
       element are drawn from the same key and stream names (``lateral_radius``, ``lateral_angle_down``): they share
       their standard normal value; an uncut apex whose primordium was too thin draws the same value at its next site
     - as found
   * - AS09
     - the pipe model keeps the radius unless the pipe radius exceeds it by more than 0.1 %: a radius never decreases
     - as found
