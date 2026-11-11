=========
Equations
=========

The rules of ArchiSimple (Pagès et al., 2014) as ``openalea.archisimple`` computes them, step by step, with the
functions that compute them. The code works on arrays (one value per root element) and writes each rule as masked
branches, which hides the equations: they are written here. Unless another module is named, the functions are in
``openalea.archisimple.architecture``, most of them steps of the component ``RootArchitecture``.

Pagès L., Bécel C., Boukcim H., Moreau D., Nguyen C., Voisin A.-S. (2014). Calibration and evaluation of ArchiSimple,
a simple model of root system architecture. *Ecological Modelling* 290, 76–84.

**Notation.** A root system is a tree of elements: segments and apices (an apex is the tip of a root axis). An element
:math:`e` has a length :math:`l_e`, a radius :math:`r_e` and a diameter :math:`d_e = 2 r_e`, a volume :math:`V_e` and a
structural mass :math:`m_e`. :math:`\Delta t` is the time step (s), :math:`f_e` the element's temperature factor and
:math:`\Delta\tau_e = f_e\,\Delta t` its thermal time step (s at the reference temperature). The superscript
:math:`0` marks a value at the step's start (``initial_length``, ``initial_radius``), :math:`\text{pot}` a value after
the potential growth (``potential_length``, ``potential_radius``). Parameters keep the names of the code, which are
the paper's symbols where it has them (``EL``, ``GDs``, ``LDs``, ``IPD``, ``RMD``, ``CVDD``, ``Dmin``, ``SGC``).

A call of the component runs four stages (``RootArchitecture.schedule()``):

======================= ====================================================================
stage                   steps
======================= ====================================================================
potential               ``_initial_length``, ``_potential_length``, ``_theoretical_radius``
actual                  ``_length``
segmentation            ``_dist_to_ramif``, ``_nodal_axes_emerged``
postsegmentation        ``_distance_from_tip``, ``_root_hair_length`` (empty here),
                        ``_living_struct_mass``, ``_placement``
======================= ====================================================================


Time and temperature
====================

**The temperature factor** (``temperature_modification``, computed in ``RootArchitecture._initial_length``), from the
soil temperature :math:`T` in contact with the element, with :math:`x = A\,(T - T_\text{ref}) + B`:

.. math::

   f = P_\text{ref}\; x^{\,1 - C}\; x^{\,C (T - T_\text{ref})/10},

:math:`P_\text{ref}` the parameter ``process_at_T_ref``. With :math:`C = 0` and :math:`B = 1` the factor is linear
(thermal time); with :math:`C = 1`, :math:`A = 0`, :math:`B > 1` a Q10; with :math:`C = 1`, :math:`A < 0`,
:math:`B > 0` a bell shape (Parent et al., 2010, as cited in the code). :math:`f = 0` when :math:`C` is neither 0 nor 1,
or when :math:`C = 1` and :math:`x < 0`; otherwise :math:`f` is clipped at 0 from below. The defaults
(:math:`T_\text{ref} = 0`, :math:`A = 0.05`, :math:`B = 0`, :math:`C = 0`) give :math:`f = 0.05\,T`, 1 at 20 °C and 0.75
at the default soil temperature, 15 °C. An apex of zero length takes its parent's soil temperature before the factor
is computed (an apex borne by another model's element, below, keeps its own).

**Clocks** (``Clocks``): each element counts the actual and the thermal time since five events (the primordium's
formation, the emergence, the cells' formation, the growth's stop, the death). A clock that runs advances by
:math:`\Delta t` (actual) and :math:`\Delta\tau_e` (thermal) per step. Where the code recovers an actual time from a
thermal one (``RootArchitecture._actual_time``),

.. math::

   t = \begin{cases} \tau / f & f > 0 \\ 0 & f = 0. \end{cases}


Emission of the first-order roots
=================================

**The seedling** (``RootArchitecture.seedling``, ``_emergence_events``). A plant starts with a base segment of length
``initial_segment_length`` and radius :math:`D_\text{ini}/2`, which stands for the seed, and the primary root's apex
(length ``initial_apex_length``) as its successor. The seminal and nodal (adventitious) roots are primordia branched on
the base, each with an emergence delay in thermal time:

.. math::

   \tau^\text{sem}_k = \frac{k}{ER}, \quad k = 1, \dots, n_\text{sem} - 1, \qquad
   \tau^\text{nod}_k = t_\text{nod} + \frac{k}{ER}, \quad k = 0, \dots, n_\text{nod} - 1,

:math:`n_\text{sem}` (``n_seminal_roots``) counting the primary root, :math:`n_\text{nod}` the
``n_adventitious_roots``, :math:`t_\text{nod}` the ``starting_time_for_adventitious_roots_emergence``. A table of
events (``input_file_path``, ``*_roots_events_file``: delays and numbers of roots per event) replaces these delays
when it exists and the events are not forced; this is RhizoDep's extension.

Each seminal or nodal root draws, from its own key (see *Random draws* below), its radius around the mean
:math:`\bar r = \rho\,D_\text{ini}/2` (:math:`\rho` the ``D_sem_to_D_ini_ratio`` or ``D_adv_to_D_ini_ratio``):

.. math::

   r = \left|\mathcal{N}(\bar r,\ \text{CVDD}\,\bar r)\right|

(:math:`\bar r` itself when ``random`` is off), its ``angle_down`` :math:`|\mathcal{N}(60°, 10°)|`
(``base_root_insertion_angle``, ``base_root_insertion_angle_deviation``), its ``azimuth``
:math:`|\mathcal{N}(180°, 180°)|` (seminal) or :math:`|\mathcal{N}(0°, 180°)|` (nodal) (``seminal_root_azimuth``,
``adventitious_root_azimuth``, ``base_root_azimuth_deviation``), and its ``angle_roll`` is 5°.

The seedling's masses: :math:`V = \pi r^2 l` (a nodule :math:`\tfrac{4}{3}\pi r^3`), :math:`m = V \rho_\text{new}`
(``new_root_tissue_density``), its living mass :math:`m` (``_initial_values``).


On another model's plant: anchors and sites
===========================================

When another model builds the plant too (a shoot model's seed, crown and phytomers), ArchiSimple grows its roots
there by three declarations; without them (one plant of roots only) it is unchanged.

**Its entities** (``RootArchitecture.entities = {"label": ("RootSegment", "RootApex")}``): metafspm's ``EntityView``.
The component's steps see its roots only: their arrays, folds, orders and sums per plant. A root borne by another
model's element is a base of the view (its parent is outside it).

**An anchor** (``root_anchor``, a per-plant parameter: a selector of metafspm's ``MPG.find_anchor``, e.g.
``{"label": "Seed"}``, with its optional ``scale``, ``where``, ``first``, and ``edge``). ``initiate_plant`` hangs the
base segment on that vertex (``'+'`` by default, or ``'<'``), and the seedling's seminal and nodal roots ``'+'`` on
it instead of on the base segment; their emergence delays, draws and values are the seedling's. The vertex is another
initiator's, built before (the plant model's ``initiators`` in order).

**Sites** (``RootArchitecture._nodal_axes_emerged``). Another component of the plant model (a rule: e.g. N nodal
roots per emerged leaf, on its axis' first phytomer) writes ``nodal_axes_requested`` :math:`R_s`, the cumulative
number of root axes asked for on each Phytomer :math:`s`; the component keeps ``nodal_axes_emerged`` :math:`E_s`. At
each call it grows

.. math::

   n_s = \lfloor R_s \rfloor - E_s

new axes on each site with :math:`n_s \ge 1` and a bearer (``data_structure.bearer``: the element at the site's node, its last
along its axis; a site without one keeps its request), then :math:`E_s \leftarrow E_s + n_s`: a request is never lost nor replaced, a lowered one
grows nothing. Each new axis is an Axis, GrowthUnit, Phytomer and Organ of its plant (as the seedling's roots), its
apex a nodal primordium ``'+'`` on the bearer, with the seedling's nodal roots' values: its radius
:math:`|\mathcal{N}(\bar r, \text{CVDD}\,\bar r)|`, :math:`\bar r = \rho_\text{nod}\,D_\text{ini}/2`, its
``angle_down`` and ``azimuth`` drawn as theirs, its growth duration a main root's (:math:`\gamma`), no emergence
delay: it emerges at the next potential growth, ``axis_type`` nodal. The scale of the sites is the Phytomer
(``SITE``): a declaration's place is the class's, not a scenario's.

**Placement.** A root borne by another model's element starts at that element's end (its ``x2``, ``y2``, ``z2``: one
variable for every element, the other model placing its own, topological: each element's base at its parent's end),
heading down in its plant's frame; the elasticity's reference radius is the plant's first base's (its collar). A root
grown on a site starts on its bearer's end, the site's node: the end of its phytomer's last element along its axis (metafspm's
``data_structure.position("Phytomer", at="end")``, from the elements' topological ends, whatever the axes' inclination; a shoot
model may draw the elements elsewhere, its display ends: Adel's turtle draws a hidden element on the top of the
visible parts below it, while the node of a phytomer of the tillering zone is on the crown).


Determinism: growth and life durations
======================================

An apex grows during a growth duration and its root lives a life duration after the growth stopped, both in thermal
time, both set when the element forms, from its diameter (``seedling``, ``_nil_values``, ``_diameter_term``,
``_dist_to_ramif``):

.. math::

   GD = \text{GDs}\; d^2\; \gamma, \qquad LD = \text{LDs}\; d^{\,\varepsilon}\; \rho_\text{new},

:math:`\gamma` the ``main_roots_growth_extender`` for the first-order roots (the base, the primary, the seminal and
nodal roots; 100 by default, 1 in the parameter sets but ``WHEAT``) and 1 for the laterals (``growth_duration_rule =
"simple"``; the hook ``lateral_growth_duration_factor`` returns 1); :math:`\varepsilon` the
``life_duration_diameter_exponent``: 1 by default (RhizoDep's), 2 in the parameter sets (Pagès et al., 2014, Eq. 3).


The apices: emergence and elongation
====================================

``RootArchitecture._potential_length`` sorts each apex into one branch, on its state at the step's start, and computes
its potential length. The elongation of an apex of radius :math:`r` during a thermal time :math:`\tau`
(``RootArchitecture.elongated_length``) is

.. math::

   l^\text{pot} = l_\text{start} + \text{EL}\; d\; \tau .

.. list-table::
   :header-rows: 1
   :widths: 22 38 40

   * - branch
     - condition
     - potential length
   * - seminal or nodal primordium emerges
     - :math:`\tau_\text{form} + \Delta\tau \ge \tau^\text{em}` (its own delay)
     - :math:`l^0 + \text{EL}\,d^0\,\tau_e`, with :math:`\tau_e = \min(\tau_\text{form} + \Delta\tau - \tau^\text{em},\ \Delta\tau)`
   * - lateral primordium emerges
     - :math:`\tau_\text{form} + \Delta\tau >` ``emergence_delay``
     - the same, with ``emergence_delay`` for :math:`\tau^\text{em}`
   * - growing
     - :math:`\tau_\text{em} + \Delta\tau < GD`
     - :math:`l + \text{EL}\,d\,\Delta\tau`
   * - just stopped
     - otherwise, if :math:`\tau_\text{stop} + \Delta\tau < LD`
     - :math:`l + \text{EL}\,d\,(\Delta\tau - \tau_s)` when :math:`\Delta\tau - \tau_s \ge 0`, else :math:`l^0`
   * - stopped
     - the same, already stopped
     - unchanged
   * - just dead
     - otherwise
     - unchanged
   * - dead
     - the same, already dead
     - unchanged

:math:`\tau_\text{form}`, :math:`\tau_\text{em}`, :math:`\tau_\text{stop}` are the thermal times since the
primordium's formation, the emergence and the stop; :math:`\tau_s = \tau_\text{em} + \Delta\tau - GD` is the thermal
time the apex has been stopped at the step's end, and its clock of the stop starts there. A just-dead apex's clock of
the death starts at :math:`\tau_\text{stop} + \Delta\tau - LD`. The emerging primordia take the type "emerged" at once
(the architecture is not resource-limited); in actual growth, a primordium whose length increased is marked emerged
and its time since emergence is the :math:`\tau_e` above.


The segments: stop, death and secondary growth
==============================================

``RootArchitecture._theoretical_radius`` treats the segments, children before parents (``data_structure.fold``, up the tree).

**Stop.** A segment takes its axis apex's type "just stopped" or "stopped".

**Death.** A segment whose children are all dead (just dead or dead) is just dead, then dead; its time since death is
the smallest of its dead children's.

**Secondary growth** (with ``radial_growth`` on), the pipe model: from the children's radii, those of its successor
(``<``) and of its laterals (``+``, of positive length, nodules excluded),

.. math::

   r^\text{pipe} = \sqrt{\sum_{c\,\in\,\text{successor}} r_c^2 \;+\; \text{SGC} \sum_{c\,\in\,\text{laterals}} r_c^2},
   \qquad
   r^\text{theo} = \begin{cases} r^0 & r^\text{pipe} - r^0 \le \epsilon\,r^0 \\ r^\text{pipe} & \text{otherwise,}
   \end{cases}

:math:`\epsilon` the ``pipe_model_threshold`` (:math:`10^{-3}`), the children's radii being their own theoretical radii of the same step (an apex's is its radius). The potential
radius is the theoretical one (``RootArchitecture.limited_potential_radius``): the radius never decreases. With
``SGC = 0`` a segment keeps the radius of its successor and the laterals do not thicken it.


Actual growth and the satisfaction coefficient
==============================================

**The satisfaction coefficient** (``RootArchitecture.satisfaction_coefficient``), per plant :math:`p`: the structural
mass offered to growth in the step, :math:`M_p = \dot M_p\,\Delta t` (:math:`\dot M_p` the Plant-scale input
``struct_mass_input``, a rate in g s⁻¹, infinite by default), over the potential growth's demand,

.. math::

   D_p = \sum_{e \in p} \rho_e \left[V(r^\text{pot}_e, l^\text{pot}_e) - V(r^0_e, l^0_e)\right], \qquad
   SC_p = \begin{cases} 1 & D_p \le 0 \\ \min\left(1,\ \max(M_p, 0)/D_p\right) & \text{otherwise,} \end{cases}

:math:`\rho_e` the element's tissue density (``RootArchitecture.tissue_density``: ``root_tissue_density`` on the
first-order roots, ``new_root_tissue_density`` on the laterals and nodules, both per plant) and :math:`V` the volume
of ``RootArchitecture._volume`` (a cylinder :math:`\pi r^2 l`, a sphere for a nodule).

**Growth** (``RootArchitecture._length``): every element except the stopped, just-dead and dead ones grows by its
potential increments times its plant's coefficient,

.. math::

   l = l^0 + SC_p\,(l^\text{pot} - l^0), \qquad r = r^0 + SC_p\,(r^\text{pot} - r^0), \qquad
   V = V(r, l), \quad m = \rho V, \quad \Delta m = \rho\,(V - V_\text{before}),

``struct_mass_produced`` being :math:`\Delta m`. Its elongation :math:`\Delta l = l - l^0`; its elongation rate
:math:`\Delta l / \Delta t`, or :math:`\Delta l / (\tau_e / f)` for a primordium that emerged within the step
(:math:`0 < \tau_e < \Delta t`). An apex's distance to its last branching grows by :math:`\Delta l`. The apices whose
potential length exceeded their initial one are marked for segmentation (``step_elongating``).


Segmentation
============

``RootArchitecture._dist_to_ramif`` cuts each emerged apex marked for segmentation, of length :math:`L`, into segments
of length :math:`S` (``segment_length``) and a new apex:

.. math::

   n = \begin{cases} 0 & L \le S \\ \lfloor L/S \rfloor & L/S \notin \mathbb{N} \\ L/S - 1 & L/S \in \mathbb{N}
   \end{cases}, \qquad l_\text{apex} = L - n S .

The apex becomes the first segment (length :math:`S`); :math:`n - 1` new segments and a new apex of length
:math:`l_\text{apex}` follow it along the axis (``<``). Each new element has its apex's radius (as its radius, original
and initial radius) and its apex's other values (the ``COPIED`` variables), but:

- its volume :math:`\pi r^2 l` and mass :math:`\rho\,\pi r^2 l`; the amounts in ``SHARED`` (``initial_struct_mass``,
  ``struct_mass_produced``) shared by the mass fraction :math:`m_\text{element} / m_\text{apex after growth}`;
- its distance to the last branching: the apex's :math:`\delta` for the new apex, :math:`\delta - (L - kS)` for the
  :math:`k`-th element of the chain (the first segment :math:`k = 1`);
- the mean age of its cells. With :math:`l^0` the apex's length before growth, :math:`\Delta l` its elongation,
  :math:`v` its elongation rate and :math:`a^0` its cells' age, the first segment's

  .. math::

     a_1 = \frac{l^0\,(a^0 + \Delta t) + (S - l^0)\,\bar a}{S}, \qquad
     \bar a = \frac{1}{2}\left(\frac{\Delta l}{v} + \frac{l_\text{apex} + (n - 1) S}{v}\right),

  the :math:`k`-th segment's :math:`\tfrac{1}{2}\left[(l_\text{apex} + (n - k) S)/v + (l_\text{apex} + (n - k - 1) S)
  /v\right]`, the new apex's :math:`l_\text{apex}/(2v)` (the elongation spread at a constant rate); the thermal ages
  are the same with :math:`\Delta t f` and :math:`\bar a f`. An apex too short to be cut takes
  :math:`a = [l^0 (a^0 + \Delta t) + (L - l^0)\,\Delta l/(2v)]/L`;
- its angles: one draw per cut apex and step, shared by all its new elements, ``angle_down`` and ``angle_roll``
  :math:`\mathcal{N}(0°, 5°)` (``segment_angle_down_deviation``, ``segment_angle_roll_deviation``; 0 when ``random``
  is off).


Branching
=========

**The sites** (``_dist_to_ramif``): the cut apices (their first segment) and the uncut ones that elongated, if they
bear no child yet, and every new element of the chains. A site may bear a lateral primordium when its distance to the
last branching :math:`\delta` exceeds the inter-primordia distance:

.. math::

   \delta > \text{IPD} \;\Rightarrow\; \delta \leftarrow \delta - \text{IPD},

the position being used whether the primordium forms or not. With ``root_order_limitation`` on, no site of order
:math:`o` bears one when :math:`o + 1 >` ``root_order_treshold``.

**The lateral's diameter**, drawn around a mean set by its bearer's diameter :math:`d`:

.. math::

   \bar d_\text{lat} = D_\text{min} + \text{RMD}\,(d - D_\text{min}), \qquad
   d_\text{lat} = \min\left(\mathcal{N}(\bar d_\text{lat},\ \text{CVDD}\,\bar d_\text{lat}),\ d\right),

(the code draws the radius, :math:`\bar r = (r - D_\text{min}/2)\,\text{RMD} + D_\text{min}/2`). The primordium forms
when :math:`d_\text{lat} \ge D_\text{min}`.

**The primordium** starts with zero length, the type "before emergence", the order :math:`o + 1`, its mother's soil
temperature (the input's ``on_grow="inherit"``, until its provider writes it), its growth and life durations (above), the time since its formation
:math:`(\delta - \text{IPD})/v` (0 when the site did not elongate), and the angles ``angle_down``
:math:`|\mathcal{N}(45°, 10°)|` on a first-order bearer, :math:`|\mathcal{N}(70°, 10°)|` beyond
(``lateral_insertion_angle_on_first_order``, ``lateral_insertion_angle_on_higher_orders``,
``lateral_insertion_angle_deviation``), ``angle_roll`` :math:`|\mathcal{N}(5°, 5°)|` (``lateral_angle_roll``,
``lateral_angle_roll_deviation``); its bearer takes the ``angle_roll`` :math:`|\mathcal{N}(120°, 10°)|`
(``lateral_bearer_roll``, ``lateral_bearer_roll_deviation``). With ``random`` off, the means.

**Nodules** (with ``nodules`` on, RhizoDep's extension): on the last segment of each cut apex, when it then bears
fewer than two children and a uniform draw is below ``nodule_formation_probability``. A nodule is a segment of order
:math:`o + 1`, ``angle_down`` 90° (``nodule_insertion_angle``), its radius and length its bearer's radius, its volume
:math:`\tfrac{4}{3}\pi r^3` and its structural mass :math:`V \rho_\text{new}` times ``struct_mass_C_content``.


After growth
============

**Distance from the tip** (``RootArchitecture._distance_from_tip``), along the successors from the tips: an apex's, a
nodule's or a segment's without successor is its length; another segment's its successor's plus its length. It is
computed as a reverse cumulative sum of the lengths along each axis (the ``<`` chains, ``data_structure.chain_scan(...,
reverse=True, cut=...)``), the chains cut after each apex and each nodule, so that the sum restarts there; the terms
are added in the same order as the former fold up the tree, so the values are the same bits. Each element's
``axis_apex_id`` is its axis' apex: the node id of the tip its scan starts from, carried by the same scan.

**Living mass** (``RootArchitecture._living_struct_mass``): the structural mass, 0 for a dead or just-dead element;
the plant's total its sum (``total_living_struct_mass``).


Placement and gravitropism
==========================

``RootArchitecture._placement`` places every element at each call (unless the setting ``placement`` is off), by
``openalea.metafspm.kernels.follow_parents``: PlantGL's turtle (``PglTurtle``) as RhizoDep's drawing used it,
computed without PlantGL. ``openalea.archisimple.drawing.positions`` places a recorded root system with the same
function. A frame is a heading :math:`\mathbf{H}` and an up :math:`\mathbf{U}`, its left
:math:`\mathbf{L} = \mathbf{U} \times \mathbf{H}`. :math:`R(\mathbf{a}, \theta)` rotates by :math:`\theta` about the
unit axis :math:`\mathbf{a}` (Rodrigues, ``_rotate``):

.. math::

   R(\mathbf{a}, \theta)\,\mathbf{v} = \mathbf{v}\cos\theta + (\mathbf{a} \times \mathbf{v})\sin\theta
   + \mathbf{a}\,(\mathbf{a}\cdot\mathbf{v})(1 - \cos\theta).

**A plant's base frame:** its position the planting table's :math:`(x, y, z)` (:math:`z` negative: its sowing
depth); :math:`\mathbf{H}_0 = (0, 0, -1)`, :math:`\mathbf{U}_0 = (-1, 0, 0)` (the turtle turned down by 180°), rolled
right by the plant's ``rotation`` :math:`\phi`: :math:`\mathbf{U}_0 \leftarrow R(\mathbf{H}_0, -\phi)\,\mathbf{U}_0`.

**Each element**, in pre-order (a parent before its children), starts from its parent's end and final frame (the
base: from the plant's frame) and applies:

1. ``rollL(azimuth)``: :math:`\mathbf{U} \leftarrow R(\mathbf{H}, \alpha)\,\mathbf{U}`, the ``azimuth``
   :math:`\alpha` (non-zero only for the seminal and nodal roots);
2. ``down(angle_down)``: :math:`\mathbf{H} \leftarrow R(\mathbf{L}, \beta)\,\mathbf{H}`,
   :math:`\mathbf{U} \leftarrow R(\mathbf{L}, \beta)\,\mathbf{U}`;
3. ``rollL(angle_roll)``, as 1.;
4. the tropism towards :math:`\mathbf{T} = (0, 0, -1)`, when the elasticity :math:`\varepsilon_e` and the length are
   not zero: the whole frame turned about :math:`\mathbf{H} \times \mathbf{T}` by
   :math:`\varepsilon_e \arccos(\mathbf{H}\cdot\mathbf{T})` (none when :math:`|\mathbf{H} \times \mathbf{T}| \le
   10^{-12}`);
5. forward: its start :math:`\mathbf{p}`, its end :math:`\mathbf{p} + l\,\mathbf{H}`.

The elasticity is the plant's ``gravitropism`` :math:`g` (0.06 by default) times the element's original radius over
its plant base's:

.. math::

   \varepsilon_e = g\;\frac{r^\text{orig}_e}{r^\text{orig}_\text{base}} .

The step writes ``x1``, ``y1``, ``z1`` (start), ``x2``, ``y2``, ``z2`` (end), ``heading_*`` and ``up_*`` (the frame
after the tropism). ``triangles()`` (metafspm's default) draws each element as a slim cylinder from them, with its
current radius.


Random draws
============

Every draw is a pure function of an element's lineage key and of a stream name (``openalea.metafspm.data_structure.random_streams``:
64 random bits by a hash of the key, the stream, a step and a draw number; ``normal`` by Box–Muller
on two uniform draws). The keys (52 bits, exact in a float array):

.. math::

   k_\text{base} = \text{bits}(\mathrm{random\_choice};\ \text{"seed"}) \gg 12, \qquad
   k_\text{child} = \text{bits}(k_\text{parent};\ \text{"lineage"},\ \text{edge},\ \text{rank}) \gg 12

(``seed_keys``, ``child_keys``; edge 0 for ``<``, 1 for ``+``, 2 for ``/``; rank the child's rank among the parent's children of that
edge created at once; a nodule has rank 1 on its site). The streams: ``azimuth``, ``lateral_angle_down``,
``lateral_radius`` (the seedling's roots, by their own key; the primordia, by their site's key), ``segment_angle_down``,
``segment_angle_roll`` (by the cut apex's key), ``bearer_angle_roll``, ``lateral_angle_roll``, ``nodule`` (by the
site's key). A nodal axis on a site (another model's Phytomer) is keyed by the site's key, the child ``/`` of its
plant's key :math:`k_\text{base}` of rank the site's among its plant's Phytomers (by their ids), then by its rank on
the site (``+``, :math:`E_s` for the first of a request). A plant's draws therefore depend neither on the order the elements are visited nor on the other plants of
its population.


Parameter sets
==============

``openalea.archisimple.parameter_sets.archisimple`` converts the paper's units (Pagès et al., 2014, Table 3) to the
component's: :math:`D_\text{ini}`, :math:`D_\text{min}`, IPD from mm to m; EL from mm mm⁻¹ day⁻¹ to s⁻¹
(:math:`\div 86400`); GDs from day mm⁻² to s m⁻² (:math:`\times 86400 \times 10^6`); LDs from day mm⁻² (g cm⁻³)⁻¹
(:math:`\times 86400`: the factors from mm² to m² and from g cm⁻³ to g m⁻³ cancel); the tissue density
from g cm⁻³ to g m⁻³ (:math:`\times 10^6`); ER from day⁻¹ to s⁻¹; the delays from days to s. It sets the life duration's
exponent to 2, the main roots' extender to 1, the ratios of the first-order roots' diameters to :math:`D_\text{ini}` to
1, and ``radial_growth`` on when SGC is positive. ``PEA``, ``MAIZE`` and ``PEACH`` are the paper's calibrations;
``WHEAT`` is RhizoDep's calibration of winter wheat (cv. Soissons) in Wheat-BRIDGES, in this form. ``WHEAT_ON_A_SHOOT``
is ``WHEAT`` for a plant whose seed and crown are a shoot model's: six roots from the seed (``n_seminal_roots``,
the primary root included; wheat has five or six: Kirby, 2002; Manske and Vlek, 2002) and none of the seedling's own
nodal roots (``n_adventitious_roots`` 0: the sites grow them); the plant's scenario adds its ``root_anchor``. The
insertion angles and azimuths of the seminal and nodal roots are the component's defaults, without a source.
