"""
ArchiSimple (Pagès et al., 2014), the root system architecture, as a metafspm StructuralComponent, C-free: the
development of the root system (its apices' potential growth, durations and emergences, the pipe model, segmentation
and lateral primordia, deaths), its growth the potential one times a satisfaction coefficient. RhizoDep's RootGrowth
(openalea.rhizodep.growth) specialises it, its growth limited by resources, with root hairs. Ported from RhizoDep's
root growth (its original RootGrowthModel).

RhizoDep's extensions of ArchiSimple, kept as options (settings, one value for a population): nodules (`nodules`), the
emergence of seminal and nodal roots from tables of events (`input_file_path`, `*_roots_events_file`); and the
temperature's effect on development (the input `soil_temperature`, from a soil model or a forcing).

    table = planting([Planting()], MyModel, {"D_ini": 7e-4, "n_adventitious_roots": 50})       # metafspm's planting

with MyModel.initiators = (RootArchitecture,): each plant's seedling is built by initiate_plant, its
parameters the class defaults overridden by the plant's scenario.

The plant's structure, in the MPG:

    Plant
     ├─ Axis (RootAxis)  the primary root        GrowthUnit ─ Phytomer ─ Organ (RootInternode), its `<` chain of
     │                                           SubOrgans: the base segment (the collar, the seed's place), the apex
     ├─ Axis             each seminal root       its Organ's first SubOrgan, its apex, branched (+) on the base
     └─ Axis             each nodal root         the same; or '+' on a site's bearer (below)

On a plant another model builds too (a shoot model's seed, crown and phytomers), the component sees its roots only
(`entities`, metafspm's EntityView); with the plant's `root_anchor` (a selector of MPG.find_anchor, e.g.
{"label": "Seed"}) the base segment and the seedling's roots hang '+' on that vertex; and the nodal roots a rule
component asks for on the phytomers (`nodal_axes_requested`, cumulative) grow '+' on each phytomer's bearer (its
first SubOrgan), their number kept (`nodal_axes_emerged`): sites.

A lateral root is an Organ of its bearer's Axis, its first SubOrgan branched (+) on its bearer's segment. Every
element is a SubOrgan (a RootSegment, or a RootApex for an axis' tip), carrying the variables below; elements are
identified by their MPG ids. Their random draws are keyed by their lineage `key`: a pure function of
their place in their plant, so independent of the visiting order and of the other plants of a population.

Every call ends by placing the elements (`_placement`, metafspm's follow_parents: rhizodep's drawing, PlantGL's
turtle without PlantGL): each element's start `x1`, `y1`, `z1`, its end `x2`, `y2`, `z2` and its frame, from its plant's
position (z: minus its sowing depth) and rotation, its angles and its `gravitropism`. Hence `triangles()` (metafspm's
slim cylinders) for light models and drawings, and positions for couplings with a soil grid.

Codes: `type` (TYPE_*), `lateral_root_emergence_possibility` (EMERGENCE_*), `axis_type` (AXIS_*), integers.
"""
import os
from dataclasses import dataclass, fields
from math import floor, pi

import numpy as np
import pandas as pd

from openalea.metafspm.coupling.component import (NewComplexes, NewNodes, StructuralComponent, input_variable,
                                                   parameter, planting_variable, setting, state_variable)
from openalea.metafspm.coupling.geometry import follow_parents, roll_right
from openalea.metafspm.data_structure import random_streams
from openalea.metafspm.data_structure.random_streams import child_keys, plant_keys
from openalea.metafspm.data_structure.configs import PropsConfig, ScalesConfig
from openalea.metafspm.solve.decorator import actual, postsegmentation, potential, segmentation

SubOrgan = ScalesConfig.SubOrgan
NII, NIE, DESCRIPTOR, MASSIC = "NonInertialIntensive", "NonInertialExtensive", "descriptor", "massic_concentration"
BY = "model_growth"

# RhizoDep's element types (its type_* parameters)
TYPE_BASE = 1
TYPE_SEMINAL_BEFORE_EMERGENCE = 3
TYPE_ADVENTITIOUS_BEFORE_EMERGENCE = 5
TYPE_BEFORE_EMERGENCE = 6
TYPE_EMERGED = 7
TYPE_STOPPED = 8
TYPE_JUST_STOPPED = 9
TYPE_DEAD = 10
TYPE_JUST_DEAD = 11
TYPE_NODULE = 12

# lateral_root_emergence_possibility (RhizoDep's 'Impossible' / 'Possible')
EMERGENCE_IMPOSSIBLE, EMERGENCE_POSSIBLE = 0, 1
# axis_type (RhizoDep's 'seminal' / 'nodal' / 'lateral')
AXIS_SEMINAL, AXIS_NODAL, AXIS_LATERAL = 0, 1, 2


EVENTS = ("primordium_formation", "emergence", "cells_formation", "growth_stopped", "death")


class Clocks:
    """
    The elements' actual and thermal times since events (actual_time_since_<event>, thermal_time_since_<event>),
    copied from a step's arguments and advanced together: the actual time by the time step, the thermal one by the
    time step times the temperature factor.
    """

    def __init__(self, arguments: dict, events=EVENTS):
        self.actual = {event: np.array(arguments[f"actual_time_since_{event}"], dtype=float) for event in events}
        self.thermal = {event: np.array(arguments[f"thermal_time_since_{event}"], dtype=float) for event in events}

    def advance(self, selected, time_step, thermal_time_step, *events):
        for event in events:
            self.actual[event][selected] += time_step
            self.thermal[event][selected] += thermal_time_step[selected]

    def outputs(self) -> dict:
        """{"actual_time_since_<event>": values, "thermal_time_since_<event>": values, ...}, for a step's return."""
        return {name: values for event in self.actual for name, values in (
            (f"actual_time_since_{event}", self.actual[event]), (f"thermal_time_since_{event}", self.thermal[event]))}


def temperature_modification(soil_temperature, process_at_T_ref, T_ref, A, B, C):
    """
    The factor of a process at *soil_temperature* (°C), RhizoDep's Model.temperature_modification: the process at
    T_ref times (A (T - T_ref) + B)^(1 - C) (A (T - T_ref) + B)^(C (T - T_ref) / 10); C = 0 and B = 1: a linear
    increase (thermal time); C = 1, A = 0, B > 1: a Q10; C = 1, A < 0, B > 0: a bell shape (Parent et al., 2010).
    0 when C is neither 0 nor 1, or when C = 1 and A (T - T_ref) + B < 0.
    """
    x = A * (soil_temperature - T_ref) + B
    modified = process_at_T_ref * x ** (1 - C) * x ** (C * (soil_temperature - T_ref) / 10.)
    return np.where(((C != 0) & (C != 1)) | ((C == 1) & (x < 0.)), 0., np.maximum(modified, 0.))


@dataclass
class RootArchitecture(StructuralComponent):
    """
    The root architecture of rhizodep, C-free (ArchiSimple; Pagès et al., 2014): the apices' development (their
    elongation from their diameter, growth durations, emergences, stops and deaths), the pipe model, segmentation
    and lateral primordia; growth is the potential growth times the plant's satisfaction coefficient. RootGrowth
    adds the limitation by resources.
    """
    # --- Inputs ---
    soil_temperature: float = input_variable(unit="°C", description="soil temperature in contact with roots",
                                             value_comment="without a soil model or a forcing, its default; a new "
                                                           "element its mother's until its provider writes it",
                                             by="model_soil", default=15, scale=SubOrgan, on_grow="inherit")

    # --- State variables, declared by RhizoDep ---
    type: int = state_variable(unit="", description="Example segment type provided by root growth model",
                               kind=NII, default=1, scale=SubOrgan, dtype="int")
    root_order: int = state_variable(unit="", description="Example root segment's axis order computed by the "
                                                          "initiate_mtg method or provided as input",
                                     kind=DESCRIPTOR, default=1, scale=SubOrgan, dtype="int")
    key: int = state_variable(unit="dimensionless", description="The element's lineage key, its random draws' "
                                                                "identity: from its parent's, its edge and its rank",
                              value_comment="-1 as default when not assigned", kind=DESCRIPTOR,
                              default=-1, scale=SubOrgan, dtype="int")
    axis_apex_id: int = state_variable(unit="dimensionless", description="Node id (the MPG vertex) of the terminal "
                                                                         "apex of the root axis bearing the "
                                                                         "considered segment",
                                       value_comment="-1 as default when not assigned", kind=NII,
                                       default=-1, scale=SubOrgan, dtype="int")
    lateral_primordium_index: int = state_variable(unit="dimensionless", description="Node id of the lateral "
                                                                                     "primordium emerging on the "
                                                                                     "element", kind=NII,
                                                   default=-1, scale=SubOrgan, dtype="int")
    step_elongating: int = state_variable(unit="adim", description="Whether the element could elongate in the last "
                                                                   "actual growth (RhizoDep's "
                                                                   "step_elongating_elements)",
                                          kind=DESCRIPTOR, default=0, scale=SubOrgan, dtype="int")
    axis_type: int = state_variable(unit="", description="Example axis type provided by root growth model",
                                    kind=DESCRIPTOR, default=0, scale=SubOrgan, dtype="int")
    radius: float = state_variable(unit="m", description="Example root segment radius", kind=NII, weight="length",
                                   default=0.00035, scale=SubOrgan)
    length: float = state_variable(unit="m", description="Example root segment length", kind=NIE,
                                   default=0.003, scale=SubOrgan)
    initial_length: float = state_variable(unit="m", description="Example root segment length", kind=NIE,
                                           default=0.003, scale=SubOrgan)
    struct_mass: float = state_variable(unit="g", description="Example root segment structural mass",
                                        kind=NIE, default=0.000135, scale=SubOrgan)
    initial_struct_mass: float = state_variable(unit="g", description="Same as struct_mass but corresponds to the "
                                                                      "previous time step; it is intended to record "
                                                                      "the variation", kind=NIE,
                                                default=0.000135, scale=SubOrgan)
    living_struct_mass: float = state_variable(unit="g", description="Living structural mass of the element (with its "
                                                                     "root hairs in RootGrowth)",
                                               kind=NIE, default=0.0, scale=SubOrgan)
    distance_from_tip: float = state_variable(unit="m", description="Example distance from tip",
                                              kind=NII, weight="length", default=0.003, scale=SubOrgan)
    volume: float = state_variable(unit="m3", description="Initial volume of the collar element",
                                   kind=NIE, default=1e-09, scale=SubOrgan)
    struct_mass_produced: float = state_variable(unit="g", description="", unit_comment="of dry weight",
                                                 kind=NIE, default=0, scale=SubOrgan)
    thermal_time_since_emergence: float = state_variable(unit="s", description="", kind=NII, weight="length",
                                                         default=0, scale=SubOrgan)
    thermal_time_since_cells_formation: float = state_variable(unit="s",
                                                               description="Thermal time since tissue formation",
                                                               kind=NII, weight="length", default=0, scale=SubOrgan)
    actual_time_since_formation: float = state_variable(unit="s", description="", kind=NII, weight="length", default=0,
                                                        scale=SubOrgan)
    tissue_formation_time: float = state_variable(unit="day", description="", kind=NII, weight="length", default=0,
                                                  scale=SubOrgan)

    # --- State variables RhizoDep writes without declaring them ---
    actual_elongation: float = state_variable(unit="m", description="Length gained by the element during the time step",
                                              kind=NIE, default=0.0, scale=SubOrgan)
    actual_elongation_rate: float = state_variable(unit="m.s-1",
                                                   description="Elongation rate of the element during the time step",
                                                   kind=NIE, default=0.0, scale=SubOrgan)
    actual_potential_time_since_emergence: float = state_variable(unit="s", description="Time since the potential "
                                                                                        "emergence of the primordium",
                                                                  kind=NII, weight="length", default=0.0,
                                                                  scale=SubOrgan)
    actual_time_since_cells_formation: float = state_variable(unit="s", description="Time since the formation of the "
                                                                                    "element's cells",
                                                              kind=NII, weight="length", default=0.0, scale=SubOrgan)
    actual_time_since_death: float = state_variable(unit="s", description="Time since the death of the element",
                                                    kind=NII, weight="length", default=0.0, scale=SubOrgan)
    actual_time_since_emergence: float = state_variable(unit="s",
                                                        description="Time since the emergence of the element's axis",
                                                        kind=NII, weight="length", default=0.0, scale=SubOrgan)
    actual_time_since_growth_stopped: float = state_variable(unit="s", description="Time since the growth of the "
                                                                                   "element's axis stopped",
                                                             kind=NII, weight="length", default=0.0, scale=SubOrgan)
    actual_time_since_primordium_formation: float = state_variable(unit="s", description="Time since the formation of "
                                                                                         "the primordium",
                                                                   kind=NII, weight="length", default=0.0,
                                                                   scale=SubOrgan)
    angle_down: float = state_variable(unit="°", description="Insertion angle of the element relative to its parent's "
                                                             "direction (pitch)", kind=NII, weight="length",
                                       default=0.0, scale=SubOrgan)
    angle_roll: float = state_variable(unit="°", description="Roll of the element around its parent's direction",
                                       kind=NII, weight="length", default=0.0, scale=SubOrgan)
    azimuth: float = state_variable(unit="°", description="Roll of the parent's frame around its direction before the "
                                                          "element's pitch (angle_down): the direction a root leaves "
                                                          "the base in (the legacy's support's roll)",
                                    kind=DESCRIPTOR, default=0.0, scale=SubOrgan)
    dist_to_ramif: float = state_variable(unit="m",
                                          description="Length elongated by the apex since its last lateral primordium",
                                          kind=NII, weight="length", default=0.0, scale=SubOrgan)
    emergence_cost: float = state_variable(unit="mol of hexose",
                                           description="Hexose needed for a primordium's emergence",
                                           kind=NIE, default=0.0, scale=SubOrgan)
    emergence_delay_in_thermal_time: float = state_variable(unit="s", description="Thermal time before a seminal or "
                                                                                  "nodal primordium emerges",
                                                            kind=NII, weight="length", default=0.0, scale=SubOrgan)
    former_distance_from_tip: float = state_variable(unit="m",
                                                     description="Distance from the tip before the last growth",
                                                     kind=NII, weight="length", default=0.0, scale=SubOrgan)
    growth_duration: float = state_variable(unit="s", description="Thermal time during which the apex can grow",
                                            kind=NII, weight="length", default=0.0, scale=SubOrgan)
    initial_radius: float = state_variable(unit="m", description="Radius at the start of the time step",
                                           kind=NII, weight="length", default=0.0, scale=SubOrgan)
    lateral_root_emergence_possibility: int = state_variable(unit="adim", description="Whether a lateral primordium "
                                                                                      "may emerge on the element "
                                                                                      "(EMERGENCE_* codes)",
                                                             kind=DESCRIPTOR, default=0,
                                                             scale=SubOrgan, dtype="int")
    life_duration: float = state_variable(unit="s",
                                          description="Thermal time the element lives after its axis stopped growing",
                                          kind=NII, weight="length", default=0.0, scale=SubOrgan)
    original_radius: float = state_variable(unit="m", description="Radius of the element at its formation",
                                            kind=NII, weight="length", default=0.0, scale=SubOrgan)
    potential_length: float = state_variable(unit="m", description="Length of the element after its potential growth",
                                             kind=NIE, default=0.0, scale=SubOrgan)
    potential_radius: float = state_variable(unit="m", description="Radius of the element after its potential growth",
                                             kind=NII, weight="length", default=0.0, scale=SubOrgan)
    temperature_modification: float = state_variable(unit="adim",
                                                     description="Temperature factor of the element's thermal times",
                                                     kind=NII, weight="length", default=1.0, scale=SubOrgan)
    theoretical_radius: float = state_variable(unit="m",
                                               description="Radius the element would have from its axis' first radius",
                                               kind=NII, weight="length", default=0.0, scale=SubOrgan)
    thermal_potential_time_since_emergence: float = state_variable(unit="s", description="Thermal time since the "
                                                                                         "potential emergence of the "
                                                                                         "primordium",
                                                                   kind=NII, weight="length", default=0.0,
                                                                   scale=SubOrgan)
    thermal_time_since_death: float = state_variable(unit="s",
                                                     description="Thermal time since the death of the element",
                                                     kind=NII, weight="length", default=0.0, scale=SubOrgan)
    thermal_time_since_growth_stopped: float = state_variable(unit="s", description="Thermal time since the growth of "
                                                                                    "the element's axis stopped",
                                                              kind=NII, weight="length", default=0.0, scale=SubOrgan)
    thermal_time_since_primordium_formation: float = state_variable(unit="s", description="Thermal time since the "
                                                                                          "formation of the primordium",
                                                                    kind=NII, weight="length", default=0.0,
                                                                    scale=SubOrgan)
    struct_mass_input: float = input_variable(unit="g s-1", description="Rate of the structural mass offered to the "
                                                                        "root system's growth (ArchiSimple)",
                                              value_comment="infinite by default: no limitation", by="model_shoot",
                                              default=float('inf'), scale=ScalesConfig.Plant)

    # --- Sites: new root axes another model asks for on its entities (_nodal_axes_emerged) ---
    nodal_axes_requested: float = input_variable(unit="adim", description="The cumulative number of new root axes "
                                                                          "(nodal roots) asked for on each entity of "
                                                                          "the site location, borne by its bearer (its "
                                                                          "first SubOrgan, ds.bearer)",
                                                 value_comment="0 by default: no site; written by a rule component of "
                                                               "the plant model (e.g. N nodal roots per emerged leaf "
                                                               "on its axis' first phytomer); only its increases count",
                                                 by="model_shoot", default=0., scale=ScalesConfig.Phytomer)
    site_x: float = input_variable(unit="m", description="Where the root axes grown on each entity of the site "
                                                         "location start, x (the node the rule places them on)",
                                   value_comment="NaN by default: at the end of the site's bearer", by="model_shoot",
                                   default=np.nan, scale=ScalesConfig.Phytomer)
    site_y: float = input_variable(unit="m", description="Where the root axes grown on each entity of the site "
                                                         "location start, y", value_comment="NaN by default: at the "
                                                                                            "end of the site's bearer",
                                   by="model_shoot", default=np.nan, scale=ScalesConfig.Phytomer)
    site_z: float = input_variable(unit="m", description="Where the root axes grown on each entity of the site "
                                                         "location start, z", value_comment="NaN by default: at the "
                                                                                            "end of the site's bearer",
                                   by="model_shoot", default=np.nan, scale=ScalesConfig.Phytomer)
    nodal_axes_emerged: float = state_variable(unit="adim", description="The number of root axes grown on each entity "
                                                                        "of the site location, of those asked for "
                                                                        "(nodal_axes_requested)",
                                               kind=DESCRIPTOR, default=0., scale=ScalesConfig.Phytomer)

    life_duration_diameter_exponent: float = parameter(unit="adim", description="The exponent of the diameter in the "
                                                                                "life duration LDs·d^e·density: 1, "
                                                                                "RhizoDep's (its legacy and main "
                                                                                "branch); 2, ArchiSimple's (Pagès et "
                                                                                "al. 2014, Eq. 3, LDs then "
                                                                                "recalibrated)", by=BY, default=1.)

    # --- The elements' placement (_placement: their start, end and frame) ---
    x: float = planting_variable("x")
    y: float = planting_variable("y")
    z: float = planting_variable("z")
    rotation: float = planting_variable("rotation")
    x1: float = state_variable(unit="m", description="The element's start, x", kind=DESCRIPTOR,
                               default=0., scale=SubOrgan)
    y1: float = state_variable(unit="m", description="The element's start, y", kind=DESCRIPTOR,
                               default=0., scale=SubOrgan)
    z1: float = state_variable(unit="m", description="The element's start, z", kind=DESCRIPTOR,
                               default=0., scale=SubOrgan)
    x2: float = state_variable(unit="m", description="The element's end, x", kind=DESCRIPTOR,
                               default=0., scale=SubOrgan)
    y2: float = state_variable(unit="m", description="The element's end, y", kind=DESCRIPTOR,
                               default=0., scale=SubOrgan)
    z2: float = state_variable(unit="m", description="The element's end, z", kind=DESCRIPTOR,
                               default=0., scale=SubOrgan)
    heading_x: float = state_variable(unit="adim", description="The element's direction, x",
                                      kind=DESCRIPTOR, default=0., scale=SubOrgan)
    heading_y: float = state_variable(unit="adim", description="The element's direction, y",
                                      kind=DESCRIPTOR, default=0., scale=SubOrgan)
    heading_z: float = state_variable(unit="adim", description="The element's direction, z",
                                      kind=DESCRIPTOR, default=-1., scale=SubOrgan)
    up_x: float = state_variable(unit="adim", description="The element's frame's up, x (its roll)",
                                 kind=DESCRIPTOR, default=-1., scale=SubOrgan)
    up_y: float = state_variable(unit="adim", description="The element's frame's up, y", kind=DESCRIPTOR,
                                 default=0., scale=SubOrgan)
    up_z: float = state_variable(unit="adim", description="The element's frame's up, z", kind=DESCRIPTOR,
                                 default=0., scale=SubOrgan)

    # --- Plant-scale state ---
    total_living_struct_mass: float = state_variable(unit="g", description="Living structural mass of the root system",
                                                     unit_comment="of dry weight", kind="extensive",
                                                     default=0., scale=ScalesConfig.Plant)

    # --- Parameters ---
    D_ini: float = parameter(unit="m", description="Initial tip diameter of the primary root", by=BY, default=0.0008)
    LDs: float = parameter(unit="s m2 g-1",
                           description="Life duration per diameter (to its exponent) and tissue density",
                           unit_comment="with life_duration_diameter_exponent 1 (s m g-1 with 2); time equivalent at "
                                        "temperature of T_ref",
                           references="5000 day mm-1 g-1 cm3 (??)", by=BY, default=345600.0)
    ER: float = parameter(unit="s-1", description="Emission rate of adventitious roots",
                          unit_comment="time equivalent at temperature of T_ref", by=BY, default=2.3148148148148148e-06)
    n_seminal_roots: int = parameter(unit="adim", description="Maximal number of roots emerging from the base "
                                                              "(including primary and seminal roots)", by=BY, default=5)
    n_adventitious_roots: int = parameter(unit="adim", description="Maximal number of adventitious (nodal) roots "
                                                                   "emerging from the base", by=BY,
                                          default=10)
    random_choice: int = parameter(unit="adim", description="The random seed: the same seed repeats the same "
                                                            "simulation", by=BY, default=8)
    D_sem_to_D_ini_ratio: float = parameter(unit="adim", description="Proportionality coefficient between the tip "
                                                                     "diameter of a seminal root and D_ini", by=BY,
                                            default=0.95)
    CVDD: float = parameter(unit="adim", description="Relative variation of the daughter root diameter", by=BY,
                            default=0.2)
    starting_time_for_adventitious_roots_emergence: float = parameter(unit="s", description="Time when adventitious "
                                                                                            "roots start to "
                                                                                            "successively emerge",
                                                                      unit_comment="time equivalent at temperature of "
                                                                                   "T_ref", by=BY, default=777600.0)
    D_adv_to_D_ini_ratio: float = parameter(unit="adim", description="Proportionality coefficient between the tip "
                                                                     "diameter of an adventitious root and D_ini ",
                                            by=BY, default=0.8)
    process_at_T_ref: float = parameter(unit="adim",
                                        description="Proportion of maximal process intensity occuring at T_ref", by=BY,
                                        default=1.0)
    T_ref: float = parameter(unit="°C", description="the reference temperature", references="We assume that relative "
                                                                                            "growth is 0 at T_ref=0 "
                                                                                            "degree Celsius, and "
                                                                                            "linearily increases to "
                                                                                            "reach 1 at 20 degree.",
                             by=BY, default=0.0)
    A: float = parameter(unit="adim",
                         description="parameter A (may be equivalent to the coefficient of linear increase)", by=BY,
                         default=0.05)
    B: int = parameter(unit="adim", description="parameter B (may be equivalent to the Q10 value)", by=BY, default=0)
    C: int = parameter(unit="adim", description="parameter C (either 0 or 1)", by=BY, default=0)
    emergence_delay: float = parameter(unit="s", description="Delay of emergence of the primordium",
                                       unit_comment="time equivalent at temperature of T_ref",
                                       references="emergence_delay = 3 days (??)", by=BY, default=282528.0)
    EL: float = parameter(unit="s-1", description="Slope of the elongation rate = f(tip diameter) ",
                          unit_comment="meters of root per meter of radius per second equivalent to T_ref_growth",
                          references="EL = 5 mm mm-1 day-1 (??)", by=BY, default=0.00065)
    SGC: float = parameter(unit="adim", description="Proportionality coefficient between the section area of the "
                                                    "segment and the sum of distal section areas", by=BY, default=0.0)
    struct_mass_C_content: float = parameter(unit="mol.g-1", description="C content of structural mass",
                                             unit_comment="of carbon",
                                             references="We assume that the structural mass contains 44% of C. (??)",
                                             by=BY, default=0.03663613655287261)
    segment_length: float = parameter(unit="m", description="Length of a segment", by=BY, default=0.003)
    nodule_formation_probability: float = parameter(unit="adim", description="Probability (between 0 and 1) of nodule "
                                                                          "formation for each apex that elongates",
                                                    by=BY, default=0.5)
    Dmin: float = parameter(unit="m", description="Minimal threshold tip diameter (i.e. the diameter of the finest "
                                                  "observable roots)", references="Dmin=0.05 mm (??)", by=BY,
                            default=0.000122)
    RMD: float = parameter(unit="adim",
                           description="Average ratio of the diameter of the daughter root to that of the mother root",
                           by=BY, default=0.57)
    IPD: float = parameter(unit="m", description="Inter-primordia distance", references="IPD = 7.6 mm (??)", by=BY,
                           default=0.00474)
    root_tissue_density: float = parameter(unit="g.m-3", description="Tissue density of the first-order roots (the "
                                                                     "primary, seminal and nodal roots)",
                                           unit_comment="of structural mass", by=BY, default=100000.0)
    new_root_tissue_density: float = parameter(unit="g.m-3", description="Tissue density of the new roots (the "
                                                                         "laterals and the nodules)",
                                               unit_comment="of structural mass", by=BY, default=140000.0)
    GDs: float = parameter(unit="s.m-2", description="Coefficient of growth duration: a root grows for GDs times "
                                                     "its tip diameter squared",
                           unit_comment="time equivalent at temperature of T_ref",
                           references="Reference: GDs=930. day mm-2 (Pagès et Picon-Cochard, 2014)", by=BY,
                           default=69120000000000.0)
    main_roots_growth_extender: float = parameter(unit="s.s-1", description="Coefficient of growth duration "
                                                                            "extension, by which the theoretical "
                                                                            "growth duration is multiplied for "
                                                                            "seminal and adventitious roots",
                                                  references="Reference: GDs=400. day mm-2 ()", by=BY, default=100.0)
    random: bool = setting(unit="adim", description="Allow random processes in growth", default=True)
    initial_segment_length: float = parameter(unit="m", description="Initial segment length", by=BY, default=0.001)
    initial_apex_length: float = parameter(unit="m", description="Initial apex length", by=BY, default=0.0001)
    input_file_path: str = setting(unit="", description="Filepath for input files", default="inputs")
    forcing_seminal_roots_events: bool = setting(unit="adim", description="a Boolean expliciting if seminal root "
                                                                       "events should be forced", default=False)
    seminal_roots_events_file: str = setting(unit="", description="Filepath pointing to input table to plan "
                                                                   "seminal root emergence event",
                                             default="seminal_roots_inputs.csv")
    forcing_adventitious_roots_events: bool = setting(unit="adim", description="a Boolean expliciting if adventicious "
                                                                            "root events should be forced",
                                                      default=False)
    adventitious_roots_events_file: str = setting(unit="", description="Filepath pointing to input table to "
                                                                           "plan adventitious root emergence event",
                                                  default="adventitious_roots_inputs.csv")
    radial_growth: bool = setting(unit="adim", description="equivalent to a Boolean expliciting whether radial "
                                                           "growth should be considered or not", default=True)
    nodules: bool = setting(unit="adim", description="a Boolean expliciting whether nodules could be formed or not",
                            default=False)
    root_order_limitation: bool = setting(unit="adim", description="a Boolean expliciting whether lateral roots "
                                                                   "should be prevented above a certain root order",
                                          default=False)
    root_order_treshold: int = parameter(unit="adim",
                                         description="the root order above which new lateral roots cannot be formed",
                                         by=BY, default=2)
    gravitropism: float = parameter(unit="adim", description="The roots' bending towards the vertical at each "
                                                              "element: its elasticity is gravitropism times its "
                                                              "original radius over its plant base's",
                                    value_comment="Wheat-BRIDGES' drawing value", by=BY, default=0.06)
    placement: bool = setting(unit="adim", description="Whether the elements are placed at each call (_placement)",
                              default=True)
    root_anchor: object = parameter(unit="", description="The vertex of another initiator's structure the root system "
                                                         "hangs on (a seed): a selector of metafspm's "
                                                         "MPG.find_anchor, {'label': 'Seed'}, with its optional "
                                                         "'scale', 'where' and 'first', and 'edge' (the base "
                                                         "segment's, '+' by default, or '<'); the seminal and nodal "
                                                         "roots of the seedling are then '+' on it",
                                    value_comment="None: the base segment (the collar) is a topological root of its "
                                                  "plant", by=BY, default=None, dtype="object",
                                    scale=ScalesConfig.Plant)

    # --- The elements' angles (degrees; drawn when random, else their means) ---
    seminal_root_azimuth: float = parameter(unit="°", description="Mean azimuth a seminal root leaves the base in",
                                            by=BY, default=180.)
    adventitious_root_azimuth: float = parameter(unit="°", description="Mean azimuth a nodal (adventitious) root "
                                                                       "leaves the base in", by=BY, default=0.)
    base_root_azimuth_deviation: float = parameter(unit="°", description="Standard deviation of the azimuth of the "
                                                                         "seminal and nodal roots", by=BY,
                                                   default=180.)
    base_root_insertion_angle: float = parameter(unit="°", description="Mean insertion angle of the seminal and nodal "
                                                                       "roots on the base", by=BY, default=60.)
    base_root_insertion_angle_deviation: float = parameter(unit="°", description="Standard deviation of the insertion "
                                                                                 "angle of the seminal and nodal "
                                                                                 "roots", by=BY, default=10.)
    segment_angle_down_deviation: float = parameter(unit="°", description="Standard deviation of a new segment's "
                                                                          "pitch relative to its predecessor (mean 0)",
                                                    by=BY, default=5.)
    segment_angle_roll_deviation: float = parameter(unit="°", description="Standard deviation of a new segment's "
                                                                          "roll relative to its predecessor (mean 0)",
                                                    by=BY, default=5.)
    lateral_bearer_roll: float = parameter(unit="°", description="Mean roll of a bearer element where a lateral "
                                                                 "primordium forms", by=BY, default=120.)
    lateral_bearer_roll_deviation: float = parameter(unit="°", description="Standard deviation of the roll of a "
                                                                           "lateral's bearer element", by=BY,
                                                     default=10.)
    lateral_insertion_angle_on_first_order: float = parameter(unit="°", description="Mean insertion angle of a "
                                                                                    "lateral on a first-order root",
                                                              by=BY, default=45.)
    lateral_insertion_angle_on_higher_orders: float = parameter(unit="°", description="Mean insertion angle of a "
                                                                                      "lateral on a lateral root",
                                                                by=BY, default=70.)
    lateral_insertion_angle_deviation: float = parameter(unit="°", description="Standard deviation of a lateral's "
                                                                               "insertion angle", by=BY, default=10.)
    lateral_angle_roll: float = parameter(unit="°", description="Mean roll of a lateral around its bearer's direction",
                                          by=BY, default=5.)
    lateral_angle_roll_deviation: float = parameter(unit="°", description="Standard deviation of a lateral's roll",
                                                    by=BY, default=5.)
    nodule_insertion_angle: float = parameter(unit="°", description="Insertion angle of a nodule on its bearer",
                                              by=BY, default=90.)
    pipe_model_threshold: float = parameter(unit="adim", description="Relative increase of a segment's radius by the "
                                                                     "pipe model below which its radius is kept",
                                            by=BY, default=0.001)

    # Coupled, the other components' variables are shared between the elements once per call, as RhizoDep's
    # post_growth_updating does it, but conservatively (metafspm's repartition): by the living
    # structural mass after the call, against the living mass at its start (partition_basis None). For an element
    # that only elongated it is RhizoDep's basis (its initial masses); for one segmentation split, RhizoDep's
    # initial_struct_mass is already shared out, which would lose amounts
    partition_weight = "living_struct_mass"
    repartition = "end_of_call"

    # The entities it owns (metafspm's EntityView): on a plant shared with a shoot model, its steps see its roots only
    # (the nodules are RootSegments); a root borne by another model's entity (a seed, a stem element) is a base there
    entities = {"label": ("RootSegment", "RootApex")}

    # What RhizoDep's new elements start with at 0 (RootGrowthModel.ADDING_A_CHILD(nil_properties=True)), whatever
    # the declared defaults
    NIL = ("potential_length", "initial_length", "volume", "dist_to_ramif", "distance_from_tip",
           "former_distance_from_tip", "actual_elongation", "actual_elongation_rate", "struct_mass",
           "initial_struct_mass", "struct_mass_produced", "actual_time_since_primordium_formation",
           "actual_time_since_emergence",
           "actual_time_since_cells_formation", "actual_potential_time_since_emergence",
           "actual_time_since_growth_stopped", "actual_time_since_death", "thermal_time_since_primordium_formation",
           "thermal_time_since_emergence", "thermal_time_since_cells_formation",
           "thermal_potential_time_since_emergence", "thermal_time_since_growth_stopped", "thermal_time_since_death")


    # The resources of growth (RootGrowth's): none, the architecture is C-free
    resources = ()
    # ArchiSimple's development: elongation and thickening not limited by resources, emergence at once (RootGrowth's
    # is limited by its resources), durations from the square diameter, GDs·d² (RootGrowth's: its
    # growth_duration_rule, _growth_durations)
    resource_limited = False
    growth_duration_rule = "simple"
    # Variables zeroed at each step's start besides the resources' (RootGrowth: the respiration, the fungus' share)
    ZEROED_AT_START = ()

    # RhizoDep's per-element copies of these parameters are the parameters themselves (never changed per element;
    # RootGrowth's root hairs)
    ELEMENT_PARAMETERS = ()

    @classmethod
    def plant_parameters(cls, parameters) -> dict:
        """The class's defaults (parameters and settings) overridden by *parameters*, the plant's scenario."""
        values = {}
        for f in fields(cls):
            kind = f.metadata.get("variable_type")
            if kind in ("parameter", "setting") or f.name == "volume":
                values[f.name] = parameters.get(f.name, f.default)
        return values

    @classmethod
    def seedling(cls, parameters) -> list:
        """
        The initial elements (RhizoDep's RootGrowthModel.initiate_mtg, then its initiate_heterogeneous_variables and
        the post-growth they end with), for the plant's *parameters*: a list of dicts with "parent" (its index in the
        list, or None), "edge" ('<' / '+'), "apex" (a RootApex), "values" ({state variable: value}) and "axis_apex"
        (the index of its axis' apex). The base segment, the seminal roots then the nodal roots branched on it, the
        primary root's apex.
        """
        defaults = {f.name: f.default for f in fields(cls) if f.metadata.get("variable_type") == "state_variable"
                    and f.metadata.get("scale") == SubOrgan}
        elements = []
        tissue_density = parameters["new_root_tissue_density"]

        def add(parent, edge, apex, values):
            elements.append(dict(parent=parent, edge=edge, apex=apex,
                                 values={**defaults, **dict.fromkeys(cls.NIL, 0.), **values}))
            return elements[-1]

        def main_root_durations(radius):
            """The growth and life durations of a first-order root (with the main roots' extender)."""
            return dict(growth_duration=(parameters["GDs"] * (2. * radius) ** 2
                                         * parameters["main_roots_growth_extender"]),
                        life_duration=parameters["LDs"] * cls._diameter_term(radius, parameters) * tissue_density)

        # The base segment
        base_radius = parameters["D_ini"] / 2.
        length = parameters["initial_segment_length"]
        initial_mass = parameters["volume"] * tissue_density
        base_key = int(plant_keys(parameters["random_choice"])[0])
        add(None, "/", False, dict(
            type=TYPE_BASE, root_order=1, lateral_root_emergence_possibility=EMERGENCE_IMPOSSIBLE, emergence_cost=0.,
            angle_down=0., angle_roll=0., length=length, radius=base_radius, original_radius=base_radius,
            initial_length=length, initial_radius=base_radius, distance_from_tip=length,
            former_distance_from_tip=length, dist_to_ramif=0., actual_elongation=length, actual_elongation_rate=0.,
            volume=parameters["volume"], struct_mass=initial_mass, initial_struct_mass=initial_mass, key=base_key,
            **main_root_durations(base_radius)))

        # The seminal, then the nodal (adventitious) roots, branched on the base: each its own draws
        rank = 0
        for kind in ("seminal", "adventitious"):
            number_of_roots = parameters[f"n_{kind}_roots"]
            forcing = parameters[f"forcing_{kind}_roots_events"]
            if not (number_of_roots > (1 if kind == "seminal" else 0) or not forcing):
                continue
            events = cls._emergence_events(parameters, kind)
            ratio = parameters["D_sem_to_D_ini_ratio" if kind == "seminal" else "D_adv_to_D_ini_ratio"]
            apex_type = TYPE_SEMINAL_BEFORE_EMERGENCE if kind == "seminal" else TYPE_ADVENTITIOUS_BEFORE_EMERGENCE
            for delay, roots_per_event in events:
                for _ in range(int(roots_per_event)):
                    key = child_keys([base_key], "+", rank=rank)
                    rank += 1
                    azimuth = float(np.abs(random_streams.normal(key, parameters[f"{kind}_root_azimuth"],
                                                                 parameters["base_root_azimuth_deviation"],
                                                                 stream="azimuth"))[0])
                    angle_down = float(np.abs(random_streams.normal(key, parameters["base_root_insertion_angle"],
                                                                    parameters["base_root_insertion_angle_deviation"],
                                                                    stream="lateral_angle_down"))[0])
                    mean = parameters["D_ini"] / 2. * ratio
                    radius = (float(np.abs(random_streams.normal(key, mean, mean * parameters["CVDD"],
                                                                 stream="lateral_radius"))[0])
                              if parameters["random"] else mean)
                    apex = add(0, "+", True, cls._nil_values(parameters, apex_type, 1, angle_down, 5, 0., radius))
                    apex["values"].update(emergence_delay_in_thermal_time=delay, key=int(key[0]), azimuth=azimuth,
                                          **main_root_durations(radius))

        # The primary root's apex
        apex = add(0, "<", True, cls._nil_values(parameters, TYPE_EMERGED, 1, 0, 0, parameters["initial_apex_length"],
                                                 base_radius))
        apex["values"].update(initial_struct_mass=initial_mass, key=int(child_keys([base_key], "<")[0]),
                              **main_root_durations(base_radius))

        cls._initial_values(parameters, elements)
        return elements

    @classmethod
    def _nil_values(cls, parameters, type_, root_order, angle_down, angle_roll, length, radius) -> dict:
        """A new element's values, RootGrowthModel.ADDING_A_CHILD(nil_properties=True)."""
        tissue_density = parameters["new_root_tissue_density"]
        return {**dict.fromkeys(cls.NIL, 0.), **dict(
            type=type_, root_order=root_order, lateral_root_emergence_possibility=EMERGENCE_IMPOSSIBLE,
            emergence_cost=0., angle_down=angle_down, angle_roll=angle_roll, length=length, radius=radius,
            original_radius=radius, potential_length=0., theoretical_radius=radius, potential_radius=radius,
            initial_length=0., initial_radius=radius, volume=0., struct_mass=0., initial_struct_mass=0.,
            **{resource.concentration: 0. for resource in cls.resources},
            growth_duration=parameters["GDs"] * (2 * radius) ** 2,
            life_duration=parameters["LDs"] * cls._diameter_term(radius, parameters) * tissue_density,
            temperature_modification=0.)}

    @staticmethod
    def _diameter_term(radius, parameters):
        """d^e of the life duration (e: life_duration_diameter_exponent); d itself for e = 1."""
        exponent = parameters["life_duration_diameter_exponent"]
        term = np.where(exponent == 1, 2. * radius, (2. * radius) ** exponent)
        return term if np.ndim(term) else float(term)

    @classmethod
    def _emergence_events(cls, parameters, kind) -> list:
        """[(emergence delay in thermal time, number of roots)]: the CSV table of input_file_path when it exists and
        the events are not forced, else built from n_<kind>_roots and ER (RootGrowthModel.initiate_mtg)."""
        path = os.path.join(parameters["input_file_path"], parameters[f"{kind}_roots_events_file"])
        if os.path.exists(path) and not parameters[f"forcing_{kind}_roots_events"]:
            table = pd.read_csv(path)
            return list(zip(table.emergence_delay_in_thermal_time, table[f"number_of_{kind}_roots_per_event"]))
        if kind == "seminal":
            return [(x * 1 / parameters["ER"], 1) for x in range(1, int(parameters["n_seminal_roots"]))]
        start = parameters["starting_time_for_adventitious_roots_emergence"]
        return [(start + x * 1 / parameters["ER"], 1) for x in range(0, int(parameters["n_adventitious_roots"]))]

    @classmethod
    def _initial_values(cls, parameters, elements) -> None:
        """What RhizoDep derives at its initiation: the elements' volume, masses, temperature factor (at the soil
        temperature's declared default: its provider writes it once the plant is built), distance from tip and axis
        apex, the resources (_initial_resources)."""
        soil_temperature = next(f.default for f in fields(cls) if f.name == "soil_temperature")
        factor = float(temperature_modification(soil_temperature, parameters["process_at_T_ref"],
                                                parameters["T_ref"], parameters["A"], parameters["B"],
                                                parameters["C"]))
        for element in elements:
            values = element["values"]
            values.update(**{resource.concentration: 0. for resource in cls.resources})
            volume = (4 / 3. * pi * values["radius"] ** 3 if values["type"] == TYPE_NODULE else
                      pi * values["radius"] ** 2 * values["length"])
            values["volume"] = volume
            values["struct_mass"] = volume * parameters["new_root_tissue_density"]
            values["living_struct_mass"] = values["struct_mass"] + values.get("living_root_hairs_struct_mass", 0.)
            values["temperature_modification"] = factor
        cls._initial_resources(parameters, elements)
        # Distance from tip and axis apex: children before parents, along the successors ('<')
        successor_of = {element["parent"]: index for index, element in enumerate(elements) if element["edge"] == "<"}
        for index in reversed(range(len(elements))):
            element = elements[index]
            values, successor = element["values"], successor_of.get(index)
            if element["apex"] or values["type"] == TYPE_NODULE or successor is None:
                values["distance_from_tip"], element["axis_apex"] = values["length"], index
            else:
                values["distance_from_tip"] = elements[successor]["values"]["distance_from_tip"] + values["length"]
                element["axis_apex"] = elements[successor]["axis_apex"]
            values["former_distance_from_tip"] = values["distance_from_tip"]

    @classmethod
    def _initial_resources(cls, parameters, elements) -> None:
        """The seedling's resources (the architecture has none)."""

    @classmethod
    def initiate_plant(cls, g, plant, parameters):
        """RhizoDep's seedling under *plant* (the class docstring's structure), its values on the MPG; with a
        root_anchor, its base segment and the roots it bears hang on that vertex of another initiator's structure."""
        parameters = cls.plant_parameters(parameters)
        elements = cls.seedling(parameters)
        scales, labels = g.scales, g.labels
        anchor, anchor_edge = cls._anchor(g, plant, parameters["root_anchor"])
        vids = {}

        def new_organ():
            complex_ = plant
            for scale, label in ((scales.Axis, labels.Axis.Root), (scales.GrowthUnit, labels.GrowthUnit.Root),
                                 (scales.Phytomer, labels.Phytomer.Root), (scales.Organ, labels.Organ.RootInternode)):
                complex_ = g.add_component(complex_, **PropsConfig(scale=scale, edge_type='/', label=label))
            return complex_

        for index, e in enumerate(elements):
            label = labels.SubOrgan.RootApex if e["apex"] else labels.SubOrgan.RootSegment
            if e["parent"] is None and anchor is None:
                vid = g.add_component(new_organ(), **PropsConfig(scale=scales.SubOrgan, edge_type='/', label=label))
            elif e["parent"] is None:
                vid = g.add_component_with_topo(new_organ(), anchor, **PropsConfig(scale=scales.SubOrgan,
                                                                                   edge_type=anchor_edge, label=label))
            elif e["edge"] == "<":
                vid = g.add_child(vids[e["parent"]], **PropsConfig(scale=scales.SubOrgan, edge_type='<', label=label))
            else:
                bearer = anchor if anchor is not None and e["parent"] == 0 else vids[e["parent"]]
                vid = g.add_component_with_topo(new_organ(), bearer,
                                                **PropsConfig(scale=scales.SubOrgan, edge_type='+', label=label))
            vids[index] = vid
            for name, value in e["values"].items():
                g.property(name)[vid] = value
        for index, e in enumerate(elements):
            g.property("axis_apex_id")[vids[index]] = vids[e["axis_apex"]]
        g.property("total_living_struct_mass")[plant] = float(sum(e["values"]["living_struct_mass"]
                                                                  for e in elements))

    @staticmethod
    def _anchor(g, plant, selector) -> tuple:
        """(the vertex the root system hangs on, the base segment's edge to it) from the plant's root_anchor (a
        selector of MPG.find_anchor, with an optional 'edge'); (None, None) without one."""
        if selector is None:
            return None, None
        selector = dict(selector)
        edge = selector.pop("edge", "+")
        if edge not in ("+", "<"):
            raise ValueError(f"root_anchor: the base segment's edge is '+' or '<', got {edge!r}")
        return g.find_anchor(plant, **selector), edge

    # ── Shared helpers of the steps ─────────────────────────────────────────────────────────────────────────────

    def _apex(self) -> np.ndarray:
        """The RootApex nodes (bool per node), read from the MPG's labels once per topology."""
        def build():
            ds = self.data_structure
            label, apex = ds.structure.property("label"), ds.structure.labels.SubOrgan.RootApex
            return np.array([label.get(int(v)) == apex for v in ds.entity_ids("node")], dtype=bool)
        return self.cached("apex", build)

    def _index_of(self, node_ids) -> np.ndarray:
        """The node index of each node id (-1 where the id is -1)."""
        node_ids = np.asarray(node_ids, dtype=np.int64)
        known = node_ids >= 0
        out = np.full(node_ids.shape, -1, dtype=np.int64)
        out[known] = self.data_structure.index_of(node_ids[known])
        return out

    def _parameter(self, name, selected=None):
        """A per-plant parameter's value on each element (on the *selected* ones), for the hooks."""
        values = self.parameter_values(name)
        return values if selected is None else values[selected]

    def _resource_values(self, role) -> dict:
        """{resource concentration: its variable of *role* (a Resource field) on every element}."""
        ds = self.data_structure
        return {resource.concentration: np.array(ds.get(getattr(resource, role)), dtype=float)
                for resource in self.resources}

    # ── Hooks: RhizoDep's by default; a subclass overrides them, e.g. for nitrogen ──────────────
    #
    # Each takes arrays (on every element, or on the selected ones) and returns arrays; the parameters it needs are
    # read with self._parameter. A hook may also write variables its subclass declares (self.data_structure.set).

    def _actual_time(self, thermal_time, temperature_factor):
        """The actual time of a thermal time: divided by the temperature factor; 0 when it is 0."""
        return np.where(temperature_factor > 0., thermal_time / np.where(temperature_factor > 0., temperature_factor,
                                                                         1.), 0.)

    def supply_zones(self, supplied, radius, length, volume, struct_mass) -> dict:
        """The supply zones of the elongating apices *supplied*: {resource concentration: its concentration in each
        apex's zone} (the architecture: none)."""
        return {}

    def elongated_length(self, selected, start_length, radius, time, zone):
        """The potential length of the *selected* apices (RootGrowthModel.elongated_length): ArchiSimple's, C-free,
        EL · 2r · t. *zone*: the supply zones' concentrations (supply_zones)."""
        return start_length + self._parameter("EL", selected) * 2. * radius * time

    def thicken_nodules(self, nodule, struct_mass, radius, temperature_factor, time_step, theoretical_radius,
                        potential_radius) -> None:
        """The nodules' potential thickening, written in *theoretical_radius* and *potential_radius* (the
        architecture: none, a nodule thickens with its resources)."""

    def limited_potential_radius(self, normal, theoretical_radius, potential_radius, radius, initial_radius, length,
                                 temperature_factor, time_step) -> None:
        """The segments' (*normal*) potential radius from their pipe-model radius, written in *potential_radius*:
        ArchiSimple's, the pipe model's itself."""
        potential_radius[normal] = theoretical_radius[normal]

    def synchronise_emergence(self, type, thermal_time_since_primordium_formation, emergence_delay_in_thermal_time):
        """The primordia's times and emergence delays before their emergence is tested (RhizoDep's: unchanged; a
        shoot model may synchronise the nodal roots' emergence with its phytomers)."""
        return thermal_time_since_primordium_formation, emergence_delay_in_thermal_time

    # ── Potential growth (RootGrowthModel.potential_growth) ───────────────────────────────────────

    @potential
    def _initial_length(self, length, radius, struct_mass, soil_temperature, process_at_T_ref, T_ref, A, B,
                        C) -> dict:
        """The step's start: the fluxes zeroed, the initial and potential values copied, the temperature factor (a
        zero-length apex at its parent's soil temperature)."""
        ds = self.data_structure
        parent = np.asarray(ds.parents())
        temperature = np.array(soil_temperature, dtype=float)
        zero_apex = self._apex() & (length == 0.) & (parent >= 0)     # a base on another model's entity: its own
        temperature[zero_apex] = soil_temperature[parent[zero_apex]]
        factor = temperature_modification(temperature, process_at_T_ref, T_ref, A, B, C)
        zero = np.zeros(length.shape)
        for resource in self.resources:                 # each resource's consumptions, demand and supply zone
            for role in ("consumption_amount", "consumption", "required", "demand"):
                ds.set(getattr(resource, role), zero)
        for name in self.ZEROED_AT_START:
            ds.set(name, zero)
        return {"initial_length": np.array(length), "initial_radius": np.array(radius),
                "potential_radius": np.array(radius), "theoretical_radius": np.array(radius),
                "potential_length": np.array(length), "initial_struct_mass": np.array(struct_mass),
                "temperature_modification": factor, "struct_mass_produced": zero,
                "actual_elongation": zero, "actual_elongation_rate": zero}

    @potential
    def _potential_length(self, type, length, radius, initial_length, initial_radius, potential_length, volume,
                          struct_mass, temperature_modification, emergence_delay_in_thermal_time,
                          growth_duration, life_duration, thermal_time_since_primordium_formation,
                          actual_time_since_primordium_formation, thermal_potential_time_since_emergence,
                          thermal_time_since_emergence, actual_time_since_emergence,
                          thermal_time_since_growth_stopped, actual_time_since_growth_stopped,
                          thermal_time_since_cells_formation, actual_time_since_cells_formation,
                          thermal_time_since_death, actual_time_since_death,
                          lateral_root_emergence_possibility, lateral_primordium_index,
                          emergence_delay) -> dict:
        """
        The apices (RootGrowthModel.potential_apex_development): the state machine as masked branches, the supply
        zone of those elongating (calculating_supply_for_elongation, by path windows), their potential length; a
        lateral primordium emerging marks its bearer (the latest formed when several emerge on one bearer).
        The branches are chosen on the state at the step's start (the arguments); each element is in one branch.
        The supply zones are the resources' (supply_zones).
        """
        ds = self.data_structure
        time_step = self.dt
        temperature_factor = temperature_modification
        thermal_time_step = time_step * temperature_factor
        apex = self._apex()
        thermal_time_since_primordium_formation, emergence_delay_in_thermal_time = self.synchronise_emergence(
            type, np.array(thermal_time_since_primordium_formation), np.array(emergence_delay_in_thermal_time))
        clocks = Clocks(locals())                       # the times since events, from the arguments
        new_type = np.array(type)
        new_potential_length = np.array(potential_length)
        potential_time_since_emergence = np.array(thermal_potential_time_since_emergence)

        # The branches
        primordium = apex & ((type == TYPE_SEMINAL_BEFORE_EMERGENCE) | (type == TYPE_ADVENTITIOUS_BEFORE_EMERGENCE))
        lateral = apex & (type == TYPE_BEFORE_EMERGENCE)
        other = apex & ~primordium & ~lateral
        primordium_emerges = primordium & (thermal_time_since_primordium_formation + thermal_time_step
                                           >= emergence_delay_in_thermal_time)
        lateral_emerges = lateral & (thermal_time_since_primordium_formation + thermal_time_step > emergence_delay)
        growing = other & (thermal_time_since_emergence + thermal_time_step < growth_duration)
        living = other & ~growing & (thermal_time_since_growth_stopped + thermal_time_step < life_duration)
        stopped = living & ((type == TYPE_STOPPED) | (type == TYPE_JUST_STOPPED))
        just_stopped = living & ~stopped
        dying = other & ~growing & ~living
        dead = dying & ((type == TYPE_DEAD) | (type == TYPE_JUST_DEAD))
        just_dead = dying & ~dead

        # The supply zone of the apices that elongate (order-free: it reads what this loop does not change)
        supplied = primordium_emerges | lateral_emerges | growing | just_stopped
        zone = self.supply_zones(supplied, radius, length, volume, struct_mass)

        def elongated(selected, start_length, start_radius, time):
            return self.elongated_length(selected, start_length[selected], start_radius[selected], time, zone)

        def capped(time, selected):
            return np.where(time > thermal_time_step[selected], thermal_time_step[selected], time)

        # Seminal and nodal primordia
        selected = primordium_emerges
        potential_time_since_emergence[selected] = capped(
            thermal_time_since_primordium_formation[selected] + thermal_time_step[selected]
            - emergence_delay_in_thermal_time[selected], selected)
        new_potential_length[selected] = elongated(selected, initial_length, initial_radius,
                                                   potential_time_since_emergence[selected])
        if not self.resource_limited:
            new_type[selected] = TYPE_EMERGED
        clocks.advance(primordium, time_step, thermal_time_step, "primordium_formation")

        # Lateral primordia
        clocks.advance(lateral, time_step, thermal_time_step, "primordium_formation")
        selected = lateral_emerges
        potential_time_since_emergence[selected] = capped(
            clocks.thermal["primordium_formation"][selected] - emergence_delay[selected], selected)
        new_potential_length[selected] = elongated(selected, initial_length, initial_radius,
                                                   potential_time_since_emergence[selected])
        possibility, primordium_index = np.array(lateral_root_emergence_possibility), np.array(
            lateral_primordium_index)
        if not self.resource_limited:
            new_type[selected] = TYPE_EMERGED
        else:
            emerging = np.flatnonzero(selected)                     # ascending ids: the latest formed last
            bearers = np.asarray(ds.parents())[emerging]
            last = bearers.size - 1 - np.unique(bearers[::-1], return_index=True)[1]   # the latest per bearer
            possibility[bearers[last]] = EMERGENCE_POSSIBLE
            primordium_index[bearers[last]] = np.asarray(ds.entity_ids("node"))[emerging[last]]

        # Growing apices
        selected = growing
        clocks.advance(selected, time_step, thermal_time_step, "primordium_formation", "emergence")
        new_potential_length[selected] = elongated(selected, length, radius, thermal_time_step[selected])

        # Stopped
        selected = stopped
        new_type[selected] = TYPE_STOPPED
        clocks.advance(selected, time_step, thermal_time_step, "growth_stopped", "primordium_formation", "emergence",
                       "cells_formation")

        # Just stopped: the elongation until the growth duration
        selected = just_stopped
        new_type[selected] = TYPE_JUST_STOPPED
        stopped_since = thermal_time_since_emergence[selected] + thermal_time_step[selected] - growth_duration[selected]
        clocks.thermal["growth_stopped"][selected] = stopped_since
        with np.errstate(divide="ignore", invalid="ignore"):
            clocks.actual["growth_stopped"][selected] = self._actual_time(stopped_since, temperature_factor[selected])
        remaining = thermal_time_step[selected] - stopped_since
        new_potential_length[selected] = np.where(remaining < 0., initial_length[selected],
                                                  elongated(selected, length, radius, remaining))
        clocks.advance(selected, time_step, thermal_time_step, "primordium_formation", "emergence", "cells_formation")

        # Dead
        selected = dead
        new_type[selected] = TYPE_DEAD
        clocks.advance(selected, time_step, thermal_time_step, "primordium_formation", "emergence", "cells_formation",
                       "growth_stopped", "death")

        # Just dead
        selected = just_dead
        new_type[selected] = TYPE_JUST_DEAD
        dead_since = thermal_time_since_growth_stopped[selected] + thermal_time_step[selected] - life_duration[selected]
        clocks.thermal["death"][selected] = dead_since
        with np.errstate(divide="ignore", invalid="ignore"):
            clocks.actual["death"][selected] = self._actual_time(dead_since, temperature_factor[selected])
        clocks.advance(selected, time_step, thermal_time_step, "primordium_formation", "emergence", "cells_formation",
                       "growth_stopped")

        return {"potential_length": new_potential_length, "type": new_type,
                "thermal_potential_time_since_emergence": potential_time_since_emergence, **clocks.outputs(),
                "emergence_delay_in_thermal_time": emergence_delay_in_thermal_time,
                "lateral_root_emergence_possibility": possibility, "lateral_primordium_index": primordium_index}

    @potential
    def _theoretical_radius(self, type, length, radius, initial_radius, theoretical_radius, potential_radius,
                            struct_mass, temperature_modification, axis_apex_id,
                            thermal_time_since_primordium_formation, actual_time_since_primordium_formation,
                            thermal_time_since_emergence, actual_time_since_emergence,
                            thermal_time_since_cells_formation, actual_time_since_cells_formation,
                            thermal_time_since_growth_stopped, actual_time_since_growth_stopped,
                            thermal_time_since_death, actual_time_since_death, SGC, pipe_model_threshold) -> dict:
        """
        The segments (RootGrowthModel.potential_segment_development): the type of their axis apex (stopped), death
        when all their children are dead, the pipe model, children first (a fold up the tree), then the potential
        radius (limited_potential_radius), the times; the nodules' thickening (thicken_nodules).
        """
        ds = self.data_structure
        time_step = self.dt
        temperature_factor = temperature_modification
        thermal_time_step = time_step * temperature_factor
        clocks = Clocks(locals())                       # the times since events, from the arguments
        parents = np.asarray(ds.parents())
        segment = ~self._apex()
        nodule = segment & (type == TYPE_NODULE)
        normal = segment & ~nodule
        new_theoretical_radius = np.array(theoretical_radius)
        new_potential_radius, new_radius = np.array(potential_radius), np.array(radius)
        self.thicken_nodules(nodule, struct_mass, radius, temperature_factor, time_step, new_theoretical_radius,
                             new_potential_radius)

        # The axis apex's stop
        new_type = np.array(type)
        apex_node = self._index_of(axis_apex_id)
        apex_type = np.where(apex_node >= 0, type[np.maximum(apex_node, 0)], -1)
        new_type[normal & (apex_type == TYPE_JUST_STOPPED)] = TYPE_JUST_STOPPED
        new_type[normal & (apex_type == TYPE_STOPPED)] = TYPE_STOPPED

        # Children first: death, time since death, the pipe model
        columns = np.column_stack([new_theoretical_radius, new_type.astype(float),
                                   np.array(actual_time_since_death, dtype=float)])

        def update(level, out):
            nodes = level.nodes
            rows = out[nodes].copy()
            todo = normal[nodes]
            if not todo.any():
                return rows
            child_type = out[:, 1]
            dead_child = (child_type == TYPE_JUST_DEAD) | (child_type == TYPE_DEAD)
            n_children = level.children(np.ones(out.shape[0]), op="sum")
            n_dead = level.children(dead_child.astype(float), op="sum")
            first_death = level.children(out[:, 2], op="min", where=dead_child, fill=0.)
            own_type = rows[:, 1]
            all_dead = todo & (n_dead == n_children)
            dead_type = np.where((own_type == TYPE_JUST_DEAD) | (own_type == TYPE_DEAD), TYPE_DEAD, TYPE_JUST_DEAD)
            level_type = np.where(all_dead, dead_type, own_type)
            if self.radial_growth:
                section = out[:, 0] ** 2 * pi
                successor_section = level.children(section, op="sum", edge="<")
                lateral_sections = level.children(section, op="sum", edge="+",
                                                  where=(length > 0.) & (child_type != TYPE_NODULE))
                pipe_radius = np.sqrt(successor_section / pi + SGC[nodes] * lateral_sections / pi)
                start_radius = initial_radius[nodes]
                pipe_radius = np.where((pipe_radius - start_radius) <= pipe_model_threshold[nodes] * start_radius,
                                       start_radius, pipe_radius)
                rows[todo, 0] = pipe_radius[todo]
            rows[todo, 1] = level_type[todo]
            death = rows[:, 2]
            death = np.where(todo & (level_type == TYPE_JUST_DEAD), np.where(n_children > 0, first_death, 0.), death)
            death = np.where(todo & (level_type == TYPE_DEAD), death + time_step, death)
            rows[:, 2] = death
            return rows

        folded = ds.fold(update, columns, direction="up")
        new_theoretical_radius[normal] = folded[normal, 0]
        new_type[normal] = folded[normal, 1].astype(new_type.dtype)

        # The potential radius
        if self.radial_growth:
            self.limited_potential_radius(normal, new_theoretical_radius, new_potential_radius, radius, initial_radius,
                                          length, temperature_factor, time_step)

        # The times
        clocks.advance(normal, time_step, thermal_time_step, "primordium_formation", "emergence", "cells_formation")
        selected = normal & (new_type == TYPE_JUST_STOPPED)
        apex_stopped_since = actual_time_since_growth_stopped[np.maximum(apex_node, 0)]
        clocks.actual["growth_stopped"][selected] = apex_stopped_since[selected]
        clocks.thermal["growth_stopped"][selected] = apex_stopped_since[selected] * temperature_factor[selected]
        selected = normal & np.isin(new_type, (TYPE_STOPPED, TYPE_JUST_DEAD, TYPE_DEAD))
        clocks.advance(selected, time_step, thermal_time_step, "growth_stopped")
        clocks.actual["death"][normal] = folded[normal, 2]
        selected = normal & (new_type == TYPE_JUST_DEAD)
        clocks.thermal["death"][selected] = clocks.actual["death"][selected] * temperature_factor[selected]
        selected = normal & (new_type == TYPE_DEAD)
        clocks.thermal["death"][selected] += thermal_time_step[selected]

        return {"theoretical_radius": new_theoretical_radius, "type": new_type,
                "potential_radius": new_potential_radius, "radius": new_radius, **clocks.outputs()}

    # ── Actual growth (RootGrowthModel.actual_growth_and_corresponding_respiration) ───────────────────────────

    @staticmethod
    def _volume(type, radius, length):
        """RootGrowthModel.volume_from_radius_and_length: a cylinder, a sphere for a nodule."""
        return np.where(type == TYPE_NODULE, 4 / 3. * pi * radius ** 3, pi * radius ** 2 * length)

    @staticmethod
    def tissue_density(root_order, root_tissue_density, new_root_tissue_density):
        """Each element's tissue density: root_tissue_density on the first-order roots (the seedling's, and their
        segments), new_root_tissue_density on the laterals and nodules the root system forms."""
        return np.where(root_order == 1, root_tissue_density, new_root_tissue_density)

    @actual
    def _length(self, type, root_order, length, radius, initial_length, initial_radius, potential_length,
                potential_radius, volume, struct_mass, struct_mass_produced, root_tissue_density,
                new_root_tissue_density, struct_mass_input, temperature_modification,
                thermal_potential_time_since_emergence, thermal_time_since_emergence, actual_time_since_emergence,
                actual_elongation, actual_elongation_rate, dist_to_ramif) -> dict:
        """
        ArchiSimple's growth (RhizoDep's ArchiSimple_growth): each element grows by its potential increments times
        the plant's satisfaction coefficient SC (the structural mass offered in the step, struct_mass_input times
        the time step, over the potential growth's demand in structural mass, between 0 and 1;
        satisfaction_coefficient). Completed as RhizoDep's actual growth: the apices that could elongate are
        segmented, the primordia that elongate emerge.
        """
        time_step = self.dt
        volume_of = self._volume
        root_tissue_density = self.tissue_density(root_order, root_tissue_density, new_root_tissue_density)
        satisfaction = self.satisfaction_coefficient(type, initial_radius, initial_length, potential_radius,
                                                     potential_length, root_tissue_density,
                                                     np.asarray(struct_mass_input, dtype=float) * time_step)
        grows = ~np.isin(type, (TYPE_DEAD, TYPE_JUST_DEAD, TYPE_STOPPED))
        new_length, new_radius = np.array(length), np.array(radius)
        new_length[grows] += ((potential_length - initial_length) * satisfaction)[grows]
        new_radius[grows] += ((potential_radius - initial_radius) * satisfaction)[grows]
        elongation, elongation_rate = np.array(actual_elongation), np.array(actual_elongation_rate)
        elongation[grows] = (new_length - initial_length)[grows]
        temperature_factor = temperature_modification
        with np.errstate(divide="ignore", invalid="ignore"):
            just_emerged = ((thermal_potential_time_since_emergence > 0)
                            & (thermal_potential_time_since_emergence < time_step))
            elongation_rate[grows] = np.where(just_emerged, elongation / (thermal_potential_time_since_emergence
                                                                          / temperature_factor),
                                              elongation / time_step)[grows]
        new_volume, new_mass, produced = np.array(volume), np.array(struct_mass), np.array(struct_mass_produced)
        new_volume[grows] = volume_of(type, new_radius, new_length)[grows]
        new_mass[grows] = (new_volume * root_tissue_density)[grows]
        produced[grows] = ((new_volume - volume) * root_tissue_density)[grows]
        new_dist_to_ramif = np.array(dist_to_ramif)
        apices = grows & self._apex()
        new_dist_to_ramif[apices] += elongation[apices]

        # Completed: the apices that could elongate segment, the primordia that elongate emerge
        elongating = grows & (potential_length > initial_length)
        new_type = np.array(type)
        time_since_emergence = np.array(thermal_time_since_emergence)
        actual_since_emergence = np.array(actual_time_since_emergence)
        emerges = grows & (new_length > initial_length) & np.isin(type, (
            TYPE_SEMINAL_BEFORE_EMERGENCE, TYPE_ADVENTITIOUS_BEFORE_EMERGENCE, TYPE_BEFORE_EMERGENCE))
        new_type[emerges] = TYPE_EMERGED
        time_since_emergence[emerges] = thermal_potential_time_since_emergence[emerges]
        with np.errstate(divide="ignore", invalid="ignore"):
            actual_since_emergence[emerges] = self._actual_time(time_since_emergence[emerges],
                                                                temperature_factor[emerges])

        return {"length": new_length, "radius": new_radius, "volume": new_volume, "struct_mass": new_mass,
                "struct_mass_produced": produced, "type": new_type,
                "thermal_time_since_emergence": time_since_emergence,
                "actual_time_since_emergence": actual_since_emergence, "actual_elongation": elongation,
                "actual_elongation_rate": elongation_rate, "dist_to_ramif": new_dist_to_ramif,
                "step_elongating": elongating.astype(int)}

    def satisfaction_coefficient(self, type, initial_radius, initial_length, potential_radius, potential_length,
                                 root_tissue_density, offered) -> np.ndarray:
        """ArchiSimple's satisfaction coefficient on each element (RhizoDep's satisfaction_coefficient): its plant's
        structural mass *offered* to growth in the step (one per plant) over the potential growth's demand; 1 without
        demand; between 0 and 1."""
        ds = self.data_structure
        demand = (self._volume(type, potential_radius, potential_length)
                  - self._volume(type, initial_radius, initial_length)) * root_tissue_density
        total = ds.map_to(demand, "node", "Plant", "sum")
        offered = np.maximum(np.asarray(offered, dtype=float), 0.)
        with np.errstate(divide="ignore", invalid="ignore"):
            coefficient = np.where(total <= 0., 1., offered / total)
        return ds.map_to(np.clip(coefficient, 0., 1.), "Plant", "node", "broadcast")

    # ── Segmentation and primordia (RootGrowthModel.segmentation_and_primordia_formation) ─────────────────────
    #
    # One array-style step: the apices that elongated in actual growth are cut into segments of
    # segment_length and a new apex; lateral primordia form on the apices and the new segments, nodules on the last
    # segments. All of a step's new elements are one NewNodes batch, created by metafspm in bulk. The draws are keyed
    # by the elements' lineage keys: they depend neither on the visiting order nor on the other plants.

    # What a new element copies from its mother (RootGrowthModel.ADDING_A_CHILD(identical_properties=True)), besides
    # the radius (its radius, original and initial radius)
    COPIED = ("theoretical_radius", "potential_radius", "dist_to_ramif", "distance_from_tip",
              "former_distance_from_tip", "actual_elongation", "actual_elongation_rate", "struct_mass",
              "initial_struct_mass", "struct_mass_produced", "growth_duration", "life_duration",
              "actual_time_since_primordium_formation",
              "actual_time_since_emergence", "actual_time_since_cells_formation", "actual_time_since_growth_stopped",
              "actual_time_since_death", "thermal_time_since_primordium_formation", "thermal_time_since_emergence",
              "thermal_time_since_cells_formation", "thermal_potential_time_since_emergence",
              "thermal_time_since_growth_stopped", "thermal_time_since_death", "temperature_modification", "axis_type")
    # What segmentation shares between the segments by their mass
    SHARED = ("initial_struct_mass", "struct_mass_produced")
    # The per-plant parameters segmentation reads
    SEGMENTATION_PARAMETERS = ("life_duration_diameter_exponent", "segment_length", "IPD", "Dmin", "RMD", "CVDD",
                               "root_order_treshold", "GDs", "LDs", "root_tissue_density", "new_root_tissue_density",
                               "nodule_formation_probability", "struct_mass_C_content",
                               "segment_angle_down_deviation", "segment_angle_roll_deviation", "lateral_bearer_roll",
                               "lateral_bearer_roll_deviation", "lateral_insertion_angle_on_first_order",
                               "lateral_insertion_angle_on_higher_orders", "lateral_insertion_angle_deviation",
                               "lateral_angle_roll", "lateral_angle_roll_deviation", "nodule_insertion_angle")

    def lateral_growth_duration_factor(self, bearers):
        """Hook: the factor of the lateral primordia's growth durations with the "simple" rule, from their bearers
        (node indices; -1 for a bearer created in the same step). RhizoDep's: 1."""
        return np.ones(np.asarray(bearers).size)

    def _default(self, name):
        """A variable's value for new elements (its declared default)."""
        return self.data_structure.default(name)

    @segmentation
    def _dist_to_ramif(self, dist_to_ramif, type, root_order, length, radius, initial_length, volume, struct_mass,
                       temperature_modification, actual_elongation,
                       actual_elongation_rate, actual_time_since_cells_formation, thermal_time_since_cells_formation,
                       angle_roll, key, step_elongating) -> dict:
        """
        RootGrowthModel.segmentation_and_primordium_formation on the apices that elongated (step_elongating):

        - an apex longer than segment_length becomes the first of n segments of segment_length (n the largest with
          some length left), followed by n - 1 new segments and a new apex of the remaining length; each takes its
          share of the apex's amounts by its mass, its distance to the last branching, and the mean age of its cells
          (the elongated part's, the elongation spread at a constant rate);
        - a lateral primordium forms on the apex (or on its first segment) and on each new segment and apex without a
          child, when its distance to the last branching exceeds IPD and its drawn diameter reaches Dmin; the
          position is used either way; its radius RMD · (r - Dmin/2) + Dmin/2, drawn (CVDD), at most its
          bearer's; its growth duration by the rule;
        - a nodule on the last segment, by its probability (nodules on).

        The segments' and the new apex's other values are their apex's (ADDING_A_CHILD(identical_properties)); the
        primordia's and nodules' are nil (ADDING_A_CHILD(nil_properties)).
        """
        ds = self.data_structure
        labels, scales = ds.structure.labels, ds.structure.scales
        ids = np.asarray(ds.entity_ids("node"))
        time_step = self.dt
        indptr, _ = ds.children()
        n_children = np.diff(np.asarray(indptr))
        p = {name: np.asarray(self._parameter(name), dtype=float) for name in self.SEGMENTATION_PARAMETERS}
        root_tissue_density = self.tissue_density(root_order, p["root_tissue_density"], p["new_root_tissue_density"])
        new_length, new_volume, new_mass = np.array(length), np.array(volume), np.array(struct_mass)
        new_dist_to_ramif, new_angle_roll = np.array(dist_to_ramif), np.array(angle_roll)
        actual_cells, thermal_cells = (np.array(actual_time_since_cells_formation),
                                       np.array(thermal_time_since_cells_formation))
        shared = {name: np.array(ds.get(name), dtype=float) for name in self.SHARED}
        apices = np.flatnonzero(self._apex() & (type == TYPE_EMERGED) & (step_elongating == 1))
        empty = NewNodes(parent=np.zeros(0, dtype=np.int64))
        if apices.size == 0:
            return {"dist_to_ramif": new_dist_to_ramif, "length": new_length, "volume": new_volume,
                    "struct_mass": new_mass, "actual_time_since_cells_formation": actual_cells,
                    "thermal_time_since_cells_formation": thermal_cells, "angle_roll": new_angle_roll,
                    "new_elements": empty}

        # Per apex
        L, S = length[apices], p["segment_length"][apices]
        ratio = L / S
        whole = np.floor(ratio)
        n_segments = np.where(L > S, np.where(ratio - whole > 0., whole, whole - 1), 0).astype(np.int64)
        final = L - n_segments * S
        rate, elongation = actual_elongation_rate[apices], actual_elongation[apices]
        start_length, factor = initial_length[apices], temperature_modification[apices]
        cells, thermal = actual_time_since_cells_formation[apices], thermal_time_since_cells_formation[apices]
        d0, r = dist_to_ramif[apices], radius[apices]
        split = n_segments > 0
        mass_before = struct_mass[apices]

        # The new chain elements: per split apex, its segments 2..n and the new apex (rank n + 1)
        owner = np.repeat(np.arange(apices.size), n_segments)       # the apex (its position in apices) of each
        first = np.cumsum(n_segments) - n_segments
        rank = np.arange(owner.size) - first[owner] + 2               # 2..n + 1
        is_new_apex = rank == n_segments[owner] + 1
        chain_parent = np.where(rank == 2, ids[apices][owner], -1 - (np.arange(owner.size) - 1))
        chain_keys = np.zeros(owner.size, dtype=np.int64)
        apex_keys = key[apices].astype(np.int64)
        for depth in range(2, int(rank.max(initial=1)) + 1):         # each element's key from its predecessor's
            at = np.flatnonzero(rank == depth)
            chain_keys[at] = child_keys(apex_keys[owner[at]] if depth == 2 else chain_keys[at - 1], "<")
        chain_length = np.where(is_new_apex, final[owner], S[owner])

        # Their segment angles, one draw per apex
        if self.random:
            segment_angle_down = random_streams.normal(key[apices], 0., p["segment_angle_down_deviation"][apices],
                                                       stream="segment_angle_down")
            segment_angle_roll = random_streams.normal(key[apices], 0., p["segment_angle_roll_deviation"][apices],
                                                       stream="segment_angle_roll")
        else:
            segment_angle_down = segment_angle_roll = np.zeros(apices.size)

        # The split apices become their first segment
        cut = apices[split]
        new_length[cut] = S[split]
        new_dist_to_ramif[cut] = d0[split] - (L[split] - S[split])
        new_volume[cut] = pi * r[split] ** 2 * S[split]
        new_mass[cut] = new_volume[cut] * root_tissue_density[cut]
        fraction = new_mass[cut] / mass_before[split]
        for name in self.SHARED:
            shared[name][cut] = shared[name][cut] * fraction
        with np.errstate(divide="ignore", invalid="ignore"):
            age_up = elongation / rate
            age_down = (final + (n_segments - 1) * S) / rate
            age_elongated = 0.5 * (age_down + age_up)
            actual_cells[cut] = ((start_length * (cells + time_step) + (S - start_length) * age_elongated) / S)[split]
            thermal_cells[cut] = ((start_length * (thermal + time_step * factor)
                                   + (S - start_length) * age_elongated * factor) / S)[split]
            # The apices too short to split: the mean age of their cells
            kept = apices[~split & (rate > 0.)]
            short = ~split & (rate > 0.)
            age_elongated = 0.5 * (elongation / rate)
            actual_cells[kept] = ((start_length * (cells + time_step) + (L - start_length) * age_elongated) / L)[short]
            thermal_cells[kept] = ((start_length * (thermal + time_step * factor)
                                    + (L - start_length) * age_elongated * factor) / L)[short]

        # The new chain's values: their apex's, but for their place in the chain
        chain = {name: np.array(ds.get(name), dtype=float)[apices][owner] for name in self.COPIED}
        n_after = n_segments[owner] - rank                           # the segments after each (-1 for the apex)
        with np.errstate(divide="ignore", invalid="ignore"):
            chain_rate = rate[owner]
            cells_age = np.where(is_new_apex, 0.5 * final[owner] / chain_rate,
                                 0.5 * ((final[owner] + n_after * S[owner]) / chain_rate
                                        + (final[owner] + (n_after - 1) * S[owner]) / chain_rate))
        chain_volume = pi * r[owner] ** 2 * chain_length
        chain_mass = chain_volume * root_tissue_density[apices][owner]
        chain_fraction = chain_mass / mass_before[owner]
        chain.update(
            type=type[apices][owner], root_order=root_order[apices][owner],
            lateral_root_emergence_possibility=EMERGENCE_IMPOSSIBLE, emergence_cost=0.,
            angle_down=segment_angle_down[owner], angle_roll=segment_angle_roll[owner], length=chain_length,
            radius=r[owner], original_radius=r[owner], initial_radius=r[owner],
            potential_length=np.where(is_new_apex, final[owner], 0.),
            initial_length=np.where(is_new_apex, final[owner], 0.),
            dist_to_ramif=np.where(is_new_apex, d0[owner], d0[owner] - (L[owner] - S[owner] * rank)),
            actual_elongation=np.where(is_new_apex, elongation[owner], S[owner] * (rank - 1)),
            volume=chain_volume, struct_mass=chain_mass, actual_time_since_cells_formation=cells_age,
            thermal_time_since_cells_formation=cells_age * factor[owner], key=chain_keys)
        for resource in self.resources:
            chain[resource.concentration] = np.asarray(ds.get(resource.concentration), dtype=float)[apices][owner]
            for role in ("required", "demand", "consumption_amount", "consumption"):
                name = getattr(resource, role)
                chain[name] = (np.asarray(ds.get(name), dtype=float)[apices][owner] if resource.copied_by_new_elements
                               else np.zeros(owner.size))
        for name in self.SHARED:
            chain[name] = np.asarray(ds.get(name), dtype=float)[apices][owner] * chain_fraction

        # The sites of lateral primordia: the apices (or first segments), then the new chain's elements
        site_apex = np.concatenate([np.arange(apices.size), owner])  # each site's apex (position in apices)
        site_new = np.concatenate([np.zeros(apices.size, bool), np.ones(owner.size, bool)])
        site_parent = np.concatenate([ids[apices], -1 - np.arange(owner.size)])
        site_keys = np.concatenate([key[apices].astype(np.int64), chain_keys])
        site_distance = np.concatenate([new_dist_to_ramif[apices], chain["dist_to_ramif"]])
        site_elongation = np.concatenate([elongation, chain["actual_elongation"]])
        bearer = np.concatenate([apices, np.full(owner.size, -1)])
        has_children = np.concatenate([n_children[apices] > 0, np.zeros(owner.size, bool)])
        at = apices[site_apex]                                      # the parameters and inputs of each site's plant
        order, radius_site, factor_site = root_order[at], radius[at], temperature_modification[at]
        Dmin, IPD = p["Dmin"][at], p["IPD"][at]
        possible = ~has_children
        if self.root_order_limitation:
            possible &= ~(order + 1 > p["root_order_treshold"][at])
        mean = (radius_site - Dmin / 2.) * p["RMD"][at] + Dmin / 2.
        bearer_roll, lateral_roll = p["lateral_bearer_roll"][at], p["lateral_angle_roll"][at]
        insertion_angle = np.where(order == 1, p["lateral_insertion_angle_on_first_order"][at],
                                   p["lateral_insertion_angle_on_higher_orders"][at])
        if self.random:
            primordium_radius = random_streams.normal(site_keys, mean, mean * p["CVDD"][at], stream="lateral_radius")
            bearer_angle_roll = np.abs(random_streams.normal(site_keys, bearer_roll,
                                                             p["lateral_bearer_roll_deviation"][at],
                                                             stream="bearer_angle_roll"))
            primordium_angle_down = np.abs(random_streams.normal(site_keys, insertion_angle,
                                                                 p["lateral_insertion_angle_deviation"][at],
                                                                 stream="lateral_angle_down"))
            primordium_angle_roll = np.abs(random_streams.normal(site_keys, lateral_roll,
                                                                 p["lateral_angle_roll_deviation"][at],
                                                                 stream="lateral_angle_roll"))
        else:
            primordium_radius = mean
            bearer_angle_roll, primordium_angle_down, primordium_angle_roll = bearer_roll, insertion_angle, lateral_roll
        primordium_radius = np.minimum(primordium_radius, radius_site)
        beyond = possible & (site_distance > IPD)
        forms = beyond & (2. * primordium_radius >= Dmin)
        with np.errstate(divide="ignore", invalid="ignore"):
            rate_site = rate[site_apex]
            time_since_formation = np.where((site_elongation > 0.) & (rate_site > 0.),
                                            (site_distance - IPD) / rate_site, 0.)
        site_distance = np.where(beyond, site_distance - IPD, site_distance)        # used either way
        new_dist_to_ramif[apices] = site_distance[:apices.size]
        chain["dist_to_ramif"] = site_distance[apices.size:]
        old = forms[:apices.size]
        new_angle_roll[apices[old]] = bearer_angle_roll[:apices.size][old]
        chain["angle_roll"] = np.where(forms[apices.size:], bearer_angle_roll[apices.size:], chain["angle_roll"])

        # The primordia
        f = np.flatnonzero(forms)
        primordium_keys = child_keys(site_keys[f], "+")
        plant = {name: values[at[f]] for name, values in p.items()}
        primordia = self._nil_values(plant, TYPE_BEFORE_EMERGENCE, order[f] + 1, primordium_angle_down[f],
                                     primordium_angle_roll[f], 0., primordium_radius[f])
        if self.growth_duration_rule == "simple":                   # determinate laterals, no extender
            primordia["growth_duration"] = (plant["GDs"] * (2. * primordium_radius[f]) ** 2
                                            * self.lateral_growth_duration_factor(bearer[f]))
        else:                                                       # a subclass's rule (RootGrowth's)
            primordia["growth_duration"] = self._growth_durations(primordium_radius[f], primordium_keys, order[f] + 1,
                                                                  plant)
        primordia["actual_time_since_primordium_formation"] = time_since_formation[f]
        primordia["thermal_time_since_primordium_formation"] = time_since_formation[f] * factor_site[f]
        primordia["key"] = primordium_keys

        # The nodules, on the last segments
        nodules = {}
        nodule_parent = np.zeros(0, dtype=np.int64)
        if self.nodules:
            last = np.flatnonzero(split)                           # each split apex's last segment: its site
            last_site = np.where(n_segments[last] == 1, last, apices.size + first[last] + n_segments[last] - 2)
            children_then = has_children[last_site].astype(int) + forms[last_site]
            drawn = random_streams.uniform(site_keys[last_site], stream="nodule")
            nodule_site = last_site[(children_then < 2)
                                    & (drawn < p["nodule_formation_probability"][apices[last]])]
            nodule_parent = site_parent[nodule_site]
            at_nodule = apices[site_apex[nodule_site]]
            plant = {name: values[at_nodule] for name, values in p.items()}
            bearer_radius = radius[at_nodule]
            nodules = self._nil_values(plant, TYPE_NODULE, root_order[at_nodule] + 1,
                                       plant["nodule_insertion_angle"], 0., 0., 0.)
            nodules.update(length=bearer_radius, radius=bearer_radius, original_radius=bearer_radius,
                           volume=4 / 3. * pi * bearer_radius ** 3, key=child_keys(site_keys[nodule_site], "+", rank=1))
            nodules["struct_mass"] = (nodules["volume"] * plant["new_root_tissue_density"]
                                      * plant["struct_mass_C_content"])

        # The batch: the chains (parents first), the primordia, the nodules
        groups = ((chain, owner.size), (primordia, f.size), (nodules, nodule_parent.size))
        names = set().union(*(group for group, _ in groups))
        values = {name: np.concatenate([np.broadcast_to(np.asarray(group.get(name, self._default(name)), dtype=float),
                                                        (size,)) for group, size in groups]) for name in names}
        segment, apex_label = labels.SubOrgan.RootSegment, labels.SubOrgan.RootApex
        new = NewNodes(
            parent=np.concatenate([chain_parent, site_parent[f], nodule_parent]),
            edge=["<"] * owner.size + ["+"] * (f.size + nodule_parent.size),
            label=np.concatenate([np.where(is_new_apex, apex_label, segment), np.full(f.size, apex_label),
                                  np.full(nodule_parent.size, segment)]).tolist(),
            values=values, new_complex=np.concatenate([np.zeros(owner.size, bool), np.ones(f.size + nodule_parent.size,
                                                                                            bool)]),
            complex_levels=((scales.Organ, labels.Organ.RootInternode),),
            relabel=(ids[cut], segment))
        for name in self.SHARED:
            ds.set(name, shared[name])
        return {"dist_to_ramif": new_dist_to_ramif, "length": new_length, "volume": new_volume, "struct_mass": new_mass,
                "actual_time_since_cells_formation": actual_cells, "thermal_time_since_cells_formation": thermal_cells,
                "angle_roll": new_angle_roll, "new_elements": new}

    # ── Sites: root axes on another model's entities (nodal roots on a shoot's phytomers) ─────────────────────────
    #
    # A model of the plant (a rule component) writes nodal_axes_requested, the cumulative number of root axes it asks
    # for on each entity of the site location (a Phytomer). ArchiSimple grows the difference with those it has grown
    # (nodal_axes_emerged): each a new Axis / GrowthUnit / Phytomer / Organ chain, as its seminal roots have, its apex
    # a nodal primordium '+' on the site's bearer (its first SubOrgan: another model's element), emerging at the next
    # potential growth. The draws are keyed by lineage: the site's key (its plant's, and its rank among its plant's
    # site entities), then the axis' rank on its site; no request is lost or replaced, none drawn twice.

    # The site location (the scale of nodal_axes_requested)
    SITE = "Phytomer"
    # The per-plant parameters a new nodal axis reads
    NODAL_PARAMETERS = ("random_choice", "D_ini", "D_adv_to_D_ini_ratio", "CVDD", "GDs", "LDs",
                        "new_root_tissue_density", "life_duration_diameter_exponent", "main_roots_growth_extender",
                        "adventitious_root_azimuth", "base_root_azimuth_deviation", "base_root_insertion_angle",
                        "base_root_insertion_angle_deviation")

    @segmentation
    def _nodal_axes_emerged(self, nodal_axes_requested, nodal_axes_emerged) -> dict:
        """
        The root axes asked for on the site entities and not grown yet (the whole part of nodal_axes_requested minus
        nodal_axes_emerged), each a nodal primordium '+' on its site's bearer (ds.bearer: its first SubOrgan), with the
        seedling's nodal roots' values: its radius D_ini / 2 · D_adv_to_D_ini_ratio (drawn, CVDD), its azimuth and
        insertion angle drawn, its durations a main root's (main_roots_growth_extender), no emergence delay. A site
        without a SubOrgan yet keeps its request for a later step.
        """
        ds = self.data_structure
        labels, scales = ds.structure.labels, ds.structure.scales
        emerged = np.array(nodal_axes_emerged, dtype=float)
        missing = np.floor(np.asarray(nodal_axes_requested, dtype=float)) - emerged
        site_ids = np.asarray(ds.entity_ids(self.SITE), dtype=np.int64)
        sites = np.flatnonzero(missing >= 1.)
        bearers = (np.asarray(ds.bearer(self.SITE, site_ids[sites]), dtype=np.int64) if sites.size
                   else np.zeros(0, dtype=np.int64))
        sites, bearers = sites[bearers >= 0], bearers[bearers >= 0]
        if sites.size == 0:
            return {"nodal_axes_emerged": emerged, "new_nodal_axes": NewNodes(parent=np.zeros(0, dtype=np.int64))}

        # The new axes: per site, its missing ones, ranked after those it has
        counts = missing[sites].astype(np.int64)
        site_of = np.repeat(np.arange(sites.size), counts)          # each axis' site (its position in sites)
        rank = (emerged[sites][site_of].astype(np.int64)
                + np.arange(site_of.size) - (np.cumsum(counts) - counts)[site_of])
        site_plant = np.asarray(ds.owner("Plant", of=self.SITE), dtype=np.int64)
        plant = site_plant[sites][site_of]                           # each axis' plant (its index)
        p = {name: np.asarray(self.parameter_values(name, "Plant"), dtype=float)[plant]
             for name in self.NODAL_PARAMETERS}

        # Their keys: the site's, from its plant's key and its rank among the plant's site entities
        order = np.lexsort((site_ids, site_plant))
        site_rank = np.empty(site_ids.size, dtype=np.int64)
        site_rank[order] = np.arange(order.size) - np.searchsorted(site_plant[order], site_plant[order])
        site_keys = child_keys(plant_keys(p["random_choice"].astype(np.int64)), "/", rank=site_rank[sites][site_of])
        key = child_keys(site_keys, "+", rank=rank)

        # Their draws, as the seedling's nodal roots
        azimuth = np.abs(random_streams.normal(key, p["adventitious_root_azimuth"], p["base_root_azimuth_deviation"],
                                               stream="azimuth"))
        angle_down = np.abs(random_streams.normal(key, p["base_root_insertion_angle"],
                                                  p["base_root_insertion_angle_deviation"], stream="lateral_angle_down"))
        mean = p["D_ini"] / 2. * p["D_adv_to_D_ini_ratio"]
        radius = (np.abs(random_streams.normal(key, mean, mean * p["CVDD"], stream="lateral_radius")) if self.random
                  else mean)
        values = self._nil_values(p, TYPE_ADVENTITIOUS_BEFORE_EMERGENCE, 1, angle_down, 5, 0., radius)
        values.update(emergence_delay_in_thermal_time=0., key=key, azimuth=azimuth, axis_type=AXIS_NODAL,
                      growth_duration=p["GDs"] * (2. * radius) ** 2 * p["main_roots_growth_extender"])

        # Their complexes: per axis, an Axis of its plant, its GrowthUnit, Phytomer and Organ
        levels = ((scales.Axis, labels.Axis.Root), (scales.GrowthUnit, labels.GrowthUnit.Root),
                  (scales.Phytomer, labels.Phytomer.Root), (scales.Organ, labels.Organ.RootInternode))
        table = np.arange(len(levels) * site_of.size).reshape(site_of.size, len(levels))
        plant_ids = np.asarray(ds.entity_ids("Plant"), dtype=np.int64)
        complexes = NewComplexes(anchor=np.column_stack([plant_ids[plant], -1 - table[:, :-1]]).reshape(-1),
                                 scale=np.tile([scale for scale, _ in levels], site_of.size),
                                 label=np.tile(np.array([label for _, label in levels], dtype=object), site_of.size))
        new = NewNodes(parent=bearers[site_of], edge="+", label=labels.SubOrgan.RootApex, values=values,
                       complexes=complexes, complex=-1 - table[:, -1])
        emerged[sites] += counts
        return {"nodal_axes_emerged": emerged, "new_nodal_axes": new}

    # ── After growth (RootGrowthModel.post_growth_updating, standalone: the repartition is metafspm's) ─────────

    @postsegmentation
    def _distance_from_tip(self, length, type, distance_from_tip) -> dict:
        """Distance from the tip and the axis' apex (its node id), along the successors from the tips (a fold up the
        tree); the former distance kept."""
        apex = self._apex()
        stop = apex | (type == TYPE_NODULE)
        node_ids = np.asarray(self.data_structure.entity_ids("node"), dtype=float)
        columns = np.column_stack([np.array(length, dtype=float), node_ids])

        def update(level, out):
            nodes = level.nodes
            successors = level.children(np.ones(out.shape[0]), op="sum", edge="<")
            son_distance = level.children(out[:, 0], op="sum", edge="<")
            son_apex = level.children(out[:, 1], op="sum", edge="<")
            tip = stop[nodes] | (successors == 0)
            rows = np.empty((nodes.size, 2))
            rows[:, 0] = np.where(tip, length[nodes], son_distance + length[nodes])
            rows[:, 1] = np.where(tip, node_ids[nodes], son_apex)
            return rows

        folded = self.data_structure.fold(update, columns, direction="up")
        return {"distance_from_tip": folded[:, 0], "axis_apex_id": folded[:, 1].astype(np.int64),
                "former_distance_from_tip": np.array(distance_from_tip)}

    @postsegmentation
    def _root_hair_length(self, length):
        """The root hairs' dynamics: none in the architecture (RootGrowth's; this placeholder keeps RhizoDep's order
        of the post-growth steps: distances, root hairs, living mass, a subclass's step taking its place)."""
        return None

    @postsegmentation
    def _living_struct_mass(self, struct_mass, type) -> dict:
        """The living structural mass (none for a dead element), and the plant's total."""
        ds = self.data_structure
        living = np.array(struct_mass)
        living = np.where(np.isin(type, (TYPE_DEAD, TYPE_JUST_DEAD)), 0., living)
        return {"living_struct_mass": living, "total_living_struct_mass": ds.map_to(living, "node", "Plant", "sum")}

    @postsegmentation
    def _placement(self, length, azimuth, angle_down, angle_roll, original_radius, gravitropism, x, y, z,
                   rotation) -> dict:
        """The elements' start, end and frame, as rhizodep's drawing places them (metafspm's follow_parents, PlantGL's
        turtle): from its plant's position (minus its sowing depth), heading down, rolled by its rotation, each element
        from its parent's end turns by its azimuth (a root leaving the base), its angle_down and its angle_roll, bends
        towards the vertical by its elasticity (gravitropism times its original radius over its plant base's), and
        goes its length forward. A root borne by another model's element (a seed, a stem element) starts at that
        element's end (its x2, y2, z2: the other model's placement), heading down as a base; a root borne by a site's
        bearer at the site's position when the rule gives it (site_x, site_y, site_z: the node of the site's phytomer,
        where a shoot model draws its bearer elsewhere). Skipped without placement (a setting)."""
        if not self.placement:
            return None
        ds = self.data_structure
        plants = np.asarray(ds.entity_ids("Plant"))
        owner = np.asarray(ds.owner("Plant"))
        base_position = np.column_stack([np.asarray(x, dtype=float), np.asarray(y, dtype=float),
                                         np.asarray(z, dtype=float)]).reshape(-1, 3)    # the planting's
        base_heading = np.tile([0., 0., -1.], (plants.size, 1))       # PlantGL's turtle turned down (down(180))
        base_up = np.tile([-1., 0., 0.], (plants.size, 1))
        for k, angle in enumerate(np.asarray(rotation, dtype=float).tolist()):
            roll_right(base_heading[k], base_up[k], angle)
        parent = np.asarray(ds.parents(), dtype=np.int64)
        bases = np.flatnonzero(parent < 0)
        first_bases = bases[np.unique(owner[bases], return_index=True)[1]]      # each plant's first: its collar
        reference = np.ones(plants.size)
        reference[owner[first_bases]] = np.where(original_radius[first_bases] > 0., original_radius[first_bases], 1.)
        elasticity = np.asarray(gravitropism, dtype=float) * original_radius / reference[owner]
        start = base_position[owner]
        borne, bearers = self._borne_bases(bases)
        if borne.size:
            start[borne] = self._bearer_ends(bearers)
        position, heading, up, end = follow_parents(
            np.asarray(ds.order("pre"), dtype=np.int64), parent, start, base_heading[owner],
            base_up[owner], np.asarray(azimuth, dtype=float), np.asarray(angle_down, dtype=float),
            np.asarray(angle_roll, dtype=float), elasticity, np.asarray(length, dtype=float), np.array([0., 0., -1.]))
        return {"x1": position[:, 0], "y1": position[:, 1], "z1": position[:, 2], "x2": end[:, 0], "y2": end[:, 1],
                "z2": end[:, 2], "heading_x": heading[:, 0], "heading_y": heading[:, 1], "heading_z": heading[:, 2],
                "up_x": up[:, 0], "up_y": up[:, 1], "up_z": up[:, 2]}

    def _borne_bases(self, bases) -> tuple:
        """(the *bases* (node indices) borne by an element outside the component's entities, those elements' ids): a
        seminal root on a seed, a nodal root on a stem element."""
        ds = self.data_structure
        structure = ds.structure
        ids = np.asarray(ds.entity_ids("node"), dtype=np.int64)[bases]
        parents = [structure.parent(int(vid)) for vid in ids.tolist()]
        borne = np.array([parent is not None for parent in parents], dtype=bool)
        return bases[borne], np.array([parent for parent in parents if parent is not None], dtype=np.int64)

    def _bearer_ends(self, bearers) -> np.ndarray:
        """The end (x2, y2, z2) of each of *bearers*, elements of another model sharing the plant, its placement (one
        variable for every element: the shoot model's x2 is ArchiSimple's), as an (n, 3) array; the position of the
        site a bearer bears roots for instead when the rule gives it (site_x, site_y, site_z of the bearer's site, its
        first SubOrgan's Phytomer: finite)."""
        ds = self.data_structure
        base = ds.base                               # the entity view's DataStructure: its values outside the view
        index = np.atleast_1d(base.index_of(bearers))
        ends = np.column_stack([np.asarray(base.get(name), dtype=float)[index] for name in ("x2", "y2", "z2")])
        if not base.has("site_x"):
            return ends
        site = np.asarray(base.owner(self.SITE), dtype=np.int64)[index]
        known = site >= 0
        site_ids = np.asarray(base.entity_ids(self.SITE), dtype=np.int64)[site[known]]
        own_bearer = np.zeros(index.size, dtype=bool)
        own_bearer[known] = np.asarray(base.bearer(self.SITE, site_ids), dtype=np.int64) == np.asarray(bearers)[known]
        positions = np.column_stack([np.asarray(base.get(name), dtype=float) for name in ("site_x", "site_y", "site_z")])
        given = np.zeros(index.size, dtype=bool)
        given[own_bearer] = np.isfinite(positions[site[own_bearer]]).all(axis=1)
        ends[given] = positions[site[given]]
        return ends
