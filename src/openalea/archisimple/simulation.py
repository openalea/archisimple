"""
ArchiSimple for users: a root system grown in a few lines, its results as tables.

    from openalea.archisimple.simulation import simulate, parameters

    result = simulate(days=10)                  one plant, the default parameters
    result.summary                              per day: root length, depth, emerged root tips, structural mass
    result.roots()                              per root element at the end: order, length, radius, position
    result.depth_profile(layer=0.05)            root length per soil layer
    result.draw()                               the root system seen from the side
    parameters()                                every parameter: its value, unit and description
    simulate({"EL": 8e-4}, days=10)             another elongation rate
    simulate(days=10, soil_temperature=series)  a measured soil temperature (°C), by day
    simulate(days=10, outputs="outputs")        the run's files too: run.json, scenario.json, the
                                                summary and the plant's summaries (summaries/hand_declared/summary.csv,
                                                summaries/Plant/), its frames (encoding3d, every day,
                                                packed into frames.fspm.zip)

Every quantity is in the model's units: m, mtg, s; the summary's time in days. The scene runs with metafspm's
forcings (the given inputs) and SceneRecorder (the summary, and the files with *outputs*).
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from openalea.metafspm.coupling.durations import positive_duration
from openalea.metafspm.coupling.forcings import as_forcing, forcing_mean, forcing_value
from openalea.metafspm.scene.recorder import SceneRecorder
from openalea.metafspm.scene.scenarios import parameter_table

from openalea.archisimple.architecture import RootArchitecture
from openalea.archisimple.run import record, scene

DAY = 86400.

# ArchiSimple's parameters (Pagès et al., 2014, Table 1), in the order of the paper
MAIN_PARAMETERS = ("D_ini", "Dmin", "EL", "GDs", "IPD", "RMD", "CVDD", "SGC", "LDs", "new_root_tissue_density",
                   "n_seminal_roots", "n_adventitious_roots", "ER")


def parameters(values: dict = None, main_only: bool = False) -> pd.DataFrame:
    """The component's parameters, one row each: its name, its value (the default, or the one in *values*), its unit,
    its description, its bounds (min_value, max_value), and whether it is one of ArchiSimple's main parameters (those
    first)."""
    table = parameter_table(RootArchitecture, values=values, main=MAIN_PARAMETERS, roles=("parameter",))
    table = table.drop(columns="component")
    return table[table["main"]].reset_index(drop=True) if main_only else table


class _PerSecond:
    """A mass offered by day (g day-1), a function of the day, as a rate (g s-1) at the scene time (picklable)."""

    def __init__(self, per_day):
        self.per_day = as_forcing(per_day, time_unit=DAY)

    def __call__(self, time: float) -> float:
        return forcing_value(self.per_day, time) / DAY

    def mean(self, start: float, end: float) -> float:
        """The mean rate over [start, end] (s): exact for a table, as the forcings' (forcing_mean)."""
        return forcing_mean(self.per_day, start, end) / DAY


@dataclass
class Simulation:
    """A grown root system: its *summary* (a DataFrame, one row per recorded day) and its *scene* (metafspm's, for
    more: its DataStructure holds every variable of every root element)."""
    scene: object
    summary: pd.DataFrame
    parameters: dict

    @property
    def data_structure(self):
        return self.scene.populations[0].data_structure

    def roots(self) -> pd.DataFrame:
        """The root elements now, one row each: whether it is an apex (a root tip) or a segment, its root order (1: a
        root from the seed, 2: its laterals, ...), its length (m), radius (m), structural mass (mtg), start (x1, y1, z1)
        and end (x2, y2, z2) in m (z negative below the soil surface)."""
        data_structure = self.data_structure
        table = pd.DataFrame({name: np.asarray(data_structure.get(name)) for name in (
            "root_order", "length", "radius", "struct_mass", "x1", "y1", "z1", "x2", "y2", "z2")})
        table.insert(0, "kind", np.where(np.asarray(data_structure.labels()) == "RootApex", "apex", "segment"))
        return table

    def depth_profile(self, layer: float = 0.05) -> pd.DataFrame:
        """The root length (m) in each soil layer of *layer* m, from the surface down: each element counted in the
        layer of its middle."""
        roots = self.roots()
        depth = -(roots["z1"] + roots["z2"]) / 2.
        bottom = max(layer, np.ceil(depth.max() / layer) * layer)
        edges = np.arange(0., bottom + layer / 2., layer)
        length, _ = np.histogram(depth.clip(0.), bins=edges, weights=roots["length"])
        return pd.DataFrame({"top": edges[:-1], "bottom": edges[1:], "root_length": length})

    def draw(self, ax=None, color_by: str = "root_order"):
        """The root system seen from the side (x, z), coloured by *color_by* (a variable of the elements: root_order,
        radius, ...); returns the matplotlib axes."""
        import matplotlib.pyplot as plt
        from openalea.archisimple.drawing import draw_root_system

        if ax is None:
            _, ax = plt.subplots(figsize=(5, 6))
        lines = draw_root_system(ax, record(self.scene), color_by=color_by, linewidth_by_radius=True)
        if color_by == "root_order":                       # whole numbers: one colour per order
            from matplotlib.colors import BoundaryNorm
            orders = np.arange(1, max(1, int(np.nanmax(lines.get_array()))) + 1)
            lines.set_cmap(plt.get_cmap("viridis", orders.size))
            lines.set_norm(BoundaryNorm(np.append(orders, orders[-1] + 1) - 0.5, orders.size))
            ax.figure.colorbar(lines, ax=ax, label="root order", shrink=0.7, ticks=orders)
        else:
            ax.figure.colorbar(lines, ax=ax, label=color_by, shrink=0.7)
        ax.set_xlabel("x (m)")
        ax.set_ylabel("z (m)")
        return ax


def _summary_row(scene) -> dict:
    """The summary at the scene's time: the day, root length, rooting depth, emerged root tips, structural mass."""
    data_structure, day = scene.populations[0].data_structure, scene.time / DAY
    emerged_tips = (np.asarray(data_structure.labels()) == "RootApex") & (np.asarray(data_structure.get("length")) > 0.)
    z = np.minimum(np.asarray(data_structure.get("z1")), np.asarray(data_structure.get("z2")))
    return dict(day=day, root_length=float(np.sum(data_structure.get("length"))), depth=float(max(0., -z.min())),
                root_tips=int(np.sum(emerged_tips)),
                structural_mass=float(np.asarray(data_structure.get("total_living_struct_mass"))[0]))


def simulate(parameters: dict = None, days: float = 10., time_step="1 h", every="1 d",
             soil_temperature=None, offered_mass=None, outputs: str = None, compute=None) -> Simulation:
    """Grow one plant's root system for *days* days, in steps of *time_step* (a duration, "1 h" by default; or s),
    from the component's default parameters changed by *parameters* ({name: value}, e.g. a set of
    openalea.archisimple.parameter_sets). The summary is recorded every *every* (a duration, "1 d" by default: a
    whole number of steps; and at the start and the end).
    Keep *time_step* to an hour or less: once laterals emerge, longer steps give more growth (10 days of the defaults:
    2.9 m of roots at 15 min, 3.4 m at 1 h, 8.9 m at 1 day).

    Given inputs (each a number, a function of the day, or a pandas Series indexed by day):
    *soil_temperature* (°C; 15 by default), the temperature the roots grow at;
    *offered_mass* (g of structural mass per day; unlimited by default), the mass a shoot offers the roots' growth: with
    less than the potential growth demands, the roots grow less (ArchiSimple's satisfaction coefficient).

    *outputs*: a folder for the run's files (metafspm's SceneRecorder): run.json, scenario.json,
    summaries/hand_declared/summary.csv (the summary), summaries/Plant/RootArchitectureOnly/summaries.csv (every
    variable summed over the plant, every step) and a frame of the root system every day (frames.fspm.zip, for
    ParaView or another platform: the frames folder packed at the end, the archive checked, then the folder removed).
    *compute*: the Scene's run configuration (metafspm's Compute: its threads, those of a reduction's
    kinds included, its sparse solver, its memory trim; None: Compute())."""
    forcings = {}
    if soil_temperature is not None:
        forcings["soil_temperature"] = as_forcing(soil_temperature, time_unit=DAY)
    if offered_mass is not None:
        forcings["struct_mass_input"] = _PerSecond(offered_mass)
    time_step = positive_duration(time_step, "time_step")
    recorder = SceneRecorder(outputs, summaries=outputs is not None, tables={"summary": _summary_row},
                             table_period=every, frame_period="1 d" if outputs is not None else None,
                             pack_at_finish=outputs is not None)
    built = scene(dict(parameters or {}), time_step=time_step, forcings=forcings, recorder=recorder, compute=compute)
    built.simulate(int(round(days * DAY / time_step)))
    return Simulation(scene=built, summary=recorder.table("summary"), parameters=dict(parameters or {}))
