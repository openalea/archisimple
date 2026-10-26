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

Every quantity is in the model's units: m, g, s; the summary's time in days.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from openalea.archisimple.architecture import RootArchitecture
from openalea.archisimple.run import record, scene

DAY = 86400.

# ArchiSimple's parameters (Pagès et al., 2014, Table 1), in the order of the paper
MAIN_PARAMETERS = ("D_ini", "Dmin", "EL", "GDs", "IPD", "RMD", "CVDD", "SGC", "LDs", "new_root_tissue_density",
                   "n_seminal_roots", "n_adventitious_roots", "ER")


def parameters(values: dict = None, main_only: bool = False) -> pd.DataFrame:
    """The component's parameters, one row each: its name, its value (the default, or the one in *values*), its unit,
    its description, and whether it is one of ArchiSimple's main parameters (those first)."""
    declarations = RootArchitecture.declarations()
    table = declarations[declarations["kind"] == "parameter"][["name", "default", "unit", "description"]]
    table = table.rename(columns={"default": "value"}).reset_index(drop=True)
    for name, value in (values or {}).items():
        table.loc[table["name"] == name, "value"] = value
    table["main"] = table["name"].isin(MAIN_PARAMETERS)
    order = {name: rank for rank, name in enumerate(MAIN_PARAMETERS)}
    table = table.assign(rank=table["name"].map(order).fillna(len(order))).sort_values("rank", kind="stable")
    table = table.drop(columns="rank").reset_index(drop=True)
    return table[table["main"]].reset_index(drop=True) if main_only else table


def _value_at(value, day: float) -> float:
    """A given input at *day*: a number; a function of the day; a pandas Series indexed by day, or a sequence (one
    value per day from day 0), linearly interpolated."""
    if callable(value):
        return float(value(day))
    if isinstance(value, pd.Series):
        return float(np.interp(day, value.index.to_numpy(dtype=float), value.to_numpy(dtype=float)))
    if np.ndim(value) > 0:
        values = np.asarray(value, dtype=float)
        return float(np.interp(day, np.arange(values.size), values))
    return float(value)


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
        root from the seed, 2: its laterals, ...), its length (m), radius (m), structural mass (g), start (x1, y1, z1)
        and end (x2, y2, z2) in m (z negative below the soil surface)."""
        ds = self.data_structure
        table = pd.DataFrame({name: np.asarray(ds.get(name)) for name in (
            "root_order", "length", "radius", "struct_mass", "x1", "y1", "z1", "x2", "y2", "z2")})
        table.insert(0, "kind", np.where(np.asarray(ds.labels()) == "RootApex", "apex", "segment"))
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


def _summary_row(day: float, ds) -> dict:
    emerged_tips = (np.asarray(ds.labels()) == "RootApex") & (np.asarray(ds.get("length")) > 0.)
    z = np.minimum(np.asarray(ds.get("z1")), np.asarray(ds.get("z2")))
    return dict(day=day, root_length=float(np.sum(ds.get("length"))), depth=float(max(0., -z.min())),
                root_tips=int(np.sum(emerged_tips)),
                structural_mass=float(np.asarray(ds.get("total_living_struct_mass"))[0]))


def simulate(parameters: dict = None, days: float = 10., time_step: float = 3600., every: float = 1.,
             soil_temperature=None, offered_mass=None) -> Simulation:
    """Grow one plant's root system for *days* days, in steps of *time_step* seconds (an hour by default), from the
    component's default parameters changed by *parameters* ({name: value}, e.g. a set of
    openalea.archisimple.parameter_sets). The summary is recorded every *every* days (and at the start and the end).
    Keep *time_step* to an hour or less: once laterals emerge, longer steps give more growth (10 days of the defaults:
    2.9 m of roots at 15 min, 3.4 m at 1 h, 8.9 m at 1 day).

    Given inputs (each a number, a function of the day, or a pandas Series indexed by day):
    *soil_temperature* (°C; 15 by default), the temperature the roots grow at;
    *offered_mass* (g of structural mass per day; unlimited by default), the mass a shoot offers the roots' growth: with
    less than the potential growth demands, the roots grow less (ArchiSimple's satisfaction coefficient)."""
    built = scene(dict(parameters or {}), time_step=time_step)
    ds = built.populations[0].data_structure
    n_steps = int(round(days * DAY / time_step))
    record_every = max(1, int(round(every * DAY / time_step)))
    rows = [_summary_row(0., ds)]
    for step in range(n_steps):
        day = step * time_step / DAY
        if soil_temperature is not None:
            ds.set("soil_temperature", np.full(ds.n_nodes(), _value_at(soil_temperature, day)))
        if offered_mass is not None:
            ds.set("struct_mass_input", np.full(len(ds.entity_ids("Plant")),
                                                _value_at(offered_mass, day) * time_step / DAY))
        built.run()
        if (step + 1) % record_every == 0 or step == n_steps - 1:
            rows.append(_summary_row((step + 1) * time_step / DAY, ds))
    return Simulation(scene=built, summary=pd.DataFrame(rows), parameters=dict(parameters or {}))
