"""The users' entry point (openalea.archisimple.simulation): its summary, tables and given inputs agree with the
component run by run.run, and its inputs act as the model says."""
import numpy as np
import pandas as pd
import pytest

from openalea.archisimple.run import run
from openalea.archisimple.simulation import MAIN_PARAMETERS, _value_at, parameters, simulate

DAYS = 3


@pytest.fixture(scope="module")
def default():
    return simulate(days=DAYS)


def test_the_summary_is_the_component_run_alone(default):
    alone = run(None, n_steps=24 * DAYS, record_states=False).scene.populations[0].data_structure
    last = default.summary.iloc[-1]
    assert list(default.summary["day"]) == list(range(DAYS + 1))
    assert last["root_length"] == pytest.approx(float(np.sum(alone.get("length"))), rel=1e-12)
    assert last["structural_mass"] == pytest.approx(float(alone.get("total_living_struct_mass")[0]), rel=1e-12)
    roots = default.roots()
    assert last["depth"] == pytest.approx(-min(roots["z1"].min(), roots["z2"].min()))
    assert last["root_tips"] == int(((roots["kind"] == "apex") & (roots["length"] > 0)).sum())


def test_the_depth_profile_holds_the_whole_length(default):
    profile = default.depth_profile(layer=0.02)
    assert profile["root_length"].sum() == pytest.approx(default.summary.iloc[-1]["root_length"], rel=1e-12)
    assert (profile["bottom"] - profile["top"]).round(12).eq(0.02).all()


def test_parameters_table():
    table = parameters({"EL": 1e-3})
    assert tuple(table["name"][:len(MAIN_PARAMETERS)]) == MAIN_PARAMETERS
    assert table.loc[table["name"] == "EL", "value"].item() == 1e-3
    assert len(parameters(main_only=True)) == len(MAIN_PARAMETERS)


def test_a_parameter_changes_the_root_system(default):
    faster = simulate({"EL": 2 * 0.00065}, days=DAYS)
    assert faster.summary.iloc[-1]["depth"] > default.summary.iloc[-1]["depth"]
    assert faster.parameters == {"EL": 2 * 0.00065}


def test_given_inputs():
    warm, cold = simulate(days=DAYS, soil_temperature=20.), simulate(days=DAYS, soil_temperature=pd.Series(
        [5., 5.], index=[0., DAYS]))
    assert cold.summary.iloc[-1]["root_length"] < warm.summary.iloc[-1]["root_length"]
    unlimited, starved = simulate(days=DAYS), simulate(days=DAYS, offered_mass=lambda day: 1e-4)
    assert starved.summary.iloc[-1]["structural_mass"] < unlimited.summary.iloc[-1]["structural_mass"]


def test_values_at_a_day():
    assert _value_at(3., 1.5) == 3.
    assert _value_at([0., 10., 20.], 1.5) == 15.
    assert _value_at(pd.Series([0., 4.], index=[0., 2.]), 0.5) == 1.
    assert _value_at(lambda day: 2 * day, 1.5) == 3.


def test_draw(default):
    import matplotlib
    matplotlib.use("Agg")
    ax = default.draw()
    assert ax.collections and ax.get_xlabel() == "x (m)"
    default.draw(color_by="radius")
