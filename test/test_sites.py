"""ArchiSimple on a plant another model builds (metafspm's anchors, sites and entity views): a stand-in seed and shoot
(a Seed SubOrgan, then a phytomer of stem elements) built first, ArchiSimple's seedling anchored on the seed
(root_anchor), its view its roots only, nodal roots grown where the plant model asks for them (nodal_axes_requested,
here written by the test in a rule component's place)."""
import numpy as np
import pytest

from openalea.archisimple.architecture import (AXIS_NODAL, TYPE_ADVENTITIOUS_BEFORE_EMERGENCE, TYPE_EMERGED,
                                               RootArchitecture)
from openalea.archisimple.parameter_sets import WHEAT, WHEAT_ON_A_SHOOT
from openalea.metafspm.coupling.component import StructuralComponent
from openalea.metafspm.coupling.composite_wrapper import CompositeModel
from openalea.metafspm.data_structure.configs import PropsConfig
from openalea.metafspm.data_structure.mpg import AnchorError
from openalea.metafspm.scene.population import Planting, planting
from openalea.metafspm.scene.scene import Scene

CROWN_HEIGHT = 0.02             # m, the stand-in crown above the seed


class StandInShoot(StructuralComponent):
    """A seed initiator and a shoot: the Seed SubOrgan (its Phytomer's, at the planting's position), then a phytomer
    of two StemElements '<' on it (the crown, CROWN_HEIGHT above the seed), each placed (x1 ... z2)."""

    @classmethod
    def initiate_plant(cls, g, plant, scenario):
        s, L = g.scales, g.labels
        unit = g.add_component(g.add_component(plant, **PropsConfig(scale=s.Axis, edge_type='/', label=L.Axis.Shoot)),
                               **PropsConfig(scale=s.GrowthUnit, edge_type='/', label=L.GrowthUnit.Shoot))

        def organ():
            phytomer = g.add_component(unit, **PropsConfig(scale=s.Phytomer, edge_type='/', label=L.Phytomer.Shoot))
            return g.add_component(phytomer, **PropsConfig(scale=s.Organ, edge_type='/', label=L.Organ.StemInternode))

        x, y, z = (g.property(name)[plant] for name in ("x", "y", "z"))
        seed = g.add_component(organ(), **PropsConfig(scale=s.SubOrgan, edge_type='/', label=L.SubOrgan.Seed))
        crown = organ()
        first = g.add_component_with_topo(crown, seed, **PropsConfig(scale=s.SubOrgan, edge_type='<',
                                                                     label=L.SubOrgan.StemElement))
        second = g.add_child(first, **PropsConfig(scale=s.SubOrgan, edge_type='<', label=L.SubOrgan.StemElement))
        for vid, (bottom, top) in ((seed, (z, z)), (first, (z, z + CROWN_HEIGHT / 2.)),
                                   (second, (z + CROWN_HEIGHT / 2., z + CROWN_HEIGHT))):
            for name, value in (("x1", x), ("y1", y), ("z1", bottom), ("x2", x), ("y2", y), ("z2", top)):
                g.property(name)[vid] = value


class ShootAndRoots(CompositeModel):
    """The plant model: the stand-in shoot, then ArchiSimple (anchored by its scenario's root_anchor)."""
    initiators = (StandInShoot, RootArchitecture)

    def __init__(self, data_structure, time_step):
        self.growth = RootArchitecture(data_structure=data_structure, time_step=time_step)
        self.couple(self.growth)

    def run(self):
        self.growth()


def anchored_scene(parameters=None, position=Planting(0.1, 0.05, -0.03, 30.)):
    scenario = dict(WHEAT_ON_A_SHOOT, root_anchor={"label": "Seed"}, **(parameters or {}))
    return Scene(planting([position], ShootAndRoots, plant_scenarios=[scenario]), time_step=3600)


def suborgans(g, label):
    return [v for v in g.vertices(scale=g.scales.SubOrgan) if g.label(v) == getattr(g.labels.SubOrgan, label)]


def crown_phytomer(g):
    """The stand-in shoot's phytomer bearing the stem elements, and its bearer (its first stem element)."""
    first = min(suborgans(g, "StemElement"))
    return g.complex_at_scale(first, g.scales.Phytomer), first


def nodal_roots(g, bearer):
    return sorted(v for v in g.children(bearer) if g.label(v) == g.labels.SubOrgan.RootApex)


def request(scene, phytomer, count):
    """The rule component's part: the cumulative number of nodal axes asked for on *phytomer*."""
    ds = scene.populations[0].data_structure
    requested = np.array(ds.get("nodal_axes_requested"))
    requested[ds.index_of([phytomer], location="Phytomer")] = count
    ds.set("nodal_axes_requested", requested)


def test_the_seedling_hangs_on_the_seed_and_sees_its_roots_only():
    scene = anchored_scene()
    ds = scene.populations[0].data_structure
    g = ds.structure
    growth = scene.populations[0].instance.growth
    view = growth.data_structure
    (seed,) = suborgans(g, "Seed")
    assert set(view.labels().tolist()) == {"RootSegment", "RootApex"}
    assert view.n_nodes() == ds.n_nodes() - 3                       # the seed and the two stem elements left out
    on_seed = [v for v in g.children(seed) if g.edge_type(v) == '+']
    assert len(on_seed) == 6                                        # the primary root's collar and five seminal roots
    assert all(g.label(v) in (g.labels.SubOrgan.RootSegment, g.labels.SubOrgan.RootApex) for v in on_seed)
    assert np.sum(view.parents() < 0) == 6                          # each a base of the view
    for _ in range(3):
        scene.run()
    x1, y1, z1 = (np.asarray(view.get(name)) for name in ("x1", "y1", "z1"))
    bases = np.flatnonzero(view.parents() < 0)
    np.testing.assert_allclose(np.column_stack([x1, y1, z1])[bases], np.tile([0.1, 0.05, -0.03], (6, 1)), atol=1e-15)
    assert len(suborgans(g, "Seed")) == 1 and len(suborgans(g, "StemElement")) == 2      # the shoot untouched


def test_requested_nodal_axes_grow_on_their_site_s_bearer():
    scene = anchored_scene()
    ds = scene.populations[0].data_structure
    g = ds.structure
    view = scene.populations[0].instance.growth.data_structure
    phytomer, bearer = crown_phytomer(g)
    assert ds.bearer("Phytomer", [phytomer])[0] == bearer
    scene.run()
    assert nodal_roots(g, bearer) == []
    request(scene, phytomer, 3)
    scene.run()
    first = nodal_roots(g, bearer)
    assert len(first) == 3 and all(g.edge_type(v) == '+' for v in first)
    axes = {g.complex_at_scale(v, g.scales.Axis) for v in first}
    assert len(axes) == 3 and all(g.label(a) == g.labels.Axis.Root for a in axes)            # each its own axis
    emerged = np.asarray(ds.get("nodal_axes_emerged"))[ds.index_of([phytomer], location="Phytomer")]
    assert emerged[0] == 3
    index = view.index_of(first)
    assert np.all(np.asarray(view.get("type"))[index] == TYPE_ADVENTITIOUS_BEFORE_EMERGENCE)
    assert np.all(np.asarray(view.get("axis_type"))[index] == AXIS_NODAL)
    assert len(set(np.asarray(view.get("key"))[index].tolist())) == 3
    np.testing.assert_allclose(np.asarray(view.get("z1"))[index], -0.03 + CROWN_HEIGHT / 2., atol=1e-15)

    # A second request: the difference only, the axes grown kept
    request(scene, phytomer, 5)
    scene.run()
    second = nodal_roots(g, bearer)
    assert len(second) == 5 and set(first) < set(second)
    assert np.asarray(ds.get("nodal_axes_emerged"))[ds.index_of([phytomer], location="Phytomer")][0] == 5
    scene.run()                                                     # nothing new asked for: nothing new
    assert len(nodal_roots(g, bearer)) == 5
    for _ in range(24):
        scene.run()
    index = view.index_of(first)
    grown = [v for v in first if np.asarray(view.get("type"))[view.index_of(v)] == TYPE_EMERGED
             or g.label(v) == g.labels.SubOrgan.RootSegment]
    assert len(grown) == 3                                          # emerged and grown (segmented)
    assert np.all(np.asarray(view.get("length"))[index] > 0.)


def test_nodal_axes_start_at_their_site_s_position_when_the_rule_gives_it():
    """site_x, site_y, site_z (the rule's: the site's node) place the roots grown on the site's bearer; NaN (the
    default) leaves them at the bearer's end; the seminal roots, on the seed, stay at the seed."""
    scene = anchored_scene()
    ds = scene.populations[0].data_structure
    g = ds.structure
    view = scene.populations[0].instance.growth.data_structure
    phytomer, bearer = crown_phytomer(g)
    site = ds.index_of([phytomer], location="Phytomer")
    node = np.array([0.105, 0.045, -0.03 + 0.25 * CROWN_HEIGHT])
    for name, value in zip(("site_x", "site_y", "site_z"), node):
        values = np.array(ds.get(name))
        assert np.isnan(values).all()                                   # by default: no position given
        values[site] = value
        ds.set(name, values)
    request(scene, phytomer, 2)
    scene.run()
    index = view.index_of(nodal_roots(g, bearer))
    start = np.column_stack([np.asarray(view.get(name))[index] for name in ("x1", "y1", "z1")])
    np.testing.assert_allclose(start, np.tile(node, (2, 1)), atol=1e-15)
    bases = np.flatnonzero(view.parents() < 0)
    seminal = [k for k in bases.tolist() if k not in set(np.asarray(index).tolist())]
    np.testing.assert_allclose(np.asarray(view.get("z1"))[seminal], -0.03, atol=1e-15)     # on the seed

    values = np.array(ds.get("site_z"))
    values[site] = np.nan                                               # none given: the bearer's end
    ds.set("site_z", values)
    scene.run()
    np.testing.assert_allclose(np.asarray(view.get("z1"))[index], -0.03 + CROWN_HEIGHT / 2., atol=1e-15)


def test_nodal_axes_draws_depend_on_their_lineage_only():
    """The same request on the same site gives the same roots, whatever was asked for before (in one or two
    requests)."""
    def grown(requests):
        scene = anchored_scene()
        g = scene.populations[0].data_structure.structure
        phytomer, bearer = crown_phytomer(g)
        for count in requests:
            request(scene, phytomer, count)
            scene.run()
        view = scene.populations[0].instance.growth.data_structure
        index = view.index_of(nodal_roots(g, bearer))
        return {name: np.sort(np.asarray(view.get(name))[index]) for name in ("key", "radius", "angle_down",
                                                                               "azimuth")}
    at_once, in_two = grown([4]), grown([1, 4])
    for name in at_once:
        np.testing.assert_array_equal(at_once[name], in_two[name])


def test_a_missing_anchor_is_named():
    with pytest.raises(AnchorError, match="no SubOrgan 'Seed'"):
        Scene(planting([Planting()], ShootAndRoots, plant_scenarios=[dict(WHEAT, root_anchor={"label": "Seed",
                                                                                               "where": {"z1": 1.}})]),
              time_step=3600)
    with pytest.raises(ValueError, match="'\\+' or '<'"):
        Scene(planting([Planting()], ShootAndRoots, plant_scenarios=[dict(WHEAT, root_anchor={"label": "Seed",
                                                                                               "edge": "/"})]),
              time_step=3600)
