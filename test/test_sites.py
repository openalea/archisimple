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
    of two StemElements '<' on it (the crown, CROWN_HEIGHT above the seed), placed topologically (metafspm's
    MPG.add_element)."""

    @classmethod
    def initiate_plant(cls, mtg, plant, scenario):
        seed = mtg.add_element("Seed", complex=mtg.add_organ(plant, "StemInternode"), direction=(0., 0., 0.))
        first = mtg.add_element("StemElement", complex=mtg.add_organ(mtg.complex_at_scale(seed, mtg.scales.GrowthUnit),
                                                                 "StemInternode"),
                              parent=seed, edge="<", direction=(0., 0., 1.), length=CROWN_HEIGHT / 2.)
        mtg.add_element("StemElement", parent=first, direction=(0., 0., 1.), length=CROWN_HEIGHT / 2.)


class ShootAndRoots(CompositeModel):
    """The plant model: the stand-in shoot, then ArchiSimple (anchored by its scenario's root_anchor)."""
    initiators = (StandInShoot, RootArchitecture)

    parts = {"growth": RootArchitecture}


def anchored_scene(parameters=None, position=Planting(0.1, 0.05, 0.03, 30.)):
    scenario = dict(WHEAT_ON_A_SHOOT, root_anchor={"label": "Seed"}, **(parameters or {}))
    return Scene(planting([position], ShootAndRoots, plant_scenarios=[scenario]), time_step=3600)


def suborgans(mtg, label):
    return [v for v in mtg.vertices(scale=mtg.scales.SubOrgan) if mtg.label(v) == getattr(mtg.labels.SubOrgan, label)]


def crown_phytomer(mtg):
    """The stand-in shoot's phytomer bearing the stem elements, and its bearer (its last stem element along its axis:
    the element at its node, the crown's top)."""
    last = max(suborgans(mtg, "StemElement"))
    return mtg.complex_at_scale(last, mtg.scales.Phytomer), last


def nodal_roots(mtg, bearer):
    return sorted(v for v in mtg.children(bearer) if mtg.label(v) == mtg.labels.SubOrgan.RootApex)


def request(scene, phytomer, count):
    """The rule component's part: the cumulative number of nodal axes asked for on *phytomer*."""
    data_structure = scene.populations[0].data_structure
    requested = np.array(data_structure.get("nodal_axes_requested"))
    requested[data_structure.index_of([phytomer], location="Phytomer")] = count
    data_structure.set("nodal_axes_requested", requested)


def test_the_seedling_hangs_on_the_seed_and_sees_its_roots_only():
    scene = anchored_scene()
    data_structure = scene.populations[0].data_structure
    mtg = data_structure.structure
    growth = scene.populations[0].instance.growth
    view = growth.data_structure
    (seed,) = suborgans(mtg, "Seed")
    assert set(view.labels().tolist()) == {"RootSegment", "RootApex"}
    assert view.n_nodes() == data_structure.n_nodes() - 3                       # the seed and the two stem elements left out
    on_seed = [v for v in mtg.children(seed) if mtg.edge_type(v) == '+']
    assert len(on_seed) == 6                                        # the primary root's collar and five seminal roots
    assert all(mtg.label(v) in (mtg.labels.SubOrgan.RootSegment, mtg.labels.SubOrgan.RootApex) for v in on_seed)
    assert np.sum(view.parents() < 0) == 6                          # each a base of the view
    for _ in range(3):
        scene.run()
    x1, y1, z1 = (np.asarray(view.get(name)) for name in ("x1", "y1", "z1"))
    bases = np.flatnonzero(view.parents() < 0)
    np.testing.assert_allclose(np.column_stack([x1, y1, z1])[bases], np.tile([0.1, 0.05, -0.03], (6, 1)), atol=1e-15)
    assert len(suborgans(mtg, "Seed")) == 1 and len(suborgans(mtg, "StemElement")) == 2      # the shoot untouched


def test_requested_nodal_axes_grow_on_their_site_s_bearer():
    scene = anchored_scene()
    data_structure = scene.populations[0].data_structure
    mtg = data_structure.structure
    view = scene.populations[0].instance.growth.data_structure
    phytomer, bearer = crown_phytomer(mtg)
    assert data_structure.bearer("Phytomer", [phytomer])[0] == bearer
    scene.run()
    assert nodal_roots(mtg, bearer) == []
    request(scene, phytomer, 3)
    scene.run()
    first = nodal_roots(mtg, bearer)
    assert len(first) == 3 and all(mtg.edge_type(v) == '+' for v in first)
    axes = {mtg.complex_at_scale(v, mtg.scales.Axis) for v in first}
    assert len(axes) == 3 and all(mtg.label(a) == mtg.labels.Axis.Root for a in axes)            # each its own axis
    emerged = np.asarray(data_structure.get("nodal_axes_emerged"))[data_structure.index_of([phytomer], location="Phytomer")]
    assert emerged[0] == 3
    index = view.index_of(first)
    assert np.all(np.asarray(view.get("type"))[index] == TYPE_ADVENTITIOUS_BEFORE_EMERGENCE)
    assert np.all(np.asarray(view.get("axis_type"))[index] == AXIS_NODAL)
    assert len(set(np.asarray(view.get("key"))[index].tolist())) == 3
    np.testing.assert_allclose(np.asarray(view.get("z1"))[index], -0.03 + CROWN_HEIGHT, atol=1e-15)    # its node

    # A second request: the difference only, the axes grown kept
    request(scene, phytomer, 5)
    scene.run()
    second = nodal_roots(mtg, bearer)
    assert len(second) == 5 and set(first) < set(second)
    assert np.asarray(data_structure.get("nodal_axes_emerged"))[data_structure.index_of([phytomer], location="Phytomer")][0] == 5
    scene.run()                                                     # nothing new asked for: nothing new
    assert len(nodal_roots(mtg, bearer)) == 5
    for _ in range(24):
        scene.run()
    index = view.index_of(first)
    grown = [v for v in first if np.asarray(view.get("type"))[view.index_of(v)] == TYPE_EMERGED
             or mtg.label(v) == mtg.labels.SubOrgan.RootSegment]
    assert len(grown) == 3                                          # emerged and grown (segmented)
    assert np.all(np.asarray(view.get("length"))[index] > 0.)


def test_nodal_axes_start_at_their_site_s_node():
    """The roots grown on a site's bearer start at the site's node (data_structure.position("Phytomer", at="end"): its last
    element's end along its axis, the crown's top here), their bearer's end: the plant's elements connected
    (data_structure.check_connectivity); the seminal roots, on the seed, stay at the seed."""
    scene = anchored_scene()
    data_structure = scene.populations[0].data_structure
    mtg = data_structure.structure
    view = scene.populations[0].instance.growth.data_structure
    phytomer, bearer = crown_phytomer(mtg)
    site = data_structure.index_of([phytomer], location="Phytomer")
    node = data_structure.position("Phytomer", at="end")[site][0]
    np.testing.assert_allclose(node, [0.1, 0.05, -0.03 + CROWN_HEIGHT], atol=1e-15)
    request(scene, phytomer, 2)
    scene.run()
    index = view.index_of(nodal_roots(mtg, bearer))
    start = np.column_stack([np.asarray(view.get(name))[index] for name in ("x1", "y1", "z1")])
    np.testing.assert_allclose(start, np.tile(node, (2, 1)), atol=1e-15)
    bases = np.flatnonzero(view.parents() < 0)
    seminal = [k for k in bases.tolist() if k not in set(np.asarray(index).tolist())]
    np.testing.assert_allclose(np.asarray(view.get("z1"))[seminal], -0.03, atol=1e-15)     # on the seed
    assert data_structure.check_connectivity(tolerance=1e-15).empty


def test_nodal_axes_draws_depend_on_their_lineage_only():
    """The same request on the same site gives the same roots, whatever was asked for before (in one or two
    requests)."""
    def grown(requests):
        scene = anchored_scene()
        mtg = scene.populations[0].data_structure.structure
        phytomer, bearer = crown_phytomer(mtg)
        for count in requests:
            request(scene, phytomer, count)
            scene.run()
        view = scene.populations[0].instance.growth.data_structure
        index = view.index_of(nodal_roots(mtg, bearer))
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
