# The parameters in plain words

ArchiSimple's main parameters (Pagès et al., 2014), with their default values (a wheat) in familiar units. The model
itself uses metres, grams and seconds: `openalea.archisimple.simulation.parameters()` lists every parameter with its
value in the model's unit and its description, and {doc}`components` gives the complete reference.

| parameter | what it controls | default |
|---|---|---|
| `D_ini` | diameter of the first root's tip | 0.8 mm |
| `Dmin` | smallest tip diameter: a lateral thinner than this does not grow | 0.12 mm |
| `EL` | elongation: speed of a tip per unit of its diameter | 56 mm per day per mm of diameter |
| `GDs` | growth duration: a root grows for GDs × (tip diameter)² | – |
| `IPD` | distance between two successive laterals | 4.7 mm |
| `RMD` | a lateral's diameter relative to its mother root's (on average) | 0.57 |
| `CVDD` | variability of that ratio | 0.2 (20 %) |
| `SGC` | thickening of old roots (0: none, as in wheat and maize) | 0 |
| `LDs` | life duration of the roots | – |
| `new_root_tissue_density` | dry mass per volume of new roots | 0.14 g cm⁻³ |
| `n_seminal_roots` | number of roots from the seed | 5 |
| `n_adventitious_roots` | maximal number of nodal roots, from the stem's base | 10 |
| `ER` | emission rate of the nodal roots | 0.2 per day |

Every process also depends on the soil temperature (15 °C by default): the rates above are those at 20 °C, and are
multiplied by 0.75 at 15 °C.

To change a parameter: `simulate({"EL": 8e-4}, days=10)` (the value in the model's unit, here m of root per second
per m of tip diameter: 56 mm per day per mm is 56 / 86 400 = 6.5 × 10⁻⁴). The calibrated species are in
`openalea.archisimple.parameter_sets` (`PEA`, `MAIZE`, `PEACH`, `WHEAT`).
