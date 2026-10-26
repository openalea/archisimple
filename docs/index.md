# ArchiSimple

ArchiSimple (Pagès et al., 2014) is a simple model of how a root system grows: each root tip elongates in proportion
to its diameter, for a time set by that diameter; new roots branch at regular distances behind the tips, thinner than
the root that bears them; old roots may thicken, and roots eventually die. This package is ArchiSimple in Python,
ready to be combined with other plant and soil models (metafspm).

```{include} ../README.md
:start-after: "## Installation"
:end-before: "### User tutorials"
```

## User guide

For newcomers to the model, to plant models or to Python modelling: run the model, change its parameters, explore
them, use experimental data. Each tutorial is a notebook in `example/tutorials/user/`, shown here with its results.

```{toctree}
:maxdepth: 1

notebooks/user/01_first_run
notebooks/user/02_change_a_parameter
notebooks/user/03_combine_parameters
notebooks/user/04_sensitivity_analysis
notebooks/user/05_experimental_data
parameters
```

## Developer guide

For those who read, check, change or couple the model: how it is written as a metafspm component, how it was ported
and validated, its equations and its performance. Best read after the first user tutorial.

```{toctree}
:maxdepth: 1

notebooks/developer/00_overview
notebooks/developer/01_archisimple_in_metafspm
notebooks/developer/02_extend_the_component
components
equations
legacy
performance
```

Examples: `example/species.py` (the calibrated species, by root order and by radius) and
`example/profile_population.py` (a population in one MPG against its plants grown one by one).
