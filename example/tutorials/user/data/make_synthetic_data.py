"""
The tutorials' example data: SYNTHETIC, not measurements. They stand for what an experiment would give, so that the
user tutorial 05 can show how to give a model measured inputs, compare it with observations and fit a parameter.

- soil_temperature.csv: a soil temperature (°C) by day, warming from 12 to 18 °C, with day-to-day noise;
- observed_root_growth.csv: the root system's depth and total root length (m) every two days for 10 days, made by
  ArchiSimple with EL = 8e-4 s-1 (the default is 6.5e-4) at that soil temperature, with 5 % noise;
- observed_depth_profile.csv: the root length (m) per 5 cm soil layer at day 10, from the same run, with 10 % noise.

    python make_synthetic_data.py          (rewrites the three files in this folder)
"""
from pathlib import Path

import numpy as np
import pandas as pd

from openalea.archisimple.simulation import simulate

HERE = Path(__file__).parent
TRUE_EL = 8e-4
DAYS = 10


def main():
    noise = np.random.default_rng(0)
    days = np.arange(DAYS + 1)
    temperature = pd.DataFrame({"day": days, "soil_temperature": np.round(
        12. + 6. * days / DAYS + noise.normal(0., 0.7, days.size), 1)})
    temperature.to_csv(HERE / "soil_temperature.csv", index=False)

    result = simulate({"EL": TRUE_EL}, days=DAYS, soil_temperature=temperature.set_index("day")["soil_temperature"])
    observed = result.summary[result.summary["day"] % 2 == 0][["day", "depth", "root_length"]].copy()
    for column in ("depth", "root_length"):
        observed[column] = np.round(observed[column] * noise.normal(1., 0.05, len(observed)), 4)
    observed.iloc[1:].to_csv(HERE / "observed_root_growth.csv", index=False)

    profile = result.depth_profile(layer=0.05)
    profile["root_length"] = np.round(profile["root_length"] * noise.normal(1., 0.1, len(profile)), 4)
    profile[["top", "bottom"]] = profile[["top", "bottom"]].round(2)
    profile.to_csv(HERE / "observed_depth_profile.csv", index=False)


if __name__ == "__main__":
    main()
