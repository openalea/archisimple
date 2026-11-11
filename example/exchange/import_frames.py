"""
Importing encoding3d files: the frames export_frames.py wrote (run first when missing), read two ways.

    python import_frames.py [--show]          figure in ./outputs/root_length_by_order.png

1. As any platform reads them, with openalea.encoding3d alone: the tables of each frame, the root elements' lengths and
   ends with their declared units, give the root length per root order and the rooting depth, day by day.
2. Back into metafspm, with openalea.metafspm.io.encoding3d.import_frame: the last frame rebuilds ArchiSimple's
   DataStructure (its MPG, its variables, bit for bit), from which a simulation could continue.
"""
import argparse
import os

import matplotlib
import numpy as np
import pandas as pd

from openalea import encoding3d
from openalea.metafspm.io.encoding3d import import_frame

from export_frames import OUTPUTS, export

INDEX = os.path.join(OUTPUTS, "frames.fspm.zip")              # the frames packed (encoding3d reads them there)


def lengths_by_day(index: str = INDEX) -> pd.DataFrame:
    """The root length (m) per root order and the rooting depth (m), one row per frame, read with openalea.encoding3d."""
    rows = []
    for frame in encoding3d.read_sequence(index):
        elements = frame.data_structures[0].entity_set("SubOrgan")       # the root elements, one row each
        length, order = elements.columns["length"], elements.columns["root_order"]
        unit = elements.variables["length"].unit                       # as declared by the writer
        assert unit == "m", unit
        depth = max(0., -min(elements.columns["z1"].min(), elements.columns["z2"].min()))
        row = {"day": frame.time / 86400., "depth": depth, "elements": elements.count}
        for value in np.unique(order):
            row[f"order {int(value)}"] = float(length[order == value].sum())
        rows.append(row)
    return pd.DataFrame(rows).fillna(0.)


def main():
    parser = argparse.ArgumentParser(description="ArchiSimple's encoding3d frames read back")
    parser.add_argument("--show", action="store_true")
    show = parser.parse_args().show
    if not os.path.exists(INDEX):
        export()
    table = lengths_by_day()
    print("Read with openalea.encoding3d (root length per order, m; depth, m):")
    print(table.round(4).to_string(index=False))

    last = encoding3d.read_index(INDEX)["frames"][-1]["path"]
    data_structures = import_frame(last)                               # {id: DataStructure}, as metafspm wrote them
    identifier, data_structure = next(iter(data_structures.items()))
    total = float(np.sum(data_structure.get("length")))
    print(f"\nRebuilt by metafspm from {os.path.basename(last)}: '{identifier}', a {type(data_structure).__name__} of "
          f"{data_structure.n_nodes()} nodes; root length {total:.4f} m")
    orders = [column for column in table if column.startswith("order") and table[column].max() > 0]   # emerged ones
    assert np.isclose(total, table[orders].iloc[-1].sum(), rtol=0, atol=1e-12)

    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figure, (left, right) = plt.subplots(1, 2, figsize=(10, 4))
    table.plot(x="day", y=orders, ax=left, marker="o")
    left.set_ylabel("root length (m)")
    left.set_title("Root length per order")
    table.plot(x="day", y="depth", ax=right, marker="o", legend=False)
    right.set_ylabel("depth (m)")
    right.set_title("Rooting depth")
    figure.suptitle("ArchiSimple, read back from its encoding3d frames")
    figure.tight_layout()
    path = os.path.join(OUTPUTS, "root_length_by_order.png")
    figure.savefig(path, dpi=120)
    print(f"figure: {path}")
    if show:
        plt.show()


if __name__ == "__main__":
    main()
