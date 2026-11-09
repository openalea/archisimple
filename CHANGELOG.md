# Changelog

## Unreleased

- metafspm fix-B (a packed run's frames folder removed once its archive is checked): `simulate(outputs=)` packs the
  frames into `frames.fspm.zip` when the run finishes (`SceneRecorder(pack_at_finish=True)`: the archive checked,
  then `frames/` removed); `example/exchange/export_frames.py` packs both of its exports and validates the archives,
  `import_frames.py` reads `outputs/frames.fspm.zip`; user tutorial 1 lists `frames.fspm.zip` (re-run).
- metafspm QG-3 (devplan_generic_kernels): metafspm's process pool and `Compute.workers` are removed; the README and
  `simulate`'s docstring describe `Compute(threads=)` alone (a reduction's kinds in its threads).
- metafspm GK-2 (devplan_generic_kernels): `RootArchitecture._distance_from_tip` is a reverse scan of the lengths
  along the axes cut at the apices and nodules (metafspm's `ds.chain_scan(..., cut=)`), not a level-by-level fold:
  the successor's distance plus the element's length, in the fold's order, so bit-identical; the axis' apex id from
  the same scan.
