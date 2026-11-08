# Changelog

## Unreleased

- metafspm GK-2 (devplan_generic_kernels): `RootArchitecture._distance_from_tip` is a reverse scan of the lengths
  along the axes cut at the apices and nodules (metafspm's `ds.chain_scan(..., cut=)`), not a level-by-level fold:
  the successor's distance plus the element's length, in the fold's order, so bit-identical; the axis' apex id from
  the same scan.
