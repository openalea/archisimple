"""
Exporting a growing root system as encoding3d files: one frame per day, the format the other FSPM platforms (CPlantBox,
GroIMP, VirtualPlantLab) and ParaView read.

    python export_frames.py [--days D]          frames in ./outputs/frames.fspm.zip: frame_<step>.glb, scene.fspm.json

The scene is ArchiSimple's (openalea.archisimple.run.scene, hourly steps). Its recorder (metafspm's SceneRecorder,
its summaries switched off), given a frame_period, writes
the whole scene every day: every root element at every scale with its variables (declared units, kinds, standard
names), and the elements' cylinders as a mesh. At the end the frames folder is packed into frames.fspm.zip (the
archive checked, then the folder removed), and the sequence is checked with encoding3d's validator.

A second, filtered export shows logging: only the Plant and SubOrgan scales and the variables needed to draw and
measure the roots, in ./outputs/log/frames.fspm.zip (outputs only: such frames are not reimported).

Open outputs/frames.fspm.zip in ParaView with encoding3d's reader plugin (encoding3d/paraview/plugin_encoding3d.py) to
play the days; import_frames.py reads the files back.
"""
import argparse
import os

from openalea.encoding3d import read_index
from openalea.encoding3d.validate import validate_sequence
from openalea.metafspm.scene.recorder import SceneRecorder

from openalea.archisimple.run import scene

HERE = os.path.dirname(os.path.abspath(__file__))
OUTPUTS = os.path.join(HERE, "outputs")
STEPS_PER_DAY = 24
# a log of the root system: two scales, the variables to draw and measure it
LOG = dict(scales=["Plant", "SubOrgan"], variables=["length", "radius", "root_order", "x1", "y1", "z1", "x2", "y2", "z2"])


def export(days: int = 10, outputs: str = OUTPUTS, frame_options: dict = None) -> str:
    """Grow one plant for *days* days and write a frame per day (filtered by *frame_options*, e.g. LOG); the
    sequence's archive (the frames packed at the end)."""
    recorder = SceneRecorder(outputs, summaries=False, frame_period="1 d",    # the scene's frames only
                             frame_options=frame_options, pack_at_finish=True)
    built = scene({}, time_step=3600., recorder=recorder)
    built.simulate(days * STEPS_PER_DAY)
    return os.path.join(outputs, "frames.fspm.zip")


def main():
    parser = argparse.ArgumentParser(description="ArchiSimple's root system as encoding3d frames, one per day")
    parser.add_argument("--days", type=int, default=10)
    days = parser.parse_args().days
    index = export(days)
    report = validate_sequence(index)
    frames = read_index(index)["frames"]
    print(f"{len(frames)} frames, their parts and their index packed ({archive_size(index):.1f} MB): {index}")
    print(f"encoding3d validator: {len(report.errors)} error(s), {len(report.warnings)} warning(s)")
    log = export(days, os.path.join(OUTPUTS, "log"), frame_options=LOG)
    report = validate_sequence(log)
    print(f"logged (scales {LOG['scales']}, {len(LOG['variables'])} variables): {archive_size(log):.1f} MB, "
          f"{len(report.errors)} error(s)")


def archive_size(path: str) -> float:
    """The size of the archive *path* (MB)."""
    return os.path.getsize(path) / 1e6


if __name__ == "__main__":
    main()
