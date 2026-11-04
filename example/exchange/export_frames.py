"""
Exporting a growing root system as encoding3d files: one frame per day, the format the other FSPM platforms (CPlantBox,
GroIMP, VirtualPlantLab) and ParaView read.

    python export_frames.py [--days D]          frames in ./outputs/frames: frame_<step>.glb and scene.fspm.json

The scene is ArchiSimple's (openalea.archisimple.run.scene, hourly steps). Its recorder (metafspm's SceneRecorder,
its summaries switched off), given a frame_period, writes
the whole scene every 24 steps: every root element at every scale with its variables (declared units, kinds, standard
names), and the elements' cylinders as a mesh. The sequence is then checked with encoding3d's validator.

A second, filtered export shows logging: only the Plant and SubOrgan scales and the variables needed to draw and
measure the roots, in ./outputs/log/frames (outputs only: such frames are not reimported).

Open outputs/frames/scene.fspm.json in ParaView with encoding3d's reader plugin (encoding3d/paraview/encoding3d_reader.py) to
play the days; import_frames.py reads the files back.
"""
import argparse
import os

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
    sequence's index path."""
    recorder = SceneRecorder(outputs, summaries=False, frame_period=STEPS_PER_DAY,    # the scene's frames only
                             frame_options=frame_options)
    built = scene({}, time_step=3600., recorder=recorder)
    built.simulate(days * STEPS_PER_DAY)
    return os.path.join(outputs, "frames", "scene.fspm.json")


def main():
    parser = argparse.ArgumentParser(description="ArchiSimple's root system as encoding3d frames, one per day")
    parser.add_argument("--days", type=int, default=10)
    days = parser.parse_args().days
    index = export(days)
    report = validate_sequence(index)
    frames = sorted(name for name in os.listdir(os.path.dirname(index)) if name.endswith(".glb"))
    print(f"{len(frames)} frames ({folder_size(os.path.dirname(index)):.1f} MB) and their index: {index}")
    print(f"encoding3d validator: {len(report.errors)} error(s), {len(report.warnings)} warning(s)")
    log = export(days, os.path.join(OUTPUTS, "log"), frame_options=LOG)
    report = validate_sequence(log)
    print(f"logged (scales {LOG['scales']}, {len(LOG['variables'])} variables): {folder_size(os.path.dirname(log)):.1f} MB, "
          f"{len(report.errors)} error(s)")


def folder_size(folder: str) -> float:
    """The size of the .glb files in *folder* (MB)."""
    return sum(os.path.getsize(os.path.join(folder, name)) for name in os.listdir(folder) if name.endswith(".glb")) / 1e6


if __name__ == "__main__":
    main()
