"""
Exporting a growing root system as fspm-TF files: one frame per day, the format the other FSPM platforms (CPlantBox,
GroIMP, VirtualPlantLab) and ParaView read.

    python export_frames.py [--days D]          frames in ./outputs/frames: frame_<step>.glb and scene.fspm.json

The scene is ArchiSimple's (openalea.archisimple.run.scene, hourly steps). Its recorder, given a frame_period, writes
the whole scene every 24 steps: every root element at every scale with its variables (declared units, kinds, standard
names), and the elements' cylinders as a mesh. The sequence is then checked with fspm-TF's validator.

Open outputs/frames/scene.fspm.json in ParaView with fspm-TF's reader plugin (fspm-TF/paraview/fspm_tf_reader.py) to
play the days; import_frames.py reads the files back.
"""
import argparse
import os

from openalea.fspm_tf.validate import validate_sequence
from openalea.metafspm.scene.scene import SceneRecorder

from openalea.archisimple.run import scene

HERE = os.path.dirname(os.path.abspath(__file__))
OUTPUTS = os.path.join(HERE, "outputs")
STEPS_PER_DAY = 24


def export(days: int = 10, outputs: str = OUTPUTS) -> str:
    """Grow one plant for *days* days and write a frame per day; the sequence's index path."""
    built = scene({}, time_step=3600.)
    built.recorder = SceneRecorder(outputs, frame_period=STEPS_PER_DAY)   # the scene's outputs, with its frames
    for _ in range(days * STEPS_PER_DAY):
        built.run()
    return os.path.join(outputs, "frames", "scene.fspm.json")


def main():
    parser = argparse.ArgumentParser(description="ArchiSimple's root system as fspm-TF frames, one per day")
    parser.add_argument("--days", type=int, default=10)
    days = parser.parse_args().days
    index = export(days)
    report = validate_sequence(index)
    frames = sorted(name for name in os.listdir(os.path.dirname(index)) if name.endswith(".glb"))
    size = sum(os.path.getsize(os.path.join(os.path.dirname(index), name)) for name in frames)
    print(f"{len(frames)} frames ({size / 1e6:.1f} MB) and their index: {index}")
    print(f"fspm-TF validator: {len(report.errors)} error(s), {len(report.warnings)} warning(s)")


if __name__ == "__main__":
    main()
