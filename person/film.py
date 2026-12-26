"""Cloth for whole movements, without drawing: for a machine with many processors.   blender -b -P person/film.py -- walk stumble some/motion.json
walk: two strides of level walking (the second is the one to show); stumble: the trip; a file: any motion in the form motion.load describes. Written to $PERSON_OUT/film/<name>/0000.npz ..., with source.txt: whose motion it is, for the caption."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import bpy; bpy.ops.wm.read_factory_settings(use_empty=True); import person, motion
P = person.add()
for n in sys.argv[sys.argv.index("--") + 1:]:
    w, fps, name = motion.named(P, n); d = P.film(w, fps, name=name); open(d + "/source.txt", "w").write(motion.SOURCE.get(name) or motion.load(P, n)[2]); print(name, len(w), "pictures", d, flush=True)
