"""My own quick pictures of the person, to judge him (the page's pictures are made by v2/shoot.py).
  blender -b -P person/shot.py -- out.png pose view width samples [key=value ...]     several views may be joined by commas (out_view.png): full front side legs knee boot head hand shorts back chest handR
  keys: leg=0 without the leg, drape=0 for a quick draft (clothes without the folds of the pose), light=1.2, sky=.28"""
import sys, os, json, math, numpy as np, bpy
from mathutils import Vector, Matrix
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, R + "/person"); import person
a = sys.argv[sys.argv.index("--") + 1:]; opt = dict(q.split("=") for q in a if "=" in q); a = [q for q in a if "=" not in q]; out, pose, view = a[:3]; W = int(a[3]) if len(a) > 3 else 700; SPP = int(a[4]) if len(a) > 4 else 48
bpy.ops.wm.read_factory_settings(use_empty=True); S = bpy.context.scene
P = person.add(quality=opt.get("quality", "high"))
STILL = pose.startswith("still@")                                  # still@0.02: the same moment as walk@0.02, but the cloth has come to rest in it (minutes, not a film)
MOVES = pose.rsplit("@", 1)[0] if "@" in pose and not STILL else ""           # walk@0.55: that moment of the second of two computed strides, cloth and all; stumble@0.55 likewise of the trip; some/motion.json@0.3
if MOVES:
    import motion; f = float(pose.rsplit("@", 1)[1]); steps, fps, film = motion.named(P, MOVES); F = P.film(steps, fps, name=film); M = P.at(F, int(round(((1 + f) / 2 if film == "walk" else f) * (len(steps) - 1))))
elif STILL: import motion; w = motion.walk(P, strides=2.); M = P.pose({k: v for k, v in w[int(round((1 + float(pose[6:])) / 2 * (len(w) - 1)))].items() if k not in ("travel", "stand")})
else:
    ang = person.WALK[pose] if pose in person.WALK else json.loads(pose); M = P.pose(ang)
if opt.get("drape") != "0" and not MOVES: P.drape()              # drape=0: clothes only carried by the bones, a quick draft
def leg():
    OUT = os.environ.get("LEG_OUT") or os.path.expanduser("~/v2/out"); MM = {}
    col = dict(carbon=((.012, .012, .013), .25, 0), al_black=((.02, .02, .022), .35, .3), al_milled=((.46, .46, .48), .3, 1), ti=((.29, .28, .26), .3, 1), steel=((.33, .33, .33), .25, 1), rubber=((.02, .02, .02), .7, 0), fabric=((.03, .03, .03), .9, 0))
    def mat(n):
        if n not in MM:
            c, r, m = next((v for k, v in col.items() if n.startswith(k)), ((.03, .03, .033), .4, 0)); q = bpy.data.materials.new("leg_" + n); q.use_nodes = True; b = q.node_tree.nodes["Principled BSDF"]; b.inputs["Base Color"].default_value = (*c, 1); b.inputs["Roughness"].default_value = r; b.inputs["Metallic"].default_value = m
            if n == "carbon": b.inputs["Coat Weight"].default_value = 1; b.inputs["Coat Roughness"].default_value = .05
            MM[n] = q
        return MM[n]
    for mod in ("socket", "knee", "frame", "covers", "ankle", "foot"):
        try: Z = np.load(f"{OUT}/{mod}.npz"); J = json.load(open(f"{R}/v2/out/{mod}.json"))
        except Exception as e: print("leg:", mod, e); continue
        for p in J["parts"]:
            if p["id"] + ":v" not in Z.files: continue
            me = person.mesh("leg_" + p["id"], Z[p["id"] + ":v"] / 1000, Z[p["id"] + ":f"], mats=[mat(p["mat"])])
            for t in p["T"]:
                m = np.eye(4); m[:3] = np.array(t).reshape(3, 4); m[:3, 3] /= 1000; o = bpy.data.objects.new(me.name, me); PARTS.append((o, p["group"], m)); S.collection.objects.link(o)
def set_leg(M):
    for o, g, m in PARTS: o.matrix_world = Matrix((M["thigh" if g == "thigh" else "foot" if g == "foot" else "shank"] @ m).tolist())
PARTS = []
if opt.get("leg") != "0": leg(); set_leg(M)
# ---- a plain grey room, only to judge him by: soft light from his left front, a thin strip behind. The place he is shown in belongs to v2/shoot.py
w = bpy.data.worlds.new("w"); S.world = w; w.use_nodes = True; w.node_tree.nodes["Background"].inputs[0].default_value = (.62, .68, .75, 1); w.node_tree.nodes["Background"].inputs[1].default_value = float(opt.get("sky", .28))
def lamp(at, to, size, power, col): at, to = person.out(at), person.out(to); l = bpy.data.lights.new("lamp", "AREA"); l.shape = "RECTANGLE"; l.size, l.size_y = size; l.energy = power * float(opt.get("light", 1)); l.color = col; o = bpy.data.objects.new("lamp", l); o.location = at; o.rotation_euler = (Vector(to) - Vector(at)).to_track_quat("-Z", "Y").to_euler(); S.collection.objects.link(o)
lamp((3.2, -2.4, 2.7), (0, .05, 1.), (1.6, 1.6), 210, (1, .95, .88)); lamp((3.0, 3.2, 2.0), (0, .05, 1.), (1.2, 2.0), 45, (.90, .95, 1)); lamp((-2.6, 1.6, 2.4), (0, .05, 1.1), (.3, 2.0), 70, (.92, .96, 1))
def flat(name, v, col, sc): g = person.mesh(name, np.array(v, float), np.array([[0, 1, 2, 3]])); gm = bpy.data.materials.new(name); gm.use_nodes = True; t = gm.node_tree; b = t.nodes["Principled BSDF"]; n = t.nodes.new("ShaderNodeTexNoise"); n.inputs["Scale"].default_value = sc; n.inputs["Detail"].default_value = 12; r = t.nodes.new("ShaderNodeValToRGB"); r.color_ramp.elements[0].color = (*[k * .7 for k in col], 1); r.color_ramp.elements[1].color = (*[k * 1.25 for k in col], 1); tc = t.nodes.new("ShaderNodeTexCoord"); t.links.new(tc.outputs["Object"], n.inputs["Vector"]); t.links.new(n.outputs[0], r.inputs[0]); t.links.new(r.outputs[0], b.inputs["Base Color"]); b.inputs["Roughness"].default_value = .75; g.materials.append(gm); S.collection.objects.link(bpy.data.objects.new(name, g))
flat("ground", [[-12, -12, -person.rig.LIFT], [12, -12, -person.rig.LIFT], [12, 12, -person.rig.LIFT], [-12, 12, -person.rig.LIFT]], (.20, .195, .185), 2.2)
def farm():                                                    # the cards of the rented machine where there are any, processors here
    try: import farm_gpu; farm_gpu.on()
    except ImportError: S.cycles.device = "CPU"
# ---- cameras: from, to, lens, across/high
hr = (P.M["hand.R"] @ np.r_[P.H["hand.R"], 1])[:3]; hd = (P.M["head"] @ np.array([.08, .09, 1.72, 1]))[:3] if hasattr(P, "M") else np.array([.05, .09, 1.72]); kn = (P.M["shin.L"] @ np.array([0, .181, .5, 1]))[:3]; ft = (P.M["foot.L"] @ np.array([.05, .181, .08, 1]))[:3]; ha = (P.M["hand.L"] @ np.r_[P.H["hand.L"], 1])[:3]
V = dict(full=((3.9, -2.6, 1.15), (0, .09, .93), 60, 1.5), front=((4.8, .1, 1.1), (0, .09, .93), 60, 1.5), side=((.2, -4.8, 1.0), (.0, .09, .93), 60, 1.5), left=((.6, 4.8, 1.0), (.0, .09, .93), 60, 1.5), back=((-4.0, 2.2, 1.2), (0, .09, .93), 60, 1.5), legs=((2.6, -1.7, .62), (0, .06, .53), 60, 1.25), knee=(tuple(kn + [1.0, .75, .08]), tuple(kn), 70, 1.), boot=(tuple(ft + [.9, .75, .30]), tuple(ft), 70, .8), head=(tuple(hd + [1.25, -.55, .02]), tuple(hd), 85, 1.), hand=(tuple(ha + [.7, .8, .1]), tuple(ha), 80, 1.), shorts=((1.6, -1.1, .95), (0, .09, .86), 60, 1.), chest=((1.9, -1.2, 1.35), (0, .09, 1.28), 70, 1.), slit=((1.6, -1.3, 1.15), (0, -.02, 1.08), 150, 1.), handR=(tuple(hr + [.6, -.8, .1]), tuple(hr), 80, 1.))
for view in a[2].split(","):
    c = bpy.data.cameras.new("c"); v = V[view]; c.lens = v[2]; o = bpy.data.objects.new("c", c); v = [tuple(person.out(q)) if i < 2 else q for i, q in enumerate(v)]; o.location = v[0]; d = Vector(v[1]) - Vector(v[0]); o.rotation_euler = d.to_track_quat("-Z", "Y").to_euler(); S.collection.objects.link(o); S.camera = o; P.look.sharp(36 / v[2] * d.length / W / max(1, v[3])); c.dof.use_dof = True; c.dof.focus_distance = d.length; c.dof.aperture_fstop = 2.8 if view in ("full", "front", "side", "legs", "back", "left", "shorts") else 8
    S.render.engine = "CYCLES"; farm(); S.cycles.samples = SPP; S.cycles.use_adaptive_sampling = True; S.cycles.adaptive_threshold = .03; S.cycles.use_denoising = True; S.cycles.max_bounces = 6; S.cycles.transparent_max_bounces = 24; S.render.resolution_x = W; S.render.resolution_y = int(W * v[3]); S.view_settings.view_transform = "AgX"; S.view_settings.look = "AgX - Medium High Contrast"; S.render.filepath = out if "," not in a[2] else out.replace(".png", "_%s.png" % view); S.render.threads_mode = "FIXED"; S.render.threads = int(opt.get("threads", 5)); S.render.use_persistent_data = True
    if "frames" in opt:                                         # frames=68:136 with walk: a film of that part of the walk, one picture for each sixtieth of a second
        for i in range(*[int(q) for q in opt["frames"].split(":")]): set_leg(P.at(F, i)); S.render.filepath = "%s_%s_%04d.jpg" % (out.replace(".png", ""), view, i); S.render.image_settings.file_format = "JPEG"; S.render.image_settings.quality = 93; bpy.ops.render.render(write_still=True)
    else: bpy.ops.render.render(write_still=True)
