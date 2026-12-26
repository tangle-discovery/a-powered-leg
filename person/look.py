"""What he is made of: skin, eyes, cloth, leather, hair. Blender Cycles materials. Textures: person/src, licences in LICENCES.md."""
import os, bpy
SRC = os.path.dirname(os.path.abspath(__file__)) + "/src/"
class Mt:
    """a small hand for building node trees"""
    def __init__(s, name, **k):
        s.m = bpy.data.materials.new("person_" + name); s.m.use_nodes = True; s.t = s.m.node_tree; s.b = s.t.nodes["Principled BSDF"]; s.set(**k); s._uv = None
    def set(s, **k):
        for q, v in k.items():
            i = s.b.inputs[q.replace("_", " ")]
            if isinstance(v, bpy.types.NodeSocket): s.t.links.new(v, i)
            else: i.default_value = (*v, 1) if isinstance(v, tuple) and len(v) == 3 and i.type == "RGBA" else v
    def n(s, t, *inp, **k):
        n = s.t.nodes.new("ShaderNode" + t)
        for q, v in k.items():
            if hasattr(n, q): setattr(n, q, v)
            else: s.into(n.inputs[q.replace("_", " ")], v)
        for i, v in enumerate(inp):
            if v is not None: s.into(n.inputs[i], v)
        return n
    def into(s, i, v):
        if isinstance(v, bpy.types.NodeSocket): s.t.links.new(v, i)
        else: i.default_value = (*v, 1) if isinstance(v, tuple) and len(v) == 3 and i.type == "RGBA" else v
    def x(s, op, *a, clamp=False): n = s.n("Math", *a, operation=op); n.use_clamp = clamp; return n.outputs[0]
    def uv(s): s._uv = s._uv or s.n("UVMap", uv_map="uv").outputs[0]; return s._uv
    def rest(s): return s.n("Attribute", attribute_name="rest").outputs["Vector"]                          # where the point was before he moved: patterns stay on him
    def scale(s, v, k): n = s.n("VectorMath", v, operation="MULTIPLY"); n.inputs[1].default_value = k if isinstance(k, (tuple, list)) else (k, k, k); return n.outputs[0]
    def tex(s, f, color=True, vec=None, **k):
        im = bpy.data.images.load(SRC + f, check_existing=True); im.colorspace_settings.name = "sRGB" if color else "Non-Color"; return s.n("TexImage", vec or s.uv(), image=im, **k)
    def noise(s, scale, detail=3., rough=.55, vec=None, **k): return s.n("TexNoise", Vector=vec or s.rest(), Scale=scale, Detail=detail, Roughness=rough, **k).outputs[0]
    def ramp(s, f, a, b, c=0., d=1., smooth=True): n = s.n("MapRange", f, a, b, c, d); n.interpolation_type = "SMOOTHSTEP" if smooth else "LINEAR"; return n.outputs[0]
    def mix(s, f, a, b, mode="MIX"):
        n = s.n("Mix", data_type="RGBA", blend_type=mode); s.into(n.inputs[0], f); s.into(n.inputs[6], a); s.into(n.inputs[7], b); return n.outputs[2]
    def bump(s, h, dist, strength=1., on=None): n = s.n("Bump", strength, dist, Height=h); (on is not None) and s.into(n.inputs["Normal"], on); return n.outputs[0]
def load(f, color): im = bpy.data.images.load(f, check_existing=True); im.colorspace_settings.name = "sRGB" if color else "Non-Color"; return im
def picture(name, *layers):
    """up to three layers of numbers as one picture that a material can read"""
    import numpy as np; a = np.stack([*layers, *[np.zeros_like(layers[0])] * (3 - len(layers)), np.ones_like(layers[0])], 2).astype("f4"); im = bpy.data.images.new("person_" + name, a.shape[1], a.shape[0], float_buffer=True, is_data=True); im.pixels.foreach_set(a.ravel()); im.pack(); return im
def skin(knee=None, relief=None, H=None):
    """a man who works outside: blotches, freckles, pores, fine creases; redder at knees, nose and ears (attribute "red"), hair shadow on the jaw ("stubble"). What lies under the skin of hands and leg, and the folds of the fingers, come from relief.py"""
    m = Mt("skin"); c = m.tex("skin.jpg").outputs[0]; p = m.rest(); at = lambda n: m.n("Attribute", attribute_name=n).outputs["Fac"]; big = m.noise(9., 4., .6); mid = m.noise(48., 5., .65); fine = m.noise(300., 3., .65)
    c = m.n("HueSaturation", .509, .74, .80, 1., c).outputs[0]                                              # the picture is too orange as it comes
    c = m.mix(m.x("MULTIPLY", at("tan"), .34), c, (.36, .185, .105)); c = m.mix(m.ramp(big, .42, .70, 0., .36), c, (.42, .235, .150)); c = m.mix(m.ramp(m.noise(110., 6., .72), .46, .72, 0., .30), c, (.43, .180, .120)); c = m.mix(m.ramp(mid, .28, .48, .32, 0.), c, (.56, .40, .28)); c = m.mix(m.ramp(fine, .3, .7, 0., .30), c, (.40, .23, .15))
    c = m.mix(m.x("MULTIPLY", at("red"), m.x("ADD", .14, m.x("MULTIPLY", m.ramp(m.noise(95., 6., .72), .34, .66), .36))), c, (.45, .165, .115))
    under = 0.
    if H is not None:
        import numpy as np, relief as rl; A, B = rl.hand(H, ".L"), rl.hand(H, ".R"); L = rl.leg(1000 * H["shin.L"][2]); two = lambda k: np.concatenate([A[k], B[k]], 1); mul = lambda *a: a[0] if len(a) == 1 else m.x("MULTIPLY", a[0], mul(*a[1:])); add = lambda *a: a[0] if len(a) == 1 else m.x("ADD", a[0], add(*a[1:])); of = lambda im, v: m.n("SeparateColor", m.n("TexImage", v, image=im, interpolation="Cubic", extension="EXTEND").outputs[0]).outputs
        uv = m.n("CombineXYZ", at("hu"), at("hv"), 0.).outputs[0]; bk, hm = at("hd"), at("hm"); pm = m.x("SUBTRACT", 1., bk); g1, g2, g3 = of(picture("hand1", two("h"), two("p"), two("tint")), uv), of(picture("hand2", two("red"), two("pr"), two("fold")), uv), of(picture("hand3", two("pl"), two("ptint")), uv)
        ax, an = H["foot.L"], H["shin.L"]; q = m.n("SeparateXYZ", p).outputs; cx = m.n("MapRange", q[2], ax[2], an[2], ax[0], an[0]).outputs[0]; ang = m.x("ARCTAN2", m.x("SUBTRACT", an[1], q[1]), m.x("SUBTRACT", q[0], cx)); lv = m.n("CombineXYZ", m.x("ADD", m.x("DIVIDE", ang, 6.2831853), .5), m.x("DIVIDE", m.x("SUBTRACT", q[2], rl.LZ[0] / 1000), (rl.LZ[1] - rl.LZ[0]) / 1000), 0.).outputs[0]; lm = at("lm"); l1, l2 = of(picture("leg1", L["h"], L["tint"], L["tone"]), lv), of(picture("leg2", L["spot"], L["scar"], np.maximum(L["press"], L["tint2"])), lv)
        c = m.mix(mul(l1[2], lm, .42), c, (.47, .215, .140)); c = m.mix(mul(m.x("SUBTRACT", 1., l1[2]), lm, .22), c, (.60, .43, .31)); c = m.mix(mul(m.ramp(m.noise(330., 2., .5), .60, .72), lm, .34), c, (.33, .165, .105))      # redder and paler places; the small dots the hairs grow from
        c = m.mix(mul(l1[1], lm, m.ramp(m.noise(19., 2.), .34, .62, .05, .30)), c, (.27, .275, .255)); c = m.mix(mul(l2[2], lm, .32), c, (.46, .165, .12)); c = m.mix(mul(l2[1], lm, .45), c, (.66, .47, .38)); c = m.mix(mul(l2[0], lm, .62), c, (.24, .060, .040))
        c = m.mix(mul(g2[0], bk, hm, .52), c, (.47, .165, .115)); c = m.mix(mul(g1[2], bk, hm, .27), c, (.25, .265, .255)); c = m.mix(mul(g2[2], bk, hm, .46), c, (.25, .090, .060)); c = m.mix(mul(pm, hm, .30), c, (.62, .40, .30)); c = m.mix(mul(g2[1], pm, hm, .55), c, (.52, .190, .140)); c = m.mix(mul(g3[1], pm, hm, .20), c, (.27, .30, .31)); c = m.mix(mul(g3[0], pm, hm, m.ramp(m.noise(150., 3.), .30, .68, .06, .42)), c, (.40, .150, .105))
        under = m.x("MULTIPLY", .001, add(mul(l1[0], lm), mul(g1[0], bk, hm), mul(g1[1], pm, hm)))
    fr = m.n("TexVoronoi", Vector=p, Scale=170.); f = m.x("MULTIPLY", m.ramp(fr.outputs["Distance"], .08, .24, 1., 0.), m.ramp(m.n("SeparateColor", fr.outputs["Color"]).outputs[0], .55, .8)); f = m.x("MULTIPLY", f, m.ramp(m.noise(16., 2.), .45, .62)); c = m.mix(m.x("MULTIPLY", f, .42), c, (.20, .085, .045)); mo = m.n("TexVoronoi", Vector=p, Scale=26.); c = m.mix(m.x("MULTIPLY", m.x("MULTIPLY", m.ramp(mo.outputs["Distance"], .012, .034, 1., 0.), m.x("GREATER_THAN", m.n("SeparateColor", mo.outputs["Color"]).outputs[1], .72)), .62), c, (.11, .045, .028)); c = m.mix(m.x("MULTIPLY", at("stubble"), .30), c, (.13, .10, .09))
    # dry dust where he kneels and leans
    du = m.x("MULTIPLY", at("dusty"), m.x("MULTIPLY", m.ramp(m.noise(26., 5., .7), .42, .68), m.ramp(m.noise(420., 3., .7), .30, .62))); c = m.mix(m.x("MULTIPLY", du, .42), c, (.50, .41, .31))
    pore = m.n("TexVoronoi", Vector=p, Scale=1300., feature="SMOOTH_F1").outputs["Distance"]; cr = m.n("TexVoronoi", Vector=m.scale(p, (1., 1., 1.8)), Scale=560., feature="DISTANCE_TO_EDGE").outputs["Distance"]; h = m.x("ADD", m.x("MULTIPLY", pore, .35), m.x("MULTIPLY", m.ramp(cr, 0., .12), .65)); fold = m.n("TexNoise", Vector=m.scale(p, (40., 40., 330.)), Scale=1., Detail=3., Roughness=.6).outputs[0]
    n = m.bump(m.noise(130., 4., .6), .0012, .42); n = m.bump(m.x("MULTIPLY", fold, at("crease")), .0016, .85, n); n = m.bump(h, .00030, .75, n)
    if relief is not None:                                       # the knee's relief (person.kneecap): 0.5 is nothing, 1 is 2 cm outwards
        import numpy as np; k = relief[0].shape[0]; im = bpy.data.images.new("person_knee", k, k, float_buffer=True, is_data=True); im.pixels.foreach_set(np.stack([.5 + relief[0] / .04, .5 + relief[1] / .04, np.zeros((k, k)), np.ones((k, k))], 2).astype("f4").ravel())
        r = m.n("SeparateXYZ", p).outputs; to = m.n("CombineXYZ", m.x("DIVIDE", m.x("SUBTRACT", r[1], knee[1] - .003 - .10), .20), m.x("DIVIDE", m.x("SUBTRACT", r[2], knee[2] - .14), .28), 0.).outputs[0]; t = m.n("SeparateColor", m.n("TexImage", to, image=im, interpolation="Cubic", extension="EXTEND").outputs[0]).outputs
        front, back = m.ramp(r[0], knee[0] + .010, knee[0] + .034), m.ramp(r[0], knee[0] - .012, knee[0] - .034); own = m.x("MULTIPLY", m.x("GREATER_THAN", r[1], knee[1] - .092), m.x("LESS_THAN", m.x("ABSOLUTE", m.x("SUBTRACT", r[2], knee[2])), .139))
        up = m.x("MULTIPLY", own, m.x("ADD", m.x("MULTIPLY", m.x("SUBTRACT", t[0], .5), front), m.x("MULTIPLY", m.x("SUBTRACT", t[1], .5), back))); q = m.n("Displacement", m.x("ADD", m.x("MULTIPLY", up, .04), under), 0., 1.); m.t.links.new(q.outputs[0], m.t.nodes["Material Output"].inputs["Displacement"]); m.m.displacement_method = "BOTH"
    ro = m.x("ADD", m.ramp(m.noise(75., 4., .65), .32, .68, .29, .54), m.x("ADD", m.x("MULTIPLY", h, .10), m.x("MULTIPLY", du, .2))); m.set(Base_Color=c, Roughness=ro, Specular_IOR_Level=.42, Coat_Weight=.15, Coat_Roughness=.28, Normal=n, Subsurface_Weight=.85, Subsurface_Scale=.0022, IOR=1.4); m.b.inputs["Subsurface Radius"].default_value = (1., .36, .18); m.b.subsurface_method = "RANDOM_WALK"; return m.m
def nail(edge=False):
    """a worker's finger nail: pink through the plate, fine ridges along it, a dull shine; the free edge paler and a little dirty"""
    m = Mt("nail_edge" if edge else "nail"); g = m.noise(420., 3., .6); c = m.mix(m.ramp(g, .3, .7, 0., .5), (.50, .40, .31) if edge else (.47, .245, .185), (.33, .26, .20) if edge else (.42, .20, .15)); m.set(Base_Color=c, Roughness=.42 if edge else .30, Specular_IOR_Level=.5, Normal=m.bump(m.noise(900., 2.), .00006, .6), Subsurface_Weight=.5, Subsurface_Scale=.0012); return m.m
def eyes():
    m = Mt("eyes", Roughness=.12); m.set(Base_Color=m.tex("eye.jpg").outputs[0], Coat_Weight=1., Coat_Roughness=.02, Subsurface_Weight=.2, Subsurface_Scale=.002); return m.m
def lashes(): m = Mt("lashes", Roughness=.5); m.set(Base_Color=(.012, .008, .006), Alpha=m.tex("lash.png").outputs[1]); return m.m
def weave(m, uv, warp, weft, twill=False):
    """threads crossing over and under: uv in metres; gives height 0..1 and which thread is on top"""
    q = m.n("SeparateXYZ", uv).outputs; wob = m.noise(140., 2., .5, uv); u = m.x("ADD", m.x("DIVIDE", q[0], warp), m.x("MULTIPLY", wob, .5)); v = m.x("ADD", m.x("DIVIDE", q[1], weft), m.x("MULTIPLY", wob, -.5)); s = lambda t: m.x("ABSOLUTE", m.x("SINE", m.x("MULTIPLY", t, 3.14159265))); k, lim = (3., 1.9) if twill else (2., .5)
    over = m.x("LESS_THAN", m.x("FLOORED_MODULO", m.x("ADD", m.x("FLOOR", u), m.x("FLOOR", v)), k), lim); return m.x("ADD", m.x("MULTIPLY", s(u), over), m.x("MULTIPLY", m.x("MULTIPLY", s(v), .8), m.x("SUBTRACT", 1., over))), over
def pixel(m):
    """how much of him one point of the picture covers, metres; set by sharp(). Threads finer than that are left out, or they turn into false grain"""
    n = m.n("Value"); n.name = "pixel"; n.outputs[0].default_value = .0004; return n.outputs[0]
def sharp(metres):
    for q in bpy.data.materials:
        if q.use_nodes and "pixel" in q.node_tree.nodes: q.node_tree.nodes["pixel"].outputs[0].default_value = metres
def canvas(h="shorts_h.png", c="shorts_c.png", metres=(.90, .90), col=(.300, .240, .165), name="canvas"):
    """cotton duck, washed often: rubbed pale on every edge, darker where hands and knees go"""
    import person; m = Mt(name); im = lambda f: m.n("TexImage", m.uv(), image=load(person.OUT + "/" + f, False), interpolation="Cubic"); H = im(h).outputs[0]; q = m.n("SeparateColor", im(c).outputs[0]).outputs; m3 = m.scale(m.uv(), (*metres, 1.)); w, over = weave(m, m3, .00052, .00060)
    slub = lambda a, b: m.ramp(m.n("TexNoise", Vector=m.scale(m3, (a, b, 1.)), Scale=1., Detail=3., Roughness=.7).outputs[0], .30, .70, .935, 1.065); thr = m.x("MULTIPLY", slub(1500., 90.), slub(80., 1350.)); fade = m.ramp(m.noise(6., 4., .6), .35, .70, .90, 1.10); base = m.mix(over, tuple(k * .93 for k in col), tuple(k * 1.09 for k in col)); base = m.mix(m.ramp(m.noise(2600., 2., .6, m3), .35, .7), base, tuple(min(1, k * 1.3) for k in col)); f = m.x("MULTIPLY", m.x("MULTIPLY", m.x("MULTIPLY", q[0], 2.), fade), thr); base = m.mix(1., base, m.n("CombineColor", f, f, f).outputs[0], "MULTIPLY")
    base = m.mix(m.x("MULTIPLY", m.ramp(m.noise(14., 5., .7), .52, .72), .34), base, (.13, .10, .07)); base = m.mix(m.x("MULTIPLY", m.ramp(m.noise(52., 6., .72), .63, .70), .42), base, (.10, .08, .06)); base = m.mix(m.x("MULTIPLY", q[1], .9), base, (.38, .25, .11)); n = m.bump(H, .006, 1.); n = m.bump(m.x("MULTIPLY", w, m.x("SUBTRACT", 1., q[1])), .00016, .55, n); m.set(Base_Color=base, Roughness=1., Specular_IOR_Level=.08, Sheen_Weight=0., Normal=n); return m.m
def jersey(col=(.060, .078, .095), rib=False):
    """heather jersey: fine columns of loops, two shades of yarn; hems turned up and sewn with two needles, seams round the arm and over the shoulder (numbers from cloth.sewing); rib: the band round the neck"""
    m = Mt("rib" if rib else "jersey"); p = m.scale(m.uv(), (1.9, 1.9 if not rib else 1., 1.)); q = m.n("SeparateXYZ", p).outputs; at = lambda n: m.n("Attribute", attribute_name=n).outputs["Fac"]; ab = lambda v: m.x("ABSOLUTE", v); fu = ab(m.x("SUBTRACT", m.x("FRACT", m.x("DIVIDE", q[0], .00085)), .5)); sl = m.x("FRACT", m.x("ADD", m.x("DIVIDE", q[1], .00062), m.x("MULTIPLY", fu, 1.3))); loop = m.x("MULTIPLY", m.x("SINE", m.x("MULTIPLY", sl, 3.14159)), m.x("SUBTRACT", 1., m.x("MULTIPLY", m.x("MULTIPLY", fu, fu), 3.2)))
    streak = m.n("TexNoise", Vector=m.scale(p, (1500., 1100., 1.)), Scale=1., Detail=4., Roughness=.75).outputs[0]; yarn = m.ramp(streak, .30, .72); far = m.ramp(pixel(m), .00016, .00050, 1., .25); yarn = m.x("ADD", .5, m.x("MULTIPLY", m.x("SUBTRACT", yarn, .5), far)); c = m.mix(yarn, tuple(k * .92 for k in col), tuple(min(1, k * 1.30 + .003) for k in col)); c = m.mix(m.ramp(m.noise(5., 4.), .3, .75, 0., .22), c, tuple(k * .7 for k in col))
    if rib: r = m.x("ABSOLUTE", m.x("SINE", m.x("MULTIPLY", q[0], 3.14159 / .0026))); c = m.mix(m.x("MULTIPLY", m.x("SUBTRACT", 1., r), .5), c, tuple(k * .45 for k in col)); n = m.bump(r, .0008, .9)
    else:
        e, al, arm, top = at("edge"), at("along"), at("arm"), at("top"); band = lambda v, x, w: m.n("MapRange", ab(m.x("SUBTRACT", v, x)), 0., w, 1., 0.).outputs[0]; dash = lambda l: m.x("GREATER_THAN", m.x("FRACT", m.x("DIVIDE", l, .0031)), .28)
        thread = m.x("MULTIPLY", m.x("MAXIMUM", m.x("GREATER_THAN", band(e, .0205, .0009), .45), m.x("GREATER_THAN", band(e, .0262, .0009), .45)), dash(al)); dent = m.x("MAXIMUM", band(e, .0205, .0028), band(e, .0262, .0028)); puck = m.x("MULTIPLY", m.noise(120., 3.), m.ramp(e, .010, .042, 2.1, 0.)); layer = m.ramp(e, .0275, .0300, 1., 0.); roll = m.ramp(e, 0., .0022, 0., 1.)
        ln = m.x("MAXIMUM", band(arm, 0., .0016), band(top, 0., .0016)); side = m.x("MAXIMUM", m.x("MULTIPLY", m.ramp(arm, -.011, -.009, 0., 1.), m.x("LESS_THAN", arm, 0.)), m.x("MULTIPLY", m.ramp(top, -.011, -.009, 0., 1.), m.x("LESS_THAN", top, 0.)))
        h = m.x("ADD", m.x("ADD", m.x("MULTIPLY", layer, .55), m.x("MULTIPLY", roll, .5)), m.x("ADD", m.x("MULTIPLY", puck, .55), m.x("SUBTRACT", m.x("MULTIPLY", side, .35), m.x("MULTIPLY", ln, 1.1)))); h = m.x("ADD", m.x("SUBTRACT", h, m.x("MULTIPLY", dent, .55)), m.x("MULTIPLY", thread, .5)); n = m.bump(h, .0014, .9)
        c = m.mix(m.x("MULTIPLY", ln, .45), c, tuple(k * .35 for k in col)); c = m.mix(m.x("MULTIPLY", thread, .8), c, tuple(k * 1.9 for k in col)); c = m.mix(m.x("MULTIPLY", m.x("SUBTRACT", dent, thread, clamp=True), .25), c, tuple(k * .4 for k in col))
    if not rib:                                                  # washed and worn since the morning: small soft creases, a yarn that is thicker here and thinner there, some lint
        soft = lambda k, o, e: m.x("SQRT", m.x("ADD", m.x("POWER", m.x("MULTIPLY", m.x("SUBTRACT", m.noise(k, o, .5), .5), 2.), 2.), e)); where = m.ramp(m.noise(6.5, 2.), .36, .66, .25, 1.); cr = m.x("ADD", m.x("MULTIPLY", soft(17., 2., .006), -1.), m.x("MULTIPLY", soft(46., 2., .010), -.36)); n = m.bump(m.x("MULTIPLY", cr, where), .0062, 1., n); n = m.bump(m.noise(240., 3., .6), .00055, .55, n)
        slub = m.n("TexNoise", Vector=m.scale(p, (26., 1150., 1.)), Scale=1., Detail=2., Roughness=.6).outputs[0]; wale = m.n("TexNoise", Vector=m.scale(p, (820., 34., 1.)), Scale=1., Detail=2., Roughness=.6).outputs[0]; f = m.x("ADD", m.x("ADD", .72, m.x("MULTIPLY", slub, .30)), m.x("MULTIPLY", wale, .26)); c = m.mix(1., c, m.n("CombineColor", f, f, f).outputs[0], "MULTIPLY"); c = m.mix(m.x("MULTIPLY", m.ramp(cr, -.16, -.04), .16), c, tuple(min(1, k * 1.7 + .012) for k in col)); lint = m.n("TexVoronoi", Vector=m.scale(p, (1., .35, 1.)), Scale=95.); c = m.mix(m.x("MULTIPLY", m.x("MULTIPLY", m.ramp(lint.outputs["Distance"], .02, .05, 1., 0.), m.x("GREATER_THAN", m.n("SeparateColor", lint.outputs["Color"]).outputs[0], .90)), .55), c, (.30, .29, .27))
    n = m.bump(m.x("MULTIPLY", loop, m.x("SUBTRACT", 1., m.ramp(pixel(m), .00016, .00034))), .00020, .32, n); m.set(Base_Color=c, Roughness=1., Specular_IOR_Level=.03, Sheen_Weight=0., Normal=n); return m.m
def wool(col=(.30, .29, .265)):
    m = Mt("wool"); q = m.n("SeparateXYZ", m.uv()).outputs; fu = m.x("ABSOLUTE", m.x("SUBTRACT", m.x("FRACT", m.x("MULTIPLY", q[0], 150.)), .5)); sl = m.x("FRACT", m.x("ADD", m.x("DIVIDE", q[1], .0019), m.x("MULTIPLY", fu, 1.6))); loop = m.x("MULTIPLY", m.x("SINE", m.x("MULTIPLY", sl, 3.14159)), m.x("SUBTRACT", 1., m.x("MULTIPLY", m.x("MULTIPLY", fu, fu), 3.2)))
    c = m.mix(m.ramp(m.noise(700., 3., .7), .35, .65), tuple(k * .62 for k in col), tuple(k * 1.25 for k in col)); n = m.bump(m.noise(1500., 3.), .0004, .5); n = m.bump(loop, .0007, .9, n); c = m.mix(m.ramp(m.noise(38., 4., .6), .40, .75, 0., .35), c, tuple(k * .62 for k in col)); c = m.mix(m.x("MULTIPLY", m.ramp(m.n("SeparateXYZ", m.rest()).outputs[2], .245, .185), m.ramp(m.noise(30., 5., .7), .40, .66, .15, .60)), c, (.24, .19, .14)); m.set(Base_Color=c, Roughness=1., Specular_IOR_Level=.1, Sheen_Weight=.35, Sheen_Roughness=.6, Normal=n, Subsurface_Weight=.15, Subsurface_Scale=.002); return m.m
def leather():
    m = Mt("boot"); c = m.tex("boot_col.jpg").outputs[0]; o = m.n("SeparateColor", m.tex("boot_orm.jpg", False).outputs[0]).outputs; z = m.n("SeparateXYZ", m.rest()).outputs[2]; c = m.n("HueSaturation", .512, .98, 1.50, 1., m.n("BrightContrast", c, .012, 0.).outputs[0]).outputs[0]; geo = m.n("NewGeometry").outputs["Pointiness"]; pit = m.n("SeparateColor", m.tex("boot_pit.jpg", False).outputs[0]).outputs[0]; welt = m.x("MULTIPLY", m.ramp(z, .020, .030, 0., 1.), m.ramp(z, .036, .050, 1., 0.)); grit = m.ramp(m.noise(520., 4., .7), .36, .62); low = m.x("MULTIPLY", m.ramp(m.x("ADD", m.n("TexNoise", Vector=m.scale(m.rest(), (30., 30., 44.)), Scale=1., Detail=9., Roughness=.70).outputs[0], m.ramp(z, .012, .100, .17, -.20, False)), .535, .600), m.ramp(m.noise(260., 5., .75), .30, .55, .35, 1.)); film = m.x("MULTIPLY", m.ramp(z, .015, .15, .15, .0), m.ramp(m.noise(11., 5., .65), .35, .65, .3, 1.4)); rub = m.ramp(geo, .508, .545, 1., .05)
    dust = m.x("MULTIPLY", m.x("MULTIPLY", m.x("ADD", m.x("MULTIPLY", m.x("MAXIMUM", pit, m.x("MULTIPLY", welt, .8)), .75), m.x("ADD", m.x("MULTIPLY", low, .78), film), clamp=True), m.x("ADD", m.x("MULTIPLY", grit, .35), .65)), rub); c = m.mix(dust, c, (.36, .31, .25)); c = m.mix(m.x("MULTIPLY", m.ramp(geo, .53, .60), .5), c, (.30, .19, .11)); c = m.mix(m.x("MULTIPLY", m.ramp(m.noise(95., 6., .75), .60, .70), .35), c, (.36, .24, .14))
    xx = m.n("SeparateXYZ", m.rest()).outputs[0]; bent = m.x("MULTIPLY", m.x("MULTIPLY", m.ramp(xx, .088, .108), m.ramp(xx, .146, .166, 1., 0.)), m.ramp(z, .040, .060)); sway = m.x("ADD", m.x("MULTIPLY", m.noise(24., 2.), 15.), m.x("MULTIPLY", m.noise(80., 3.), 3.2)); wr = m.x("SINE", m.x("ADD", m.x("MULTIPLY", xx, 6.2832 / .0125), sway)); wr = m.x("POWER", m.x("ADD", m.x("MULTIPLY", wr, .5), .5), 5.); wr = m.x("SUBTRACT", 1., m.x("MULTIPLY", wr, m.ramp(m.noise(55., 2.), .40, .60, .04, 1.))); wr = m.x("MULTIPLY", wr, bent)      # where the toes bend the leather has broken into creases across
    n = m.bump(m.noise(420., 4., .65), .0003, .35, m.n("NormalMap", 1.3, m.tex("boot_nor.jpg", False).outputs[0], uv_map="uv").outputs[0]); n = m.bump(wr, .0017, .8, n); m.set(Base_Color=c, Roughness=m.x("ADD", m.x("MULTIPLY", o[1], .85), m.x("MULTIPLY", dust, .25), clamp=True), Specular_IOR_Level=.4, Normal=n); return m.m
def capcloth(col=(.040, .043, .045)):
    m = Mt("cap"); f = m.ramp(m.n("RGBToBW", m.tex("cap_col.jpg").outputs[0]).outputs[0], .18, .42, .35, 1.9, False); c = m.mix(1., col, m.n("CombineColor", f, f, f).outputs[0], "MULTIPLY"); c = m.mix(m.x("MULTIPLY", m.ramp(m.noise(22., 5., .65), .5, .72), .30), c, (.15, .15, .145)); w, over = weave(m, m.scale(m.uv(), (.42, .42, 1.)), .00055, .00055, True)
    n = m.bump(w, .00018, .6, m.n("NormalMap", 1.2, m.tex("cap_nor.jpg", False).outputs[0], uv_map="uv").outputs[0]); m.set(Base_Color=c, Roughness=.93, Specular_IOR_Level=.2, Sheen_Weight=.3, Normal=n); return m.m
def plain(name, col, rough, metal=0.): return Mt(name, Base_Color=col, Roughness=rough, Metallic=metal).m
def hair(name, melanin=.72, red=.35, rough=.32, grey=.0):
    """strands; a part of them (grey) has lost its colour"""
    m = bpy.data.materials.new("person_" + name); m.use_nodes = True; t = m.node_tree; t.nodes.remove(t.nodes["Principled BSDF"]); b = t.nodes.new("ShaderNodeBsdfHairPrincipled"); b.parametrization = "MELANIN"
    for k, v in {"Melanin": melanin, "Melanin Redness": red, "Roughness": rough, "Radial Roughness": .4, "Random Color": .35, "Random Roughness": .2}.items(): b.inputs[k].default_value = v
    if grey:
        i = t.nodes.new("ShaderNodeHairInfo"); r = t.nodes.new("ShaderNodeMapRange")
        for k, v in enumerate((grey - .02, grey + .02, .10, melanin), 1): r.inputs[k].default_value = v
        t.links.new(i.outputs["Random"], r.inputs[0]); t.links.new(r.outputs[0], b.inputs["Melanin"])
    t.links.new(b.outputs[0], t.nodes["Material Output"].inputs[0]); return m
