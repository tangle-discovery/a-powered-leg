"""The one list of finishes, for the pictures (v2/shoot.py) and for the page (three.js MeshPhysicalMaterial).
    python renders/materials.py        writes renders/materials.json and the tiles in renders/tex/
Colours are chosen by eye beside photographs of real legs; they are not measured. Everything is drawn here, no outside texture.
In materials.json: finishes.<name>.linear is the colour the renderer uses; finishes.<name>.three can be spread into MeshPhysicalMaterial after
colour strings go through new Color(), and *Map names through a texture loader (repeat wrapping, colorSpace NoColorSpace). `map` says how a tile lies on the part:
  wrap   u = angle round the leg's own z axis x 60 mm, v = z          (carbon: the weave runs round the shell)
  box    the two coordinates in the plane of the face, chosen by its normal
size_mm is the width of one tile."""
import json, os
import numpy as np
from PIL import Image
H = os.path.dirname(os.path.abspath(__file__))

def finish(linear, rough, metal=0., **k):
    lo, hi = rough if isinstance(rough, tuple) else (rough, rough)
    return dict(linear=list(linear), rough=[lo, hi], metal=metal, **k)

ORANGE = (.72, .13, .012)
F = {
    # metals, bare. Dark on purpose: a brighter metal photographs like white paint
    "al_milled": finish((.45, .46, .475), (.24, .36), 1., tile="machined", note="bare machined aluminium"),
    "al_bead": finish((.36, .37, .385), (.34, .48), 1., tile="grain", note="bead-blasted aluminium"),
    "ti": finish((.30, .29, .275), (.24, .40), 1., tile="machined"),
    "steel": finish((.33, .327, .32), (.20, .34), 1., tile="machined"),
    "steel_ground": finish((.45, .447, .44), (.07, .17), 1.),
    "brass": finish((.52, .37, .17), (.18, .34), 1., tile="machined"),
    "bronze": finish((.36, .22, .115), (.24, .42), 1., tile="machined"),
    "copper_bar": finish((.78, .40, .26), (.20, .38), 1., tile="machined"),
    "copper_wire": finish((.46, .165, .055), (.20, .36), 1., coat=(.7, .09), note="enamelled winding wire: copper under varnish"),
    "magnet": finish((.42, .41, .395), (.13, .26), 1., note="nickel plated"),
    "nickel": finish((.46, .435, .39), (.17, .34), 1.),
    "laminations": finish((.23, .23, .245), .36, 1., tile="plies"),
    "solder": finish((.66, .665, .67), (.13, .34), 1.),
    "pcb_gold": finish((.90, .63, .27), (.18, .32), 1.),
    # metals, coated
    "al_black": finish((.0145, .0147, .0158), (.30, .42), 0., ior=1.52, tile="grain", edge=dict(linear=[.62, .62, .63], width_mm=.28, amount=.35), note="black anodised over a fine blast; corners rubbed bare in places"),
    "al_titan": finish((.205, .192, .175), (.34, .46), .75, tile="grain", edge=dict(linear=[.62, .61, .59], width_mm=.28, amount=.3), note="aluminium, fine blast, anodised a warm titanium grey: the second tone, for the load-bearing frame"),
    "paint_titan": finish((.205, .192, .175), (.36, .50), 0., tile="grain", coat=(.25, .32), note="satin paint in the colour of al_titan, for carbon laminate and plastic: no metal; a scratch shows the dark primer"),
    "steel_black": finish((.017, .017, .0185), (.28, .44), 0., ior=1.52, coat=(.25, .2), tile="grain", edge=dict(linear=[.40, .39, .38], width_mm=.28, amount=.35), note="black oxide, oiled"),
    # carbon
    "carbon": finish((.018, .018, .020), (.30, .46), 0., coat=(1., .045), coat_ior=1.55, tile="twill", note="2x2 twill, tows 2 mm, under clear resin"),
    "carbon_satin": finish((.018, .018, .020), (.34, .50), 0., coat=(.18, .34), coat_ior=1.5, tile="twill", note="the same laminate, peel-ply blasted to satin: foot blades. A flat glossy blade throws one white sheet of light"),
    "carbon_edge": finish((.028, .028, .029), .52, 0., tile="plies", note="cut laminate: plies 0.28 mm apart"),
    # rubber, plastic, cloth
    "rubber": finish((.014, .014, .0145), (.48, .72), 0., tile="grain"),
    "rubber_orange": finish(ORANGE, .52, 0., tile="grain"),
    "plastic_black": finish((.017, .017, .018), .44, 0., tile="grain"),
    "plastic_white": finish((.60, .59, .55), .42, 0., sss=(.15, .002)),
    "nylon": finish((.026, .027, .029), .66, 0., tile="grain"),
    "silicone": finish((.36, .345, .31), .58, 0., sss=(.6, .006), note="the liner's gel: cloudy, a little yellow, powdered dull"),
    "silicone_dark": finish((.030, .031, .034), .40, 0., sss=(.15, .002), note="inner socket and brim: dark, so that the leg is the brightest thing"),
    "ptfe": finish((.68, .68, .66), .42, 0., sss=(.3, .003)),
    "foam": finish((.078, .078, .080), .92, 0., tile="grain", note="polyurethane, lighter than the rubber under it"),
    "fabric": finish((.055, .057, .062), .9, 0., sheen=(.4, .45), tile="weave"),
    "label": finish((.62, .62, .60), .38), "chip": finish((.017, .017, .018), .48), "ceramic": finish((.40, .33, .25), .42),
    "pcb": finish((.010, .014, .013), .36, 0., coat=(.55, .16)),
    "cell_wrap": finish((.045, .075, .095), .26, 0., coat=(.4, .12)),
    "spring_paint": finish((.022, .022, .024), .36, 0., coat=(.5, .15), note="was orange; the design language keeps orange for what a hand touches"),
    "paint_orange": finish(ORANGE, .38), "heatshrink": finish((.013, .013, .014), .34),
    "cable_black": finish((.016, .016, .017), (.34, .52), coat=(.15, .3)), "cable_white": finish((.56, .55, .51), (.34, .52), coat=(.15, .3), note="white silicone wire, a little yellowed"), "cable_red": finish((.30, .017, .012), (.34, .52), coat=(.15, .3)),
    "cable_blue": finish((.017, .055, .17), (.34, .52), coat=(.15, .3)), "cable_orange": finish((.62, .13, .015), (.34, .52), coat=(.15, .3)),
    "braid_steel": finish((.38, .375, .37), .30, 1., tile="weave"), "braid_nylon": finish((.018, .018, .019), .5, 0., tile="weave"),
    # clear things and light
    "glass": finish((.93, .97, .96), .03, 0., transmission=1., ior=1.5), "pane_clear": finish((.93, .94, .94), .05, 0., transmission=.98, ior=1.49, note="clear plastic pane, 1 mm, coated against glare"), "pane_smoke": finish((.62, .63, .64), .05, 0., transmission=.96, ior=1.49, note="clear plastic pane, lightly smoked, 1 mm: lets 60 of 100 parts of light through (chosen by eye)"), "kapton": finish((.62, .24, .018), .16, 0., transmission=.55, ior=1.65),
    "grease": finish((.42, .27, .08), .14, 0., transmission=.6, ior=1.47),
    "led": finish((.8, .85, .8), .2, 0., emission=([.55, 1., .62], 2.5)),
}
# ------------------------------------------------ tiles: normal in RGB (tangent space, y up), roughness in one grey tile. All repeat without a seam
N = 256
u, v = np.meshgrid(np.arange(N) / N, 1 - np.arange(N) / N)
rng = np.random.default_rng(5)
def noise(fu, fv, seed):                    # smooth periodic noise with about fu x fv bumps, 0 to 1
    k = np.fft.fft2(np.random.default_rng(seed).normal(size=(N, N))); a = np.fft.fftfreq(N) * N
    g = np.exp(-(a[None, :] / fu) ** 2 - (a[:, None] / fv) ** 2); q = np.fft.ifft2(k * g).real; return (q - q.min()) / np.ptp(q)
def twill():                                # 8 tows each way in one tile of 16 mm
    n = 8; x, y = u * n, v * n; t = ((np.floor(x) + np.floor(y)) / 4 % 1) < .5; a, b = x % 1 - .5, y % 1 - .5
    h = np.where(t, 1 - 4 * a * a, 1 - 4 * b * b); return h * .16, np.where(t, .30, .46) / .46, 16.
def weave(): h = .5 + .5 * np.sin(2 * np.pi * 8 * u) * np.sin(2 * np.pi * 8 * v); return h * .2, 1 - .25 * h, 7.2
def machined():                             # cutter lines 0.3 mm apart, faint
    w = noise(90, 1.5, 3); h = .25 * (.5 + .5 * np.sin(2 * np.pi * 32 * u)) + .75 * w; return h * .0044, .66 + .34 * w, 9.6
def grain(): h = noise(70, 70, 4); return h * .016, .8 + .2 * noise(3, 3, 6), 6.
def plies(): h = .5 + .5 * np.sin(2 * np.pi * (16 * v + .15 * np.sin(2 * np.pi * u))); return h * .033, .8 + .2 * h, 4.48
T = dict(twill=twill, weave=weave, machined=machined, grain=grain, plies=plies)
SRGB = lambda c: [12.92 * x if x <= .0031308 else 1.055 * x ** (1 / 2.4) - .055 for x in c]
HEX = lambda c: "#" + "".join(f"{round(255 * min(1, max(0, x))):02x}" for x in SRGB(c))

def main():
    os.makedirs(H + "/tex", exist_ok=True); tiles = {}
    for n, f in T.items():
        h, r, size = f(); px = size / N; dx = (np.roll(h, -1, 1) - np.roll(h, 1, 1)) / (2 * px); dy = (np.roll(h, 1, 0) - np.roll(h, -1, 0)) / (2 * px)
        k = np.stack([-dx, -dy, np.ones_like(h)], -1); k /= np.linalg.norm(k, axis=-1, keepdims=True)
        Image.fromarray(((k * .5 + .5) * 255 + .5).astype("u1")).save(f"{H}/tex/{n}_normal.png", optimize=True)
        Image.fromarray((r.clip(0, 1) * 255 + .5).astype("u1")).save(f"{H}/tex/{n}_rough.png", optimize=True)
        tiles[n] = dict(normalMap=f"tex/{n}_normal.png", roughnessMap=f"tex/{n}_rough.png", size_mm=size, map="wrap" if n == "twill" else "box")
    for n, f in F.items():
        lo, hi = f["rough"]; t = dict(color=HEX(f["linear"]), metalness=f["metal"], roughness=hi if f.get("tile") else round((lo + hi) / 2, 3))
        if "ior" in f: t["ior"] = f["ior"]
        if "coat" in f: t.update(clearcoat=f["coat"][0], clearcoatRoughness=f["coat"][1])
        if "sheen" in f: t.update(sheen=f["sheen"][0], sheenRoughness=f["sheen"][1])
        if "transmission" in f: t.update(transmission=f["transmission"], thickness=.0015)
        if "emission" in f: t.update(emissive=HEX(f["emission"][0]), emissiveIntensity=f["emission"][1])
        if "tile" in f: t.update(normalMap=tiles[f["tile"]]["normalMap"], roughnessMap=tiles[f["tile"]]["roughnessMap"], normalScale=[1, 1])
        f["three"] = t
    json.dump(dict(about="Finishes for the pictures and the page. Made by renders/materials.py; colours chosen by eye, not measured.",
                   view=dict(tone="AgX", three="renderer.toneMapping = THREE.AgXToneMapping", note="the pictures add Blender's 'Medium High Contrast' look; the page needs a little more contrast or a darker surround to match"),
                   tiles=tiles, finishes=F), open(H + "/materials.json", "w"), indent=1)
    print(len(F), "finishes,", len(tiles), "tiles")
if __name__ == "__main__": main()
