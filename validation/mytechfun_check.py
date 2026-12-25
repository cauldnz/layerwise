"""MyTechFun's solid PETG test pieces against layerwise: the bending bar run as a case, the shear pin by hand.
Run: python validation/mytechfun_check.py   (about a minute)

The measured figures are PETG family medians and quartiles from his results workbook (update of 2026-11-04, a Patreon
benefit), worked out per filament. No row of the workbook is here. What is known of the test and what is assumed:
  * Bar: 80 x 10 x 4 mm, solid (mytechfun.com/pla/). Printed flat: assumed, as his tensile bar is.
  * Strength test, 64 mm span: not stated on the page, but his bending strength is 0.600 x his maximum load on every row,
    and 3 L / (2 b d^2) is 0.600 for L = 64 on this bar.
  * Hand-loaded test, 1.25 kg for 30 s, 50 mm span: his flexural modulus x his deflection is one constant (598.8), and
    F L^3 / (4 b d^3) is 598.8 for L = 50 on this bar.
  * Loading nose and supports are lines here, rollers there."""
import os, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import trimesh
from layerwise import case as C, materials

G = 9.81; B, D = 10.0, 4.0
MEASURED = dict(strength=(5, 81.4, 80.8, 82.9), load=(5, 135.6, 134.7, 138.1), modulus_64=(5, 2086, 2064, 2110), modulus_50=(31, 1535, 1377, 1641), defl_50=(31, 0.39, 0.365, 0.435),
                tensile=(37, 48.8, 42.2, 54.8), pin_flat=(37, 1163, 1103, 1259), pin_upright=(22, 899, 670, 999))             # n, median, p25, p75
show = lambda k: "{1:g} ({2:g} to {3:g}, n = {0})".format(*MEASURED[k])

def bar(h, span, force, folder):
    """Three-point bending as a case: two lines held up, one line pressed down at mid-span, solid print, z up."""
    m = trimesh.creation.box([80, B, D]); m.apply_translation(-m.bounds[0]); m.export(os.path.join(folder, "bar.stl"))
    line = lambda x, z: {"all": [{"plane": {"axis": "x", "at": x}}, {"plane": {"axis": "z", "at": z}}]}; a = 40 - span / 2
    c = dict(mesh="bar.stl", h=h, build_axis="z", material="PETG", slice=False, print=dict(walls=20, infill=1.0),
             supports=[dict(name="left", type="fixed", dofs="xz", where=line(a, "min")), dict(name="right", type="fixed", dofs="z", where=line(80 - a, "min")),
                       dict(name="sideways", type="fixed", dofs="y", exclude=False, where={"all": line(a, "min")["all"] + [{"plane": {"axis": "y", "at": "min"}}]})],
             loads=[dict(force=[0, 0, -force], where=line(40, "max"))])
    return C.run(c, folder, log=lambda *a: None)[0]

if __name__ == "__main__":
    m = materials.material("PETG"); hand = 2 * m["Xt"] * B * D ** 2 / (3 * 64)
    print(f"PETG card: Xt {m['Xt']:g}, S {m['S']:.1f}, Sp {m['Sp']:.1f}, Ep {m['Ep']:g} MPa. By hand the outer fibre reaches Xt at {hand:.0f} N on a 64 mm span.\n")
    print("| Grid | First failure, N | Highest cell, N | Governs | Modulus from sag, 64 mm span | Sag at 1.25 kg, 50 mm span | Modulus from it |\n|---|---|---|---|---|---|---|")
    with tempfile.TemporaryDirectory() as d:
        for h in (1.0, 0.5, 1 / 3):                                          # sizes that put the rollers of both spans on nodes
            r = bar(h, 64, 100.0, d); s = bar(h, 50, 1.25 * G, d); E = lambda q, L, F: F * L ** 3 / (4 * B * D ** 3 * q["sag_mm"])
            print(f"| {h:.2g} mm | {r['first_failure_N']:g} | {r['strength']['median']['worst_element_N']:g} | {r['governs']} | {E(r, 64, 100.0):.0f} | {s['sag_mm']:.3f} mm | {E(s, 50, 1.25 * G):.0f} |", flush=True)
    print(f"\nMeasured: maximum load {show('load')} N, bending strength {show('strength')} MPa, modulus {show('modulus_64')} MPa on the 64 mm span;"
          f"\n{show('defl_50')} mm at 1.25 kg on the 50 mm span, modulus {show('modulus_50')} MPa.")
    A = 39.27; print(f"\nShear pin, load / {A} mm2 against the card: upright S x area = {m['S'] * A:.0f} N, measured {show('pin_upright')} N; flat Sp x area = {m['Sp'] * A:.0f} N, measured {show('pin_flat')} N."
                     f"\nThe in-layer check does not use Sp. It holds the largest principal tension against Xt, and in pure shear that is the shear stress, so shear within the layer alone would pass up to Xt x area = {m['Xt'] * A:.0f} N.")
