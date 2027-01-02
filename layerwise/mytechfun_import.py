"""Build the local materials table from MyTechFun's results workbook.

The workbook is a benefit for MyTechFun's Patreon supporters (https://www.patreon.com/mytechfun). layerwise does not
ship it. If you have your own copy, `layerwise materials import <workbook.xlsx>` writes family aggregates (count,
median, quartiles per base polymer x fibre filler) to ~/.layerwise/ on your machine and unlocks every family in it.
Nothing is uploaded and no per-product rows are written. Do not commit the output to a public repo.
"""
import os, re, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = None
OUT = os.path.join(os.environ.get("LAYERWISE_HOME", os.path.join(os.path.expanduser("~"), ".layerwise")))
MIN_N = 3   # families with fewer filaments than this are left out

# column in the workbook -> (short name, unit, meaning)
COLS = {
    "Tensile (kg)": ("tensile_kg", "kg", "tensile break load, MyTechFun's printed test bar"),
    "Layer adhesion (kg)": ("layer_kg", "kg", "break load across layers, same bar printed upright"),
    "Layer/Tensile %": ("layer_ratio", "ratio", "layer adhesion / tensile (1 = isotropic)"),
    "Shear stress (kg)": ("shear_kg", "kg", "shear break load"),
    "Max Torque (Nm)": ("torque_nm", "Nm", "max torque, twist test"),
    "Digital IZOD kJ/m2": ("izod_kj_m2", "kJ/m2", "Izod impact (toughness: low = brittle)"),
    "Flexural modulus": ("flex_mod_mpa", "MPa", "flexural modulus (stiffness)"),
    "Elastic Modulus ": ("elastic_mod_mpa", "MPa", "elastic modulus (newer tests only)"),
    "Bending Strength": ("bend_strength_mpa", "MPa", "bending strength (newer tests only)"),
    "10kg 60\"": ("defl_10kg_60s_mm", "mm", "bending deflection, 10 kg for 60 s"),
    "Deform temp": ("deform_temp_c", "C", "temperature at which the test bar deforms"),
    "Creep Day1": ("creep_day1", "mm", "creep test reading after a day"),
    # added 2026-12-20 for layerwise.materials
    "Shear (vertical)": ("shear_v_kg", "kg", "shear break load, pin printed upright (shear on the layer plane; tests from 2024-02)"),
    "Max Torque (vert)": ("torque_v_nm", "Nm", "max torque, twist bar printed upright (torsion shear on the layer plane; tests from 2024-02)"),
}

# Ratios worked out per filament, then aggregated (added 2026-12-20). Each is (short name, meaning, function of the row).
# Specimen sections, from https://www.mytechfun.com/pla/ (read 2026-12-20): tensile and layer adhesion bars have a
# minimal cross-section of 4 x 4 mm (16 mm2); the shear pin is 5 mm diameter in double shear (39.27 mm2).
G, A_TENS, A_SHEAR = 9.80665, 16.0, 39.27
def _r(a, b): return lambda d: d[a] / d[b]
RATIOS = [
    ("tensile_mpa", "MPa", "tensile strength in the layers: tensile_kg x g / 16 mm2", lambda d: d["Tensile (kg)"] * G / A_TENS),
    ("layer_mpa", "MPa", "tensile strength across the layers: layer_kg x g / 16 mm2", lambda d: d["Layer adhesion (kg)"] * G / A_TENS),
    ("shear_mpa", "MPa", "shear strength, pin printed flat: shear_kg x g / 39.27 mm2", lambda d: d["Shear stress (kg)"] * G / A_SHEAR),
    ("shear_v_mpa", "MPa", "shear strength on the layer plane, pin printed upright: shear_v_kg x g / 39.27 mm2", lambda d: d["Shear (vertical)"] * G / A_SHEAR),
    ("shear_tensile_ratio", "ratio", "shear_mpa / tensile_mpa (von Mises would give 0.577)", lambda d: (d["Shear stress (kg)"] / A_SHEAR) / (d["Tensile (kg)"] / A_TENS)),
    ("shear_v_ratio", "ratio", "upright shear / flat shear: layer-plane shear as a share of in-layer shear", _r("Shear (vertical)", "Shear stress (kg)")),
    ("torque_v_ratio", "ratio", "upright max torque / flat max torque: a second reading of layer-plane shear", _r("Max Torque (vert)", "Max Torque (Nm)")),
    ("defl_60s_ratio_5kg", "ratio", "bending deflection at 60 s / at 1 s, 5 kg (one-minute creep)", _r('5kg 60"', '5kg 1"')),
    ("defl_60s_ratio_10kg", "ratio", "bending deflection at 60 s / at 1 s, 10 kg (one-minute creep, higher stress)", _r('10kg 60"', '10kg 1"')),
    ("defl_nonlin_10kg", "ratio", "deflection at 10 kg / (8 x deflection at 1.25 kg), both at 1 s (1 = linear)", lambda d: d['10kg 1"'] / (8 * d['1,25kg 1"'])),
    ("creep_day1_ratio", "ratio", "creep reading day 1 / day 0 (rank families, nothing more: the reading holds an undocumented offset, near 11 mm by its fit to the bending deflections, so this is not a sag ratio)", _r("Creep Day1", "Creep Day0")),
    ("creep_day5_ratio", "ratio", "creep reading day 5 / day 0 (tests from 2024-10)", _r("Creep Day5", "Creep Day0")),
    ("bend_tensile_ratio", "ratio", "bending strength (MPa) / tensile_mpa (newer tests only)", lambda d: d["Bending Strength"] / (d["Tensile (kg)"] * G / A_TENS)),
]
# Pooled rows so a family with too few upright tests can fall back on its class.
POOLS = {"ALL-PLAIN": lambda f: f == "no", "ALL-CF": lambda f: f == "cf", "ALL-GF": lambda f: f == "gf"}

def main(src=None):
    global SRC
    SRC = src or SRC; os.makedirs(OUT, exist_ok=True)
    df = pd.read_excel(SRC, sheet_name="Filaments", header=1)
    top = " ".join(str(v) for v in pd.read_excel(SRC, sheet_name="Filaments", header=None, nrows=1).iloc[0].dropna()); date = re.search(r"last update:?\s*(\d{4}-\d{2}-\d{2})", top)      # the workbook dates itself in its first row
    when = f"updated {date[1]}" if date else os.path.basename(SRC)
    df = df[df["Brand"].notna() & df["Base"].notna()].copy()
    df["Fibers"] = df["Fibers"].fillna("no").str.lower()
    df["family"] = df["Base"].str.upper() + df["Fibers"].map(lambda f: "" if f == "no" else "-" + f.upper())
    import numpy as np
    num = {c: pd.to_numeric(df[c], errors="coerce") for c in df.columns if c not in ("Brand", "Filament type", "Base", "Color", "Fibers", "family")}
    for short, _, _, fn in RATIOS:
        v = fn(num).replace([np.inf, -np.inf], np.nan); df["r:" + short] = v.where(v > 0)
    groups = [(fam, g) for fam, g in df.groupby("family")] + [(name, df[df["Fibers"].map(sel)]) for name, sel in POOLS.items()]
    rows = []
    for fam, g in groups:
        if len(g) < MIN_N: continue
        r = {"family": fam, "n": len(g)}
        for short, _, _, _ in RATIOS:
            v = g["r:" + short].dropna()
            r[short + "_n"] = len(v)
            r[short] = round(v.median(), 3) if len(v) >= MIN_N else None      # no figure from fewer than MIN_N filaments
            r[short + "_p25"] = round(v.quantile(0.25), 3) if len(v) >= 4 else None
            r[short + "_p75"] = round(v.quantile(0.75), 3) if len(v) >= 4 else None
        for col, (short, _, _) in COLS.items():
            v = pd.to_numeric(g[col], errors="coerce").dropna()
            if col == "Layer/Tensile %": v = v[(v > 0) & (v < 2)]
            r[short + "_n"] = len(v)
            r[short] = round(v.median(), 3) if len(v) else None
            r[short + "_p25"] = round(v.quantile(0.25), 3) if len(v) >= 4 else None
            r[short + "_p75"] = round(v.quantile(0.75), 3) if len(v) >= 4 else None
        rows.append(r)
    out = pd.DataFrame(rows); out["_pool"] = out["family"].str.startswith("ALL-")
    out = out.sort_values(["_pool", "n"], ascending=[True, False]).drop(columns="_pool")
    out.to_csv(os.path.join(OUT, "mytechfun_families.csv"), index=False)

    # markdown: medians, with the count of filaments behind each family
    show = ["tensile_kg", "layer_ratio", "izod_kj_m2", "flex_mod_mpa", "torque_nm", "defl_10kg_60s_mm", "deform_temp_c"]
    units = {v[0]: v[1] for v in COLS.values()}
    md = ["# Material families: medians from MyTechFun's tests", "",
          f"Source: MyTechFun test results (Patreon supporters' workbook, {when}), aggregated by "
          "`layerwise materials import`. Medians across all filaments of a family; the CSV has the counts and the 25th and "
          f"75th percentiles. Families with fewer than {MIN_N} filaments are left out. Values are on MyTechFun's own "
          "test pieces: compare families with each other, don't read them as datasheet numbers.", "",
          "| Family | n | " + " | ".join(f"{s} ({units[s]})" for s in show) + " |",
          "|---|---|" + "---|" * len(show)]
    for _, r in out.iterrows():
        md.append(f"| {r['family']} | {r['n']} | " + " | ".join("" if pd.isna(r[s]) else f"{r[s]:g}" for s in show) + " |")
    md += ["", "## Layer and time ratios (added 2026-12-20, feed `layerwise.materials`)", "",
           "Worked out per filament, then the median (count) per family. `ALL-*` rows pool every plain, carbon-fibre "
           "and glass-fibre filament. MPa figures use MyTechFun's stated specimen sections "
           "(https://www.mytechfun.com/pla/: tensile and layer bars 4 x 4 mm, shear pin 5 mm diameter in double shear, 39.27 mm2).", ""]
    show2 = ["tensile_mpa", "layer_ratio", "shear_tensile_ratio", "shear_v_ratio", "torque_v_ratio", "defl_60s_ratio_10kg", "creep_day1_ratio"]
    md += ["| Family | " + " | ".join(show2) + " |", "|---|" + "---|" * len(show2)]
    for _, r in out.iterrows():
        md.append(f"| {r['family']} | " + " | ".join("" if pd.isna(r[s]) else f"{r[s]:g} ({int(r[s + '_n'])})" for s in show2) + " |")
    md += ["", "Ratio columns: " + "; ".join(f"`{a}` {c}" for a, _, c, _ in RATIOS) + "."]
    md += ["", "Columns: " + "; ".join(f"`{v[0]}` {v[2]}" for v in COLS.values()) + "."]
    open(os.path.join(OUT, "mytechfun_families.md"), "w").write("\n".join(md) + "\n")
    print(f"MyTechFun workbook, {when}"); print(out[["family", "n"] + show].to_string(index=False))

if __name__ == "__main__":
    main()
