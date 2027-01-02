"""Material inputs for the layer-aware rig (layerwise.fea), one dict per filament family.

    from materials import material
    m = material("PETG")                      # median layer strength, Bambu PETG Basic TDS as the absolute anchor
    m = material("ABS", level="p25")          # weaker-quartile layer strength, MyTechFun's own MPa as the anchor
    m["Xt"], m["provenance"]["Xt"]            # every field says where its number came from

Two sources, kept apart:
  * TDS: manufacturer datasheets read first-hand on 2026-12-20 (ideal, annealed, dried coupons). Absolute anchors for
    in-layer strength, moduli and density where we have one.
  * MyTechFun: family medians and quartiles of his printed test pieces (family aggregates,
    built by summarise_mytechfun.py from the private workbook). The workbook itself is never read here. These carry
    what a datasheet does not: how much the layers lose in tension and in shear, one-minute creep, a heat limit.

Fields the rig uses: Ep, Ez, nu, Gz_factor (stiffness, MPa), Xt, Zt, S (strength, MPa), rho. Density is g/mm3 in these
dicts and in the tables below, the unit the solver's mm and MPa go with. A case file and `materials show` use g/cm3,
as datasheets do; fea.resolve_material and describe() convert.
Used only where G-code gives a cell one bead direction ("bead": true): Ey, Yt, Sy, the stiffness, tensile strength and
shear strength across neighbouring beads within one layer. Nothing in our data measures them, so they default to the
across-layer figures Ez, Zt, S. A dict without them gets the same defaults.
Extra fields (information for the caller, the solver ignores them): Sp, creep_60s_factor,
heat_limit_C, torque_layer_ratio, family, level, anchor, provenance, warnings.
"""
import csv, os

class Material(dict):
    """A material dict produced and normalised by this package, not a case-file input."""

HERE = os.path.dirname(os.path.abspath(__file__))
SHIPPED = os.path.join(HERE, "data", "mytechfun_petg.csv")       # PETG only, with MyTechFun's credit (see README)
LOCAL = os.path.join(os.environ.get("LAYERWISE_HOME", os.path.join(os.path.expanduser("~"), ".layerwise")), "mytechfun_families.csv")
AGG = LOCAL if os.path.exists(LOCAL) else SHIPPED
MYTECHFUN = "MyTechFun family aggregate (mytechfun.com; full table for Patreon supporters)"

# Datasheets opened 2026-12-20 (PCTG and nylon 2026-12-21). Bending modulus is used for Ep/Ez (our parts bend), X-Y tensile for Xt.
TDS = {
    "Bambu PETG Basic": dict(family="PETG", Ep=1790.0, Ez=1580.0, Xt=48.0, Zt=39.0, rho=1.25e-3, hdt_045=69.0, hdt_18=65.0,
                             src="Bambu PETG Basic TDS V2.0 (additive-x.com/shop/mpattachments/file/viewonline/id/580/product_id/2330)"),
    "Bambu PLA Basic": dict(family="PLA", Ep=2750.0, Ez=2370.0, Xt=39.0, Zt=35.0, rho=1.24e-3, hdt_045=57.0, hdt_18=54.0,
                            src="Bambu PLA Basic TDS V2.0 (cdn.shopify.com/s/files/1/0380/5149/files/Bambu_PLA_Basic_Technical_Data_Sheet.pdf)"),
    "Bambu PETG-CF": dict(family="PETG-CF", Ep=2890.0, Ez=1680.0, Xt=59.0, Zt=38.0, rho=1.25e-3, hdt_045=74.0, hdt_18=68.0,
                          src="Bambu PETG-CF TDS V2.0 (cdn.shopify.com/s/files/1/0380/5149/files/Bambu_PETG-CF_Technical_Data_Sheet.pdf)"),
    "Bambu PLA-CF": dict(family="PLA-CF", Ep=3700.0, Ez=2260.0, Xt=38.0, Zt=26.0, rho=1.22e-3, hdt_045=55.0, hdt_18=54.0,
                         src="Bambu PLA-CF TDS V2.0 (cdn.shopify.com/s/files/1/0380/5149/files/Bambu_PLA-CF_Technical_Data_Sheet.pdf)"),
    "Bambu ABS": dict(family="ABS", Ep=1880.0, Ez=1590.0, Xt=41.0, Zt=32.0, rho=1.05e-3, hdt_045=87.0, hdt_18=84.0,
                      src="Bambu ABS TDS V2.0 (additive-x.com/shop/mpattachments/file/viewonline/id/566/product_id/2315)"),
    "Bambu ASA": dict(family="ASA", Ep=1920.0, Ez=1650.0, Xt=37.0, Zt=31.0, rho=1.05e-3, hdt_045=100.0, hdt_18=92.0,
                      src="Bambu ASA TDS V3.0 (polyalkemi.no/wp-content/uploads/2024/01/Bambu_ASA_Technical_Data_Sheet.pdf)"),
    # PC: the sheet's two HDT figures came back in an order that cannot be right (117 C at 1.8 MPa, 112 C at 0.45), so they are left out until read again.
    "Bambu PC": dict(family="PC", Ep=2310.0, Ez=1620.0, Xt=62.0, Zt=56.0, rho=1.20e-3,
                     src="Bambu PC TDS V2.0, dry (additive-x.com/shop/mpattachments/file/viewonline/id/591/product_id/2340)"),
    "Bambu PAHT-CF": dict(family="PAHT-CF", Ep=4120.0, Ez=1680.0, Xt=88.0, Zt=64.0, rho=1.06e-3, hdt_045=194.0, hdt_18=170.0,
                          src="Bambu PAHT-CF TDS V2.0, dry state: nylon takes up water and softens (cdn.shopify.com/s/files/1/0380/5149/files/Bambu_PAHT-CF_Technical_Data_Sheet.pdf)"),
    # No Bambu PCTG. The sheet does not define ZX; taken as upright (pulled across the layers). Its HDT pair is the resin maker's, not printed bars.
    "Essentium PCTG": dict(family="PCTG", Ep=1780.0, Ez=1720.0, Xt=44.0, Zt=45.0, rho=1.23e-3, hdt_045=76.0, hdt_18=64.0,
                           src="Essentium PCTG TDS V1.0, 2020-04-27, XY and ZX columns (nexa3d.com/wp-content/uploads/2024/07/TDS-Essentium-PCTG.pdf)"),
    # Plain nylon: Bambu sells none. The sheet gives no Z bending modulus, so both moduli are its Young's moduli (bending X-Y is 2510). Wet (6.16% water): 724 / 660, Xt 34.3, Zt 13.7.
    "Polymaker PolyMide CoPA": dict(family="NYLON", Ep=2703.0, Ez=2209.0, Xt=78.0, Zt=45.8, rho=1.12e-3, hdt_045=111.0, hdt_18=70.0,
                                    src="Polymaker PolyMide CoPA TDS V5.5, dry state, Young's moduli: nylon takes up water and softens (polymaker.com/wp-content/uploads/lana-downloads/TDS_Polymaker_PolyMide-CoPA_V5.5_2026-01-06_EN.pdf)"),
}
DEFAULT_TDS = {t["family"]: name for name, t in TDS.items()}

# Densities for families with no TDS above: one maker's filament standing for the family, read 2027-01-02. MyTechFun's table has none.
# Makers differ by a few per cent, more with the glass share. RESIN is left out: cured resins are not filaments.
RHO = {
    "ABS-CF": (1.06e-3, "Siraya Tech Fibreheart ABS-CF TDS, 10% carbon (siraya.tech/pages/siraya-tech-fibreheart-abs-cf-tds)"),
    "ABS-GF": (1.08e-3, "Bambu ABS-GF TDS V1.0 (lesimprimantes3d.fr/dl/Bambu_ABS-GF_Technical_Data_Sheet.pdf)"),
    "ASA-CF": (1.02e-3, "Bambu ASA-CF TDS V1.0 (lesimprimantes3d.fr/dl/Bambus_ASA-CF_Technical_Data_Sheet.pdf)"),
    "ASA-GF": (1.11e-3, "Spectrum ASA-X GF10 TDS (spectrumfilaments.com/wp-content/uploads/2023/11/en_tds_spectrum_asax_x_gf10.pdf)"),
    "NYLON-CF": (1.09e-3, "Bambu PA6-CF TDS V3.0 (polyalkemi.no/wp-content/uploads/2024/01/Bambu_PA6-CF_Technical_Data_Sheet-v2.pdf)"),
    "PC-CF": (1.20e-3, "Spectrum PC CF, 10% carbon (spectrumfilaments.com/en/?p=16559)"),
    "PET-CF": (1.29e-3, "Bambu PET-CF TDS V3.0 (cdn.shopify.com/s/files/1/0224/5205/files/Bambu_PET-CF_Technical_Data_Sheet.pdf)"),
    "PET-GF": (1.38e-3, "Raise3D Industrial PET GF TDS V1.0 (s1.raise3d.com/2023/03/Raise3D-Industrial-PET-GF_TDS_V1.pdf)"),
    "PETG-GF": (1.38e-3, "Polymaker PolyCore PETG-1312 TDS V2.0, 20% glass, pellets (polymaker.com/wp-content/uploads/lana-downloads/PolyCore-PETG-1312_TDS_EN_V2.0.pdf)"),
    "PLA-GF": (1.337e-3, "Polymaker HT-PLA-GF TDS V1.1, 12% glass (polymaker.com/wp-content/uploads/lana-downloads/Polymaker-HT-PLA-GF_TDS_EN_V1.1.pdf)"),
    "PPA-CF": (1.25e-3, "Bambu PPA-CF TDS V1.0 (additive-x.com/shop/mpattachments/file/viewonline/id/916/product_id/2729)"),
    "PPA-GF": (1.27e-3, "Siraya Tech Fibreheart PPA-GF TDS, 15% glass (siraya.tech/pages/fibreheart-ppa-gf-tds)"),
    "PPS": (1.38e-3, "INTAMSYS PPS TDS V1 (cdn.shopify.com/s/files/1/0022/2671/6784/files/INTAMSYS_PPS_TDS_V1.pdf)"),
    "PPS-CF": (1.26e-3, "Bambu PPS-CF TDS V1.0 (additive-x.com/shop/mpattachments/file/viewonline/id/918/product_id/2730)"),
}
STAND_IN_RHO = 1.24e-3         # g/mm3. With no density on file, what the slicer is told and what shares of the mass are worked out with. No mass is reported from it

# Assumptions. None is measured.
NU = 0.38                      # Poisson's ratio
GZ_FACTOR = 0.85               # interlayer shear modulus as a share of the isotropic value from Ez
VON_MISES = 3 ** -0.5          # in-layer shear strength / tensile strength
EZ_RATIO = {"plain": (1580.0 / 1790.0, "Bambu PETG Basic TDS bending moduli Z / X-Y (PLA Basic gives 2370 / 2750)"),
            "fibre": (1680.0 / 2890.0, "Bambu PETG-CF TDS bending moduli Z / X-Y")}

_rows = None
def _table():
    global _rows
    if _rows is None:
        _rows = {r["family"]: r for r in csv.DictReader(open(AGG))}
    return _rows


def _cls(family):
    return "ALL-CF" if family.endswith("-CF") else "ALL-GF" if family.endswith("-GF") else "ALL-PLAIN"


def _get(family, key, stat="median", pool=True):
    """(value, n, family the number came from). Falls back on the pooled class row when the family has no figure."""
    col = key if stat == "median" else f"{key}_{stat}"
    for fam in (family, _cls(family)) if pool else (family,):
        r = _table().get(fam)
        if r and r.get(col) not in (None, ""):
            return float(r[col]), int(float(r[key + "_n"])), fam
    return None, 0, None


def families(min_n=5):
    """Families with at least min_n filaments behind the across-layer tensile ratio and a stiffness figure."""
    out = []
    for fam, r in _table().items():
        if fam.startswith("ALL-") or fam == "RESIN": continue
        if int(float(r["layer_ratio_n"] or 0)) >= min_n and r["flex_mod_mpa"]: out.append(fam)
    return out


def _datasheet(family, level, rho):
    """A family with no measured layer figures on this machine, built from its maker's datasheet. The sheet's Z tensile is
    for ideal coupons, and real prints fall short of it, so median, p25 and p75 take the sheet's figure times the
    shortfall PETG shows against its own sheet (MyTechFun's PETG ratio over the PETG sheet's). The layer-plane shear
    ratio is PETG's too. Both are assumptions, there so that a datasheet run is not flattered next to a measured one."""
    a = TDS[DEFAULT_TDS[family]]; p = TDS[DEFAULT_TDS["PETG"]]; fibre = _cls(family) != "ALL-PLAIN"; src = a["src"]; warn = []
    Xt, Ep, Ez = float(a["Xt"]), float(a["Ep"]), float(a["Ez"]); prov = dict(Xt=src, Ep=src, Ez=src)
    if level == "tds": Zt = float(a["Zt"]); prov["Zt"] = f"{src}: Z tensile, ideal coupons (optimistic bound)"
    else:
        zr, n, _ = _get("PETG", "layer_ratio", level); k = zr / (p["Zt"] / p["Xt"]); Zt = k * float(a["Zt"])
        prov["Zt"] = f"ASSUMED {k:.2f} x the datasheet Z tensile ({a['Zt']:g} MPa, {src}). {k:.2f} is how far PETG prints fall short of PETG's own sheet at {level} ({MYTECHFUN}: PETG ratio {zr:.3f}, n = {n}, against {p['Zt']:g} / {p['Xt']:g}). Not measured for {family}"
    Sp = VON_MISES * Xt; slevel = "p75" if level == "tds" else level; sr, n, _ = _get("PETG", "shear_v_ratio", slevel); S = sr * Sp
    prov["Sp"] = "ASSUMED Xt / sqrt(3) (von Mises)"; prov["S"] = f"ASSUMED {sr:.3f} x Sp, PETG's {slevel} upright / flat shear pin ratio ({MYTECHFUN}, n = {n}). Not measured for {family}"
    if rho is None: rho = float(a["rho"]); prov["rho"] = src
    else: prov["rho"] = "caller"
    prov["creep_60s_factor"] = prov["torque_layer_ratio"] = "no data"; prov["heat_limit_C"] = f"no data. Datasheet HDT: {a['hdt_045']:g} C at 0.45 MPa, {a['hdt_18']:g} C at 1.8 MPa" if a.get("hdt_045") else "no data"
    for k_, z in (("Ey", "Ez"), ("Yt", "Zt"), ("Sy", "S")): prov[k_] = f"ASSUMED = {z}: a bead is taken to bond to its neighbour in the layer no better than to the layer below. Not measured"
    prov["nu"] = "ASSUMED 0.38"; prov["Gz_factor"] = "ASSUMED 0.85 of Ez / (2 (1 + nu))"
    warn.append(f"datasheet figures only: the layer strengths are the {DEFAULT_TDS[family]} sheet's, marked down by PETG's measured shortfall. Measured layer adhesion for {family} is in MyTechFun's table, "
                "for his Patreon supporters (patreon.com/mytechfun); then `layerwise materials import <workbook.xlsx>`")
    if fibre: warn.append("fibre-filled: in-layer properties depend on line direction, which the rig does not model")
    return Material(Ep=Ep, Ez=Ez, nu=NU, Gz_factor=GZ_FACTOR, Xt=Xt, Zt=Zt, S=S, rho=rho, Sp=Sp, Ey=Ez, Yt=Zt, Sy=S, creep_60s_factor=None, heat_limit_C=None, torque_layer_ratio=None,
                    family=family, level=level, anchor=DEFAULT_TDS[family], source=f"datasheet ({DEFAULT_TDS[family]})", provenance=prov, warnings=warn)

def available():
    """Families that work here: those with measured layer figures (the shipped PETG row, or an imported table), then those on datasheet figures."""
    t = [f for f in _table() if not f.startswith("ALL-") and f != "RESIN"]; return sorted(t), sorted(f for f in DEFAULT_TDS if f not in t and TDS[DEFAULT_TDS[f]].get("Zt"))

def material(family="PETG", level="median", anchor="auto", in_layer_shear="von_mises", rho=None):
    """Material dict for layer_fea.Model.

    family  a row of mytechfun_families.csv: PLA, PETG, ABS, ASA, PC, NYLON, PETG-CF, NYLON-CF, ABS-GF ... (families()).
    level   which layer-strength figures to use. 'median', 'p25' (weak quartile), 'p75': MyTechFun's across-layer
            tensile ratio and layer-plane shear ratio at that quantile. 'tds': the datasheet's own Z tensile (ideal
            coupons, the optimistic bound) with the P75 shear ratio. Xt and the moduli do not move with level.
    anchor  where the absolute numbers (Xt, Ep, Ez, rho) come from. 'auto': the family's datasheet in TDS if there is
            one, else 'mytechfun'. 'mytechfun': family medians (tensile bar load / 16 mm2, his flexural modulus).
            A name in TDS, or your own dict with Xt, Ep and optionally Ez, Zt, rho, src (your filament's datasheet).
    in_layer_shear  'von_mises' (Xt / sqrt 3) or 'measured' (MyTechFun's shear pin / tensile ratio, which reads higher).
    """
    family = family.upper(); t = _table()
    if level not in ("median", "p25", "p75", "tds"): raise ValueError("level: median, p25, p75 or tds")
    if family not in t and family in available()[1] and anchor in ("auto", DEFAULT_TDS[family]): return _datasheet(family, level, rho)
    if family not in t:
        raise ValueError(f"no data for {family!r}; measured: {available()[0]}, on datasheet figures: {available()[1]}. Other materials come from "
                         "MyTechFun's results table, a benefit for his Patreon supporters: get the workbook from "
                         "https://www.patreon.com/mytechfun and run `layerwise materials import <workbook.xlsx>` "
                         "(it stays on your machine), or give your own figures in the case: \"material\": {\"base\": \"PETG\", \"Xt\": 50, ...} "
                         "starts from a family that is here and replaces the figures given (keys and units: docs/materials.md).")
    if level not in ("median", "p25", "p75", "tds"): raise ValueError("level: median, p25, p75 or tds")
    prov, warn = {}, []
    fibre = _cls(family) != "ALL-PLAIN"

    # --- absolute anchor ---
    if anchor == "auto": anchor = DEFAULT_TDS.get(family, "mytechfun")
    if isinstance(anchor, dict): a = dict(anchor); a.setdefault("src", "caller's own figures"); aname = "custom"
    elif anchor == "mytechfun": a = None; aname = "mytechfun"
    elif anchor in TDS:
        a = TDS[anchor]; aname = anchor
        if a["family"] != family: warn.append(f"anchor {anchor} is a {a['family']} datasheet, used for {family}")
    else: raise ValueError(f"anchor: 'auto', 'mytechfun', a dict, or one of {sorted(TDS)}")
    if level == "tds" and not (a and a.get("Zt")): raise ValueError(f"level='tds' needs a datasheet with a Z tensile figure; none for {family}")

    if a:
        Xt, Ep = float(a["Xt"]), float(a["Ep"]); prov["Xt"] = prov["Ep"] = a["src"]
    else:
        Xt, n, _ = _get(family, "tensile_mpa", pool=False); prov["Xt"] = f"{MYTECHFUN}: {family} median tensile bar load x g / 16 mm2 (4 x 4 mm section, mytechfun.com/pla/), n = {n}"
        Ep, n, _ = _get(family, "flex_mod_mpa", pool=False); prov["Ep"] = f"{MYTECHFUN}: {family} median flexural modulus (from his 1.25 kg, 30 s bending deflection), n = {n}"
        if Xt is None or Ep is None: raise ValueError(f"{family}: no tensile or stiffness aggregate")
    if a and a.get("Ez"): Ez = float(a["Ez"]); prov["Ez"] = a["src"]
    else:
        r, why = EZ_RATIO["fibre" if fibre else "plain"]; Ez = r * Ep
        prov["Ez"] = f"ASSUMED {r:.2f} x Ep, borrowed from {why}; MyTechFun does not measure stiffness across the layers"
        warn.append("Ez is borrowed from another family's datasheet ratio")

    # --- across-layer tensile ---
    if level == "tds":
        Zt = float(a["Zt"]); zr = Zt / Xt; prov["Zt"] = f"{a['src']}: Z tensile, ideal coupons (optimistic bound)"
    else:
        zr, n, src = _get(family, "layer_ratio", level)
        if zr is None: raise ValueError(f"{family}: no across-layer tensile ratio at {level}")
        Zt = zr * Xt; prov["Zt"] = f"{zr:.3f} x Xt. {MYTECHFUN}: {src} {level} of upright bar / flat bar break load, n = {n}"
        if src != family: warn.append(f"across-layer tensile ratio taken from {src} (too few {family} tests for {level})")

    # --- shear ---
    sm, n_sm, src_sm = _get(family, "shear_tensile_ratio")
    if in_layer_shear == "measured" and sm:
        Sp = sm * Xt; prov["Sp"] = f"{sm:.3f} x Xt. {MYTECHFUN}: {src_sm} median of (flat shear pin load / 39.27 mm2) / (tensile bar load / 16 mm2), n = {n_sm}"
    else:
        Sp = VON_MISES * Xt; prov["Sp"] = "ASSUMED Xt / sqrt(3) (von Mises)" + (f"; MyTechFun's shear pin reads {sm:.3f} x Xt for {src_sm} (n = {n_sm}), so this is the lower of the two" if sm and sm > VON_MISES else "")
    slevel = "p75" if level == "tds" else level
    sr, n, src = _get(family, "shear_v_ratio", slevel)
    if sr is None: raise ValueError(f"{family}: no layer-plane shear ratio at {slevel}")
    S = sr * Sp; prov["S"] = f"{sr:.3f} x Sp. {MYTECHFUN}: {src} {slevel} of upright shear pin / flat shear pin break load, n = {n}"
    if src != family: warn.append(f"layer-plane shear ratio taken from {src} (too few upright {family} shear tests)")
    tr, n_t, src_t = _get(family, "torque_v_ratio", slevel)
    prov["torque_layer_ratio"] = f"{MYTECHFUN}: {src_t} {slevel} of upright / flat max torque, n = {n_t}. A second reading of layer-plane shear; not used for S. Specimen size not confirmed, so ratio only"
    if tr and abs(tr - sr) > 0.25: warn.append(f"the two layer-shear readings disagree (pin {sr:.2f}, torque {tr:.2f}); S uses the pin")

    # --- density ---
    if rho is not None: prov["rho"] = "caller"
    elif a and a.get("rho"): rho = float(a["rho"]); prov["rho"] = a["src"]
    elif family in DEFAULT_TDS: rho = TDS[DEFAULT_TDS[family]]["rho"]; prov["rho"] = TDS[DEFAULT_TDS[family]]["src"]
    elif family in RHO: rho, prov["rho"] = RHO[family]
    else: prov["rho"] = "none on file: add \"rho\" (g/cm3) to the material to get a mass"; warn.append("no density on file: mass and strength per gram are left out")

    # --- time and heat (information; the solver does not apply them) ---
    c60, n, src = _get(family, "defl_60s_ratio_10kg")
    creep60 = round(1 / c60, 3) if c60 else None
    prov["creep_60s_factor"] = f"1 / {c60}. {MYTECHFUN}: {src} median of bending deflection at 60 s / at 1 s under 10 kg, n = {n}. Multiply Ep and Ez by it for a one-minute hold. Says nothing about days" if c60 else "no data"
    ht, n, src = _get(family, "deform_temp_c")
    prov["heat_limit_C"] = f"{MYTECHFUN}: {src} median 'deform temp' (first movement of a loaded test piece as it is heated; his own test, not HDT), n = {n}" if ht else "no data"
    if a and a.get("hdt_045"): prov["heat_limit_C"] += f". Datasheet HDT for comparison: {a['hdt_045']:g} C at 0.45 MPa, {a['hdt_18']:g} C at 1.8 MPa"
    for k, z in (("Ey", "Ez"), ("Yt", "Zt"), ("Sy", "S")): prov[k] = f"ASSUMED = {z}: a bead is taken to bond to its neighbour in the layer no better than to the layer below. Not measured; likely on the low side. Used only with bead directions from G-code"
    prov["nu"] = "ASSUMED 0.38"; prov["Gz_factor"] = "ASSUMED 0.85 of Ez / (2 (1 + nu))"
    if fibre: warn.append("fibre-filled: in-layer properties depend on line direction, which the rig does not model")

    return Material(Ep=Ep, Ez=Ez, nu=NU, Gz_factor=GZ_FACTOR, Xt=Xt, Zt=Zt, S=S, rho=rho, Sp=Sp, Ey=Ez, Yt=Zt, Sy=S,
                    creep_60s_factor=creep60, heat_limit_C=ht, torque_layer_ratio=tr,
                    family=family, level=level, anchor=aname, source="MyTechFun layer ratios" + ("" if AGG == LOCAL else " (the shipped PETG row)") + f", absolute figures from {aname}", provenance=prov, warnings=warn)


NEAR_C = 10.0                  # a service temperature this close under the limit is warned about: a rule of thumb, not a measured margin

def heat_limit(m):
    """(temperature in C, what it is) for a material dict, (None, None) with no figure. The measured limit first. A family on
    datasheet figures has none, so its sheet's heat deflection temperature at 1.8 MPa stands in: the lower of a sheet's two."""
    if m.get("heat_limit_C") is not None: return float(m["heat_limit_C"]), "at which a loaded MyTechFun test piece of the family first moves (median)"
    t = TDS.get(m.get("anchor"), {}); return (float(t["hdt_18"]), f"heat deflection temperature at 1.8 MPa on the {m['anchor']} datasheet") if t.get("hdt_18") else (None, None)

def heat_warning(m, temp, name="the part"):
    """What a run says about a service temperature: a line when it is within NEAR_C of the material's limit, above it, or cannot be checked."""
    lim, what = heat_limit(m); fam = m.get("family", "the case's own material")
    if lim is None: return f"{name} at {temp:g} C was not checked for heat: there is no heat limit on file for {fam}."
    if temp < lim - NEAR_C: return None
    return f"{name} at {temp:g} C is {'at or above' if temp >= lim else 'within ' + format(NEAR_C, 'g') + ' C of'} the heat limit of {fam}, {lim:g} C ({what}). Strength and sag here are room-temperature figures, so expect a weaker, softer part."


UNITS = dict(Ep="MPa", Ez="MPa", Ey="MPa", Xt="MPa", Zt="MPa", S="MPa", Yt="MPa", Sy="MPa", Sp="MPa", rho="g/cm3", heat_limit_C="C")

def describe(m):
    """Plain-text table of a material dict: value, unit and source per field. Density is shown in g/cm3, the unit a
    case file takes, so a figure copied from here into a case is right."""
    keys = ["Ep", "Ez", "Ey", "nu", "Gz_factor", "Xt", "Zt", "S", "Yt", "Sy", "Sp", "rho", "creep_60s_factor", "heat_limit_C", "torque_layer_ratio"]
    out = [f"{m['family']}, level {m['level']}, anchor {m['anchor']}, source: {m.get('source', 'custom')}"]
    for k in keys:
        v = m[k] * 1000 if k == "rho" and m[k] is not None else m[k]; out.append(f"  {k:18s} {'-' if v is None else f'{v:.4g}':>8s} {UNITS.get(k, ''):5s}  {m['provenance'].get(k, '')}")
    out += [f"  ! {w}" for w in m["warnings"]]
    return "\n".join(out)


if __name__ == "__main__":
    import sys
    args = sys.argv[1:] or ["PETG"]
    print(describe(material(*args)))
