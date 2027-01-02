"""Slice inside the tool: hand the mesh and the case's print settings to a slicer's command line and get G-code back.

find() takes $LAYERWISE_SLICER, else bambu-studio, orca-slicer, snapmaker-orca or prusa-slicer on PATH. Bambu Studio and Orca get the
STL and three small settings files (printer, process, filament); PrusaSlicer gets flags. No skirt or brim. Supports are
left to the slicer: it adds them where its own overhang check asks, and what it adds is how we know an orientation
needs them (the part is still simulated on its own). `"enable_support": "0"` in the case's `slice` dict turns them off.
G-code is cached by a hash of the mesh as it lies on the bed and the settings, in one folder per user (cache_dir), so
variants of a part sent to different results folders share a slice. Run with Bambu Studio 2.9 and with
PrusaSlicer 2.7.2 (issue #33), and with Snapmaker Orca 2.4.2 and 2.4.3. Standard OrcaSlicer gets the same command as
Snapmaker Orca but has not been run.

The slicer wants z up. UP[b] lists, for each slicer axis, the mesh axis it takes when mesh axis b points up: a turn,
never a mirror, with the low end of b on the bed."""
import hashlib, json, os, shutil, subprocess, numpy as np

UP = {"x": (1, 2, 0), "y": (2, 0, 1), "z": (0, 1, 2)}
NAMES = ("bambu-studio", "BambuStudio", "orca-slicer", "OrcaSlicer", "snapmaker-orca", "prusa-slicer", "PrusaSlicer")

def to_bed(v, b):
    """Points or a 3-vector in mesh coordinates -> as they lie in the slicer."""
    return np.asarray(v)[..., list(UP[b])]

def from_bed(a, b):
    """A grid indexed in slicer axes (or a 3-vector) -> mesh axes."""
    back = np.argsort(UP[b]); return np.asarray(a)[back] if np.ndim(a) == 1 else np.ascontiguousarray(np.transpose(a, back))

def find():
    p = os.environ.get("LAYERWISE_SLICER")
    if p: return None if p == "off" else shutil.which(p)
    return next((w for w in map(shutil.which, NAMES) if w), None)

def bambu_settings(pr, rho, family, size, extra):
    """Printer, process and filament for Bambu Studio or Orca. Anything not named keeps the slicer's built-in default."""
    head = lambda kind: {"type": kind, "name": "layerwise " + kind, "from": "system"}      # "system" passes the CLI's compatibility check without a vendor profile
    bed = max(256.0, float(max(size[:2])) + 20); w = str(pr["line"]); fits = {"compatible_printers": ["layerwise machine"]}
    machine = dict(head("machine"), printer_model="layerwise", nozzle_diameter=["0.4"], printable_area=["0x0", f"{bed}x0", f"{bed}x{bed}", f"0x{bed}"], printable_height=str(max(256.0, float(size[2]) + 10)))
    process = dict(head("process"), **fits, layer_height=str(pr["layer"]), initial_layer_print_height=str(pr["layer"]), wall_loops=str(int(pr["walls"])), top_shell_layers=str(int(pr["top"])),
                   bottom_shell_layers=str(int(pr["bottom"])), top_shell_thickness="0", bottom_shell_thickness="0", sparse_infill_density=f"{100 * pr['infill']:g}%", skirt_loops="0", brim_type="no_brim", enable_support="1",
                   **{k: w for k in ("line_width", "outer_wall_line_width", "inner_wall_line_width", "sparse_infill_line_width", "internal_solid_infill_line_width", "top_surface_line_width", "initial_layer_line_width")})
    process.update({k: str(v) for k, v in extra.items()})
    filament = dict(head("filament"), **fits, filament_type=[family], filament_density=[f"{rho:g}"], filament_diameter=["1.75"])
    return dict(machine=machine, process=process, filament=filament)

def prusa_flags(pr, rho, extra, log=lambda x: None):
    f = {"layer-height": pr["layer"], "first-layer-height": pr["layer"], "perimeters": int(pr["walls"]), "top-solid-layers": int(pr["top"]), "bottom-solid-layers": int(pr["bottom"]), "top-solid-min-thickness": 0,
         "bottom-solid-min-thickness": 0, "fill-density": f"{100 * pr['infill']:g}%", "extrusion-width": pr["line"], "first-layer-extrusion-width": pr["line"], "skirts": 0, "filament-density": f"{rho:g}", "support-material": True}
    f.update({k.replace("_", "-"): v for k, v in extra.items()})
    if str(f["fill-density"]) == "100%" and "fill-pattern" not in f:         # PrusaSlicer's default pattern refuses 100% (issue #134)
        f["fill-pattern"] = "rectilinear"; log("solid infill: fill_pattern set to rectilinear, because PrusaSlicer's default pattern does not print at 100%")
    return [x for k, v in f.items() if v is not False for x in (("--" + k,) if v is True else ("--" + k, str(v)))]   # True is a bare switch

def cache_dir():
    """$LAYERWISE_CACHE, else layerwise under the user's cache folder ($XDG_CACHE_HOME or ~/.cache)."""
    return os.environ.get("LAYERWISE_CACHE") or os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache"), "layerwise")

def gcode(mesh, b, pr, rho=1.24, family="PLA", cache=None, extra=None, exe=None, log=lambda x: None, modifiers=None):
    """G-code for the mesh printed with mesh axis b up. Returns its path, or None when there is no slicer. log is told
    whether the slicer ran or the cache had it. modifiers: [(mesh in the part's coordinates, print overrides)], sliced
    as modifier volumes in a 3MF (modifiers.py); Bambu Studio and Orca only."""
    exe = exe or find()
    if not exe: return None
    m = mesh.copy(); m.vertices = to_bed(m.vertices, b); size = m.bounds[1] - m.bounds[0]; prusa = "prusa" in os.path.basename(exe).lower()
    mods = [(q.copy(), s) for q, s in (modifiers or [])]
    for q, _ in mods: q.vertices = to_bed(q.vertices, b)
    if mods and prusa: raise ValueError("modifiers need Bambu Studio or Orca: PrusaSlicer's command line has no way to take a modifier volume. Set LAYERWISE_SLICER to one of them, or run with --no-slice")
    orca = "orca" in os.path.basename(exe).lower()
    if not prusa:                                                            # put it on the middle of the bed ourselves and tell the slicer to leave it: left to arrange, it turns a diagonal part about z,
        bed = max(256.0, float(max(size[:2])) + 20)                          # and what comes back no longer lines up with the mesh
        t = [(bed - size[0]) / 2 - m.bounds[0][0], (bed - size[1]) / 2 - m.bounds[0][1], -m.bounds[0][2]]; m.apply_translation(t)
        for q, _ in mods: q.apply_translation(t)
    cfg = prusa_flags(pr, rho, extra or {}, log) if prusa else bambu_settings(pr, rho, family, size, extra or {})
    if orca: cfg["machine"]["layer_change_gcode"] = "G92 E0"                  # Orca refuses relative extrusion without a reset at each layer
    from . import modifiers as MOD
    zones = [(q, MOD.bambu_settings(s, cfg["process"])) for q, s in mods]
    for i, ((_, s), (_, z)) in enumerate(zip(mods, zones)):
        if "sparse_infill_pattern" in z and "pattern" not in s: log(f"modifier {i + 1}: {z['sparse_infill_pattern']} infill, because {cfg['process']['sparse_infill_pattern']} is laid out for the whole part and can't keep a zone's own density")
        if z.get("sparse_infill_pattern") in MOD.SHARED: log(f"  WARNING: modifier {i + 1} asks for {z['sparse_infill_pattern']}, which is laid out from the average density of every zone that uses it, so the zone won't keep its own")
    key = hashlib.sha1(np.ascontiguousarray(m.vertices, "<f8").tobytes() + np.ascontiguousarray(m.faces, "<i8").tobytes() + json.dumps([cfg, os.path.basename(exe)], sort_keys=True).encode()
                      + b"".join(np.ascontiguousarray(q.vertices, "<f8").tobytes() + json.dumps(s, sort_keys=True).encode() for q, s in zones)).hexdigest()[:16]
    d = os.path.abspath(os.path.join(cache or cache_dir(), key)); out = os.path.join(d, "plate_1.gcode")
    if os.path.exists(out): log(f"G-code from cache ({d})"); return out
    log(f"slicing with {os.path.basename(exe)}"); os.makedirs(d, exist_ok=True); stl = os.path.join(d, "part.stl"); m.export(stl)
    if mods:
        stl = os.path.join(d, "part.3mf"); MOD.write_3mf(stl, m, mods, cfg)                        # the part and its modifier volumes, as a Bambu project
    if prusa: cmd = [exe, "--export-gcode", "--output", out] + cfg + [stl]
    else:
        for k, v in cfg.items(): json.dump(v, open(os.path.join(d, k + ".json"), "w"))
        cmd = [exe, "--load-settings", f"{d}/machine.json;{d}/process.json", "--load-filaments", f"{d}/filament.json", "--arrange", "0", "--orient", "0", "--slice", "0", "--outputdir", d] + (["--allow-newer-file"] if orca else ["--export-3mf", "sliced.3mf"]) + [stl]   # Snapmaker Orca 2.4.2 crashes drawing the 3MF's thumbnail
    run = subprocess.run(cmd, capture_output=True, text=True)
    if run.returncode != 0 or not os.path.exists(out):
        shutil.rmtree(d, ignore_errors=True); raise RuntimeError(f"slicer failed ({os.path.basename(exe)}, exit {run.returncode}): " + (run.stderr or run.stdout)[-400:])
    return out
