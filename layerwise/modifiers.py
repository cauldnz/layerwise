"""Modifiers: a box or a cylinder, in mesh coordinates, that prints with its own settings. They are the modifier
volumes of Bambu Studio and Orca: more walls and solid infill round a screw hole, say, without making the whole part
heavier.

    "modifiers": [{"name": "round the screw", "part": "plate",
                   "cylinder": {"axis": "z", "center": [0, 0, 0], "radius": 7},
                   "print": {"walls": 6, "infill": 1.0}}]

`cylinder` takes axis, center (the coordinate along the axis is ignored), radius, and from and to along the axis
(default: the part's own extent). `box` takes min and max. `print` takes walls, infill, top, bottom and pattern (Bambu Studio's name
for the infill pattern); anything left out is the part's own setting. `part` picks one part of an assembly; without it the modifier applies to every printed
part it overlaps.

On a sliced run the modifier goes to the slicer as a modifier volume, in a 3MF, and the G-code shows what it made.
Bambu Studio and Orca only: PrusaSlicer's command line has no way in for one. Without a slicer, the estimate gives the
cells inside it the modifier's walls, skins and infill."""
import json, uuid, zipfile, numpy as np, trimesh
from xml.sax.saxutils import quoteattr

AX = {"x": 0, "y": 1, "z": 2}
KEYS = {"name", "part", "box", "cylinder", "print"}
PRINT = {"walls", "infill", "top", "bottom", "pattern"}
SHARED = {"adaptivecubic", "supportcubic", "lightning"}   # patterns laid out once for the whole part, whatever density a zone asks for

def extent(mod, bounds):
    """(lo, hi) along the modifier's own axis, and for a box its corners: the shape in numbers."""
    if "box" in mod: return np.asarray(mod["box"]["min"], float), np.asarray(mod["box"]["max"], float)
    c = mod["cylinder"]; a = AX[c["axis"]]
    return float(c.get("from", bounds[0][a] - 0.01)), float(c.get("to", bounds[1][a] + 0.01))

def inside(mod, bounds, P):
    """Which points P (n x 3, mesh coordinates) lie inside the modifier."""
    P = np.asarray(P, float)
    if "box" in mod:
        lo, hi = extent(mod, bounds); return np.all((P >= lo) & (P <= hi), axis=1)
    c = mod["cylinder"]; a = AX[c["axis"]]; o = [i for i in range(3) if i != a]; z0, z1 = extent(mod, bounds)
    d = P[:, o] - np.asarray(c["center"], float)[o]
    return ((d ** 2).sum(1) <= float(c["radius"]) ** 2) & (P[:, a] >= z0) & (P[:, a] <= z1)

def mesh(mod, bounds):
    """The modifier as a closed mesh, for the slicer."""
    if "box" in mod:
        lo, hi = extent(mod, bounds); m = trimesh.creation.box(hi - lo); m.apply_translation((lo + hi) / 2); return m
    c = mod["cylinder"]; a = AX[c["axis"]]; z0, z1 = extent(mod, bounds)
    m = trimesh.creation.cylinder(float(c["radius"]), z1 - z0, sections=96)          # along z, centred on the origin
    if a != 2: m.apply_transform(trimesh.geometry.align_vectors([0, 0, 1], np.eye(3)[a]))
    at = np.asarray(c["center"], float).copy(); at[a] = (z0 + z1) / 2; m.apply_translation(at); return m

def pattern(over, process):
    """The infill pattern a modifier needs, or None to take the part's. Bambu Studio sizes adaptive and support cubic from the
    plain average of the densities of every zone that uses them, so one solid zone thickened the whole part and came out 9% full
    itself, and lightning has no density to raise. A zone with a density of its own gets a pattern that keeps to it (issue 137)."""
    if "pattern" in over: return over["pattern"]
    if process.get("sparse_infill_pattern") not in SHARED or "infill" not in over or f"{100 * float(over['infill']):g}%" == process.get("sparse_infill_density"): return None
    return "zig-zag" if over["infill"] >= 0.99 else "cubic"

def bambu_settings(over, process):
    """The part's print overrides as Bambu Studio's per-volume settings. process: the part's own."""
    out = {}; pat = pattern(over, process)
    if pat: out["sparse_infill_pattern"] = pat
    if "walls" in over: out["wall_loops"] = str(int(over["walls"]))
    if "infill" in over: out["sparse_infill_density"] = f"{100 * float(over['infill']):g}%"
    if "top" in over: out["top_shell_layers"] = str(int(over["top"]))
    if "bottom" in over: out["bottom_shell_layers"] = str(int(over["bottom"]))
    return out

def _meta(k, v): return f'    <metadata key="{k}" value={quoteattr(str(v))}/>'

NS = ('xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" '
      'xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p"')

def write_3mf(path, part, mods, cfg):
    """A Bambu Studio project holding the part and its modifier volumes, all already placed on the bed (bed
    coordinates), with the run's machine, process and filament settings as its project settings. Bambu Studio's command
    line crashes on a 3MF with no project settings, so they go in even though the same settings are also loaded."""
    vols = [("part", part, "normal_part", {})] + [(f"modifier {i + 1}", m, "modifier_part", bambu_settings(s, cfg["process"])) for i, (m, s) in enumerate(mods)]
    sub = ['<?xml version="1.0" encoding="UTF-8"?>', f'<model unit="millimeter" xml:lang="en-US" {NS}>', ' <metadata name="BambuStudio:3mfVersion">1</metadata>', ' <resources>']
    comps = []; ms = ['<?xml version="1.0" encoding="UTF-8"?>', '<config>', '  <object id="1000">', _meta("name", "part"), _meta("extruder", 1)]
    for pid, (name, m, kind, s) in enumerate(vols, start=1):
        sub.append(f'  <object id="{pid}" p:UUID="{uuid.uuid4()}" type="model">\n   <mesh>\n    <vertices>')
        sub += [f'     <vertex x="{a:.6f}" y="{b:.6f}" z="{c:.6f}"/>' for a, b, c in m.vertices]
        sub.append('    </vertices>\n    <triangles>'); sub += [f'     <triangle v1="{a}" v2="{b}" v3="{c}"/>' for a, b, c in m.faces]
        sub.append('    </triangles>\n   </mesh>\n  </object>')
        comps.append(f'    <component p:path="/3D/Objects/object_1.model" objectid="{pid}" p:UUID="{uuid.uuid4()}" transform="1 0 0 0 1 0 0 0 1 0 0 0"/>')
        ms += [f'    <part id="{pid}" subtype="{kind}">', _meta("name", name), _meta("matrix", "1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1"), _meta("extruder", 1)]
        ms += [_meta(k, v) for k, v in s.items()] + ['    </part>']
    sub += [' </resources>', ' <build/>', '</model>']
    ms += ['  </object>', '  <plate>', _meta("plater_id", 1), _meta("plater_name", ""), _meta("locked", "false"), '    <model_instance>',
           _meta("object_id", 1000), _meta("instance_id", 0), _meta("identify_id", 101), '    </model_instance>', '  </plate>', '</config>']
    main = ['<?xml version="1.0" encoding="UTF-8"?>', f'<model unit="millimeter" xml:lang="en-US" {NS}>', ' <metadata name="Application">BambuStudio-02.09.00.00</metadata>',
            ' <metadata name="BambuStudio:3mfVersion">1</metadata>', ' <resources>', f'  <object id="1000" p:UUID="{uuid.uuid4()}" type="model">', '   <components>'] + comps + \
           ['   </components>', '  </object>', ' </resources>', ' <build>', f'  <item objectid="1000" p:UUID="{uuid.uuid4()}" transform="1 0 0 0 1 0 0 0 1 0 0 0" printable="1"/>', ' </build>', '</model>']
    rel = lambda target: ('<?xml version="1.0" encoding="UTF-8"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n'
                          f' <Relationship Target="{target}" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>\n</Relationships>')
    types = ('<?xml version="1.0" encoding="UTF-8"?>\n<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">\n'
             ' <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>\n'
             ' <Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>\n</Types>')
    project = {}
    for k in ("machine", "process", "filament"): project.update({a: b for a, b in cfg[k].items() if a not in ("type", "name", "from")})
    project.update(printer_settings_id=cfg["machine"]["name"], print_settings_id=cfg["process"]["name"], filament_settings_id=[cfg["filament"]["name"]])
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", types); z.writestr("_rels/.rels", rel("/3D/3dmodel.model")); z.writestr("3D/3dmodel.model", "\n".join(main))
        z.writestr("3D/_rels/3dmodel.model.rels", rel("/3D/Objects/object_1.model")); z.writestr("3D/Objects/object_1.model", "\n".join(sub))
        z.writestr("Metadata/model_settings.config", "\n".join(ms)); z.writestr("Metadata/project_settings.config", json.dumps(project, indent=1))
