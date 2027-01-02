# Materials

`layerwise materials list` shows what works on this machine, and `layerwise materials show PLA` every figure with
its source. Each result carries `material_source`. There are three levels, best first:

1. **The user's own figures**: `"material": {...}` in the case, all eight of the first rows below, or
   `{"base": "PETG", "Xt": 50, "rho": 1.27}`: that family's figures with the ones given put in their place (a
   datasheet gives two or three, not eight). Only the figures given change: `Zt` and `S` stay the family's and do
   not follow a new `Xt`; `Sp` does. `material_source` then names the family and the figures replaced.

   | key | unit | what it is |
   |---|---|---|
   | `Ep` | MPa | stiffness in the layer (a datasheet's X-Y bending modulus) |
   | `Ez` | MPa | stiffness across the layers (Z bending modulus) |
   | `nu` | none | Poisson's ratio; 0.38 if unknown |
   | `Gz_factor` | none | shear stiffness between layers, as a share of `Ez / (2 (1 + nu))`; 0.85 if unknown |
   | `Xt` | MPa | tensile strength in the layer (X-Y tensile) |
   | `Zt` | MPa | tensile strength across the layers, as printed (well under a datasheet's Z tensile) |
   | `S` | MPa | shear strength between layers |
   | `rho` | g/cm3 | density, as a datasheet gives it (PETG is 1.25, not 0.00125) |
   | `Sp` | MPa | optional: shear strength in the layer. Left out, it is `Xt / sqrt(3)` (von Mises) |
   | `Ey`, `Yt`, `Sy` | MPa | optional, used only with `"bead": true`: stiffness, tensile and shear strength between neighbouring beads in one layer. Left out, they are `Ez`, `Zt`, `S` |

   Both kinds of dict take density in g/cm3. A printed-material `rho` under 0.02 is read as g/mm3, the unit before
   this table existed, and the run log says so. `materials show` prints each figure with its unit.
2. **Measured layer adhesion.** PETG ships: its layer figures are family medians from MyTechFun's tests
   (mytechfun.com), used with his credit. His full results table covers the other families and is for his Patreon
   supporters. Install the dependencies with `python -m pip install -e ".[unlock]"`. The user gets the workbook from https://www.patreon.com/mytechfun and runs
   `layerwise materials import <workbook.xlsx>`. It stays on their machine. Never commit it or anything built from it. His table
   has no densities, so those come from makers' datasheets; `materials show` names each one.
3. **Datasheet figures**, for a family with no measured figures here (PLA, PLA-CF, PETG-CF, ABS, ASA, PC and PAHT-CF
   on Bambu Lab's sheets, PCTG on Essentium's, NYLON on Polymaker's PolyMide CoPA; the nylon figures are for dry
   plastic, and wet nylon is far softer and weaker). Stiffness and in-layer
   strength are the maker's sheet. A sheet's across-layer strength is for ideal coupons, so it is marked down by as
   much as PETG prints fall short of PETG's own sheet, and the layer shear ratio is PETG's: both assumptions, and
   `materials show` says so. The run log says when a case is on datasheet figures.

Do not compare a datasheet run with a measured one as if they were alike: `compare` warns when the two differ.
