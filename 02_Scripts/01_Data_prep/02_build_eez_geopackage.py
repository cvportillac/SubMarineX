#!/usr/bin/env python3
"""
SubMarineX - Data preparation step 2: 02_build_eez_geopackage.py

Merge the Exclusive Economic Zone (EEZ) shapefiles of Colombia, Ecuador,
Peru and Chile into a single GeoPackage, so the repository tracks one file
instead of dozens of shapefile components (.shp, .shx, .dbf, .prj, .cpg...).

Output layers
-------------
- eez_colombia, eez_ecuador, eez_peru, eez_chile : one layer per country
- eez_southeast_pacific                          : all countries combined,
                                                   with a `country` column

All layers are stored in WGS 84 (EPSG:4326) with valid MultiPolygon geometries.
Source data are kept complete (no clipping); filters such as "Pacific-only
Colombia" are applied later, in the figure scripts.

Requirements: geopandas >= 1.0, pyogrio, shapely >= 2.0
Run (from the repository root):
  python 02_Scripts/01_Data_prep/02_build_eez_geopackage.py --src <folder with the four EEZ shapefiles>
"""

from pathlib import Path

import geopandas as gpd
import pandas as pd
from pyogrio import list_layers
from shapely.geometry import GeometryCollection, MultiPolygon, Polygon
from shapely.validation import make_valid

# =============================================================================
# 0. CONFIGURATION
# =============================================================================
import argparse
_ap = argparse.ArgumentParser(description=__doc__.split("\n")[1] if __doc__ else None)
_ap.add_argument("--src", required=True, help="folder with EEZ_Colombia/, EEZ_Ecuador/, EEZ_Peru/, EEZ_Chile/ shapefiles")
_ap.add_argument("--out", default="03_Data/03_EEZ", help="output folder (default: 03_Data/03_EEZ)")
_args = _ap.parse_args()
SRC_DIR = Path(_args.src).expanduser()

# layer suffix : (country name stored in the data, source shapefile)
SOURCES = {
    "colombia": ("Colombia", SRC_DIR / "EEZ_Colombia/eez_colombia.shp"),
    "ecuador":  ("Ecuador",  SRC_DIR / "EEZ_Ecuador/eez_ecudor.shp"),
    "peru":     ("Peru",     SRC_DIR / "EEZ_Peru/eez_peru.shp"),
    "chile":    ("Chile",    SRC_DIR / "EEZ_Chile/eez_chile.shp"),
}

OUT_DIR = Path(_args.out)
OUT_GPKG = OUT_DIR / "eez_southeast_pacific.gpkg"
COMBINED_LAYER = "eez_southeast_pacific"
TARGET_CRS = "EPSG:4326"
EQUAL_AREA_CRS = "ESRI:54034"  # World Cylindrical Equal Area (area report only)


# =============================================================================
# 1. HELPERS
# =============================================================================
def to_multipolygon(geom):
    """Repair a geometry and return it as a MultiPolygon (or None if empty)."""
    if geom is None or geom.is_empty:
        return None
    if not geom.is_valid:
        geom = make_valid(geom)
    if isinstance(geom, Polygon):
        return MultiPolygon([geom])
    if isinstance(geom, MultiPolygon):
        return geom
    if isinstance(geom, GeometryCollection):  # make_valid may return mixed types
        polys = []
        for part in geom.geoms:
            if isinstance(part, Polygon):
                polys.append(part)
            elif isinstance(part, MultiPolygon):
                polys.extend(part.geoms)
        return MultiPolygon(polys) if polys else None
    return None  # lines/points are not EEZ polygons


def load_eez(country: str, path: Path) -> gpd.GeoDataFrame:
    """Read one EEZ shapefile, harmonise its CRS and geometries, tag it."""
    if not path.exists():
        raise FileNotFoundError(f"Shapefile not found: {path}")

    gdf = gpd.read_file(path)

    if gdf.crs is None:
        print(f"  [warning] {path.name} has no CRS; assuming {TARGET_CRS}")
        gdf = gdf.set_crs(TARGET_CRS)
    gdf = gdf.to_crs(TARGET_CRS)

    n_invalid = int((~gdf.is_valid).sum())
    gdf["geometry"] = gdf.geometry.apply(to_multipolygon)
    gdf = gdf[gdf.geometry.notna()].copy()

    gdf.insert(0, "country", country)
    gdf["source_file"] = path.name

    print(f"  {country:<9} {len(gdf):>3} feature(s), "
          f"{n_invalid} geometry(ies) repaired")
    return gdf


def area_km2(gdf: gpd.GeoDataFrame) -> float:
    return gdf.to_crs(EQUAL_AREA_CRS).geometry.area.sum() / 1e6


# =============================================================================
# 2. BUILD THE GEOPACKAGE
# =============================================================================
def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if OUT_GPKG.exists():          # rebuild from scratch, no stale layers
        OUT_GPKG.unlink()

    print("Reading shapefiles...")
    layers = {}
    for suffix, (country, path) in SOURCES.items():
        layers[f"eez_{suffix}"] = load_eez(country, path)

    print(f"\nWriting {OUT_GPKG.name}...")
    for name, gdf in layers.items():
        gdf.to_file(OUT_GPKG, layer=name, driver="GPKG")

    combined = gpd.GeoDataFrame(
        pd.concat(layers.values(), ignore_index=True), crs=TARGET_CRS
    )
    combined.to_file(OUT_GPKG, layer=COMBINED_LAYER, driver="GPKG")

    # -------------------------------------------------------------------------
    # 3. VERIFY
    # -------------------------------------------------------------------------
    print("\nLayers in the GeoPackage:")
    for name, geom_type in list_layers(OUT_GPKG):
        gdf = gpd.read_file(OUT_GPKG, layer=name)
        print(f"  {name:<24} {geom_type:<13} {len(gdf):>3} feature(s)  "
              f"{area_km2(gdf):>12,.0f} km²")

    size_mb = OUT_GPKG.stat().st_size / 1e6
    print(f"\nDone: {OUT_GPKG}  ({size_mb:.1f} MB)")
    if size_mb > 100:
        print("  [warning] File exceeds GitHub's 100 MB limit; use Git LFS.")


if __name__ == "__main__":
    main()