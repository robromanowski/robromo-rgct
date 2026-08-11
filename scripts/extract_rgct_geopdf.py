#!/usr/bin/env python3
"""Extract the 2016 RGCT conservation-population lines from the source GeoPDF.

The Appendix A maps in ``RGCT-Status-Assessment-2016.pdf`` are layered Esri
GeoPDF pages.  Their hillshade is raster imagery, but the red conservation-
population streams are vector paths in an optional-content layer named
``Conservation Population``.  Each main map also carries a geographic viewport
with NAD83 / UTM zone 13N control points.

This script deliberately extracts that vector layer instead of tracing pixels.
It clips ArcMap's sometimes off-frame paths, transforms them through the GeoPDF
control points, merges connected pieces, smooths the sub-pixel stair-stepping
introduced by the PDF export, and emits WGS84 GeoJSON.

Dependencies: PyMuPDF, pyproj, and Shapely.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Iterator, Sequence

try:
    import fitz  # PyMuPDF
    from pyproj import CRS, Transformer
    from shapely.geometry import GeometryCollection, LineString, MultiLineString, box
    from shapely.ops import linemerge, unary_union
except ImportError as exc:  # pragma: no cover - exercised only without dependencies
    raise SystemExit(
        "Missing dependency. Install PyMuPDF, pyproj, and Shapely, for example: "
        "python -m pip install PyMuPDF pyproj shapely"
    ) from exc


LAYER_NAME = "conservation population"
TARGET_CRS = CRS.from_epsg(4326)
FLOAT_PATTERN = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"


@dataclass(frozen=True)
class MapSpec:
    """Known Appendix A main-map page and its table-derived validation length."""

    pdf_page: int
    huc8: str
    basin: str
    expected_km: float


# PDF page numbers are physical PDF pages, not the report's printed page labels.
# The expected lengths sum the component-stream Km values in Appendix A.
MAP_SPECS: tuple[MapSpec, ...] = (
    MapSpec(23, "11080001", "Canadian Headwaters", 84.4),
    MapSpec(25, "11080002", "Cimarron", 47.5),
    MapSpec(27, "11080004", "Mora", 24.8),
    MapSpec(29, "13020101", "Upper Rio Grande (north)", 188.4),
    MapSpec(36, "13020101", "Upper Rio Grande (south)", 172.7),
    MapSpec(42, "13020102", "Rio Chama", 98.9),
    MapSpec(46, "13020201", "Rio Grande-Santa Fe", 12.7),
    MapSpec(48, "13020202", "Jemez", 33.5),
    MapSpec(50, "13020204", "Rio Puerco", 21.1),
    MapSpec(52, "13060001", "Pecos Headwaters", 58.9),
    MapSpec(56, "13060005", "Arroyo del Macho", 3.9),
    MapSpec(58, "13010001", "Rio Grande Headwaters", 7.2),
    MapSpec(60, "13010002", "Alamosa-Trinchera", 279.5),
    MapSpec(68, "13010003", "San Luis", 28.8),
    MapSpec(70, "13010004", "Saguache", 113.1),
    MapSpec(73, "13010005", "Conejos", 36.6),
)


class ExtractionError(RuntimeError):
    """Raised when the input is not the expected layered/georeferenced PDF."""


@dataclass(frozen=True)
class GeoViewport:
    """Transform from PyMuPDF page coordinates to the map's projected CRS."""

    page_rect: tuple[float, float, float, float]
    projected_crs: CRS
    projected_corners: dict[tuple[int, int], tuple[float, float]]
    to_wgs84: Transformer
    meters_per_point: float

    def page_to_projected(self, x: float, y: float) -> tuple[float, float]:
        """Bilinearly interpolate a page point through the GeoPDF controls."""

        left, top, right, bottom = self.page_rect
        u = (x - left) / (right - left)
        v = (y - top) / (bottom - top)
        p00 = self.projected_corners[(0, 0)]
        p10 = self.projected_corners[(1, 0)]
        p01 = self.projected_corners[(0, 1)]
        p11 = self.projected_corners[(1, 1)]
        east = (
            (1.0 - u) * (1.0 - v) * p00[0]
            + u * (1.0 - v) * p10[0]
            + (1.0 - u) * v * p01[0]
            + u * v * p11[0]
        )
        north = (
            (1.0 - u) * (1.0 - v) * p00[1]
            + u * (1.0 - v) * p10[1]
            + (1.0 - u) * v * p01[1]
            + u * v * p11[1]
        )
        return east, north


@dataclass(frozen=True)
class RawLine:
    """One visible path part extracted from an ArcMap drawing operation."""

    source_id: str
    drawing_seqno: int
    drawing_part: int
    geometry: LineString


@dataclass
class PageResult:
    spec: MapSpec
    viewport: GeoViewport
    raw_lines: list[RawLine]
    merged_lines: list[LineString]

    @property
    def raw_length_km(self) -> float:
        return sum(line.geometry.length for line in self.raw_lines) / 1000.0

    @property
    def merged_length_km(self) -> float:
        return sum(line.length for line in self.merged_lines) / 1000.0


def _numbers(value: str) -> list[float]:
    return [float(item) for item in re.findall(FLOAT_PATTERN, value)]


def _normalise_layer_name(value: str) -> str:
    # PyMuPDF exposes the trailing malformed UTF-16 NUL from this PDF as
    # surrogate characters.  Removing them yields the original OCG name.
    clean = "".join(ch for ch in value if not 0xD800 <= ord(ch) <= 0xDFFF)
    return clean.replace("\x00", "").strip().casefold()


def _extract_pdf_string(object_text: str, key: str) -> str:
    """Extract a simple parenthesized PDF string used by the WKT object."""

    marker = f"/{key} ("
    start = object_text.find(marker)
    if start < 0:
        raise ExtractionError(f"GeoPDF object is missing /{key}")
    start += len(marker)
    end = object_text.rfind(")")
    if end <= start:
        raise ExtractionError(f"Could not parse /{key} PDF string")
    return object_text[start:end]


def _main_viewport(document: fitz.Document, page: fitz.Page) -> GeoViewport:
    """Read the largest (main map, not locator inset) GeoPDF viewport."""

    value_type, value = document.xref_get_key(page.xref, "VP")
    if value_type != "array":
        raise ExtractionError(f"PDF page {page.number + 1} has no GeoPDF /VP array")

    matches = re.findall(
        r"/BBox\s*\[([^]]+)\]\s*/Measure\s+(\d+)\s+0\s+R", value
    )
    candidates: list[tuple[float, list[float], int]] = []
    for bbox_text, measure_text in matches:
        bounds = _numbers(bbox_text)
        if len(bounds) != 4:
            continue
        area = abs((bounds[2] - bounds[0]) * (bounds[3] - bounds[1]))
        candidates.append((area, bounds, int(measure_text)))
    if not candidates:
        raise ExtractionError(f"Could not parse a viewport on PDF page {page.number + 1}")

    _, pdf_bounds, measure_xref = max(candidates, key=lambda item: item[0])
    x0, y0, x1, y1 = pdf_bounds
    left, right = sorted((x0, x1))
    # PDF coordinates are bottom-up; PyMuPDF drawing coordinates are top-down.
    top = page.rect.height - max(y0, y1)
    bottom = page.rect.height - min(y0, y1)
    page_rect = (left, top, right, bottom)

    measure_object = document.xref_object(measure_xref, compressed=False)
    gpts_match = re.search(r"/GPTS\s*\[([^]]+)\]", measure_object, re.DOTALL)
    lpts_match = re.search(r"/LPTS\s*\[([^]]+)\]", measure_object, re.DOTALL)
    gcs_match = re.search(r"/GCS\s+(\d+)\s+0\s+R", measure_object)
    if not (gpts_match and lpts_match and gcs_match):
        raise ExtractionError(
            f"Incomplete GeoPDF measure dictionary on PDF page {page.number + 1}"
        )

    gpts = _numbers(gpts_match.group(1))
    lpts = _numbers(lpts_match.group(1))
    if len(gpts) != 8 or len(lpts) != 8:
        raise ExtractionError(
            f"Expected four GeoPDF control points on PDF page {page.number + 1}"
        )

    gcs_object = document.xref_object(int(gcs_match.group(1)), compressed=False)
    projected_crs = CRS.from_wkt(_extract_pdf_string(gcs_object, "WKT"))
    geographic_to_projected = Transformer.from_crs(
        projected_crs.geodetic_crs, projected_crs, always_xy=True
    )
    to_wgs84 = Transformer.from_crs(projected_crs, TARGET_CRS, always_xy=True)

    projected_corners: dict[tuple[int, int], tuple[float, float]] = {}
    for index in range(4):
        local_x, local_y = lpts[index * 2 : index * 2 + 2]
        latitude, longitude = gpts[index * 2 : index * 2 + 2]
        key = (int(round(local_x)), int(round(local_y)))
        if key not in {(0, 0), (1, 0), (0, 1), (1, 1)}:
            raise ExtractionError(
                f"Unexpected local GeoPDF control point {local_x, local_y} "
                f"on PDF page {page.number + 1}"
            )
        projected_corners[key] = geographic_to_projected.transform(longitude, latitude)
    if len(projected_corners) != 4:
        raise ExtractionError(
            f"GeoPDF controls are not four unique corners on page {page.number + 1}"
        )

    horizontal_m = (
        math.dist(projected_corners[(0, 0)], projected_corners[(1, 0)])
        + math.dist(projected_corners[(0, 1)], projected_corners[(1, 1)])
    ) / 2.0
    vertical_m = (
        math.dist(projected_corners[(0, 0)], projected_corners[(0, 1)])
        + math.dist(projected_corners[(1, 0)], projected_corners[(1, 1)])
    ) / 2.0
    meters_per_point = (
        horizontal_m / (right - left) + vertical_m / (bottom - top)
    ) / 2.0
    return GeoViewport(
        page_rect=page_rect,
        projected_crs=projected_crs,
        projected_corners=projected_corners,
        to_wgs84=to_wgs84,
        meters_per_point=meters_per_point,
    )


def _point_tuple(point: Any) -> tuple[float, float]:
    return float(point.x), float(point.y)


def _bezier_points(item: Sequence[Any], samples: int = 8) -> list[tuple[float, float]]:
    """Sample a cubic PDF path item; current red layers use straight lines."""

    p0, p1, p2, p3 = (_point_tuple(point) for point in item[1:5])
    points: list[tuple[float, float]] = []
    for step in range(samples + 1):
        t = step / samples
        one_minus_t = 1.0 - t
        x = (
            one_minus_t**3 * p0[0]
            + 3.0 * one_minus_t**2 * t * p1[0]
            + 3.0 * one_minus_t * t**2 * p2[0]
            + t**3 * p3[0]
        )
        y = (
            one_minus_t**3 * p0[1]
            + 3.0 * one_minus_t**2 * t * p1[1]
            + 3.0 * one_minus_t * t**2 * p2[1]
            + t**3 * p3[1]
        )
        points.append((x, y))
    return points


def _drawing_chains(items: Sequence[Sequence[Any]]) -> Iterator[list[tuple[float, float]]]:
    """Split a PDF drawing operation into continuous page-coordinate chains."""

    chain: list[tuple[float, float]] = []
    for item in items:
        if item[0] == "l":
            points = [_point_tuple(item[1]), _point_tuple(item[2])]
        elif item[0] == "c":
            points = _bezier_points(item)
        else:
            # Rectangle/fill operations are not conservation centerlines.
            continue

        if chain and math.dist(chain[-1], points[0]) > 1e-3:
            if len(chain) >= 2:
                yield chain
            chain = []
        if not chain:
            chain.append(points[0])
        chain.extend(points[1:])

    if len(chain) >= 2:
        yield chain


def _line_parts(geometry: Any) -> Iterator[LineString]:
    if isinstance(geometry, LineString):
        if not geometry.is_empty:
            yield geometry
    elif isinstance(geometry, (MultiLineString, GeometryCollection)):
        for part in geometry.geoms:
            yield from _line_parts(part)


def _dedupe_coordinates(
    coordinates: Iterable[tuple[float, float]], digits: int = 3
) -> list[tuple[float, float]]:
    """Round sub-centimetre transform noise while retaining map-scale detail."""

    output: list[tuple[float, float]] = []
    for x, y in coordinates:
        point = (round(float(x), digits), round(float(y), digits))
        if not output or point != output[-1]:
            output.append(point)
    return output


def _extract_page_lines(
    document: fitz.Document,
    spec: MapSpec,
    min_length_m: float,
) -> tuple[GeoViewport, list[RawLine]]:
    page = document[spec.pdf_page - 1]
    if spec.huc8 not in page.get_text("text"):
        raise ExtractionError(
            f"PDF page {spec.pdf_page} does not contain expected HUC8 {spec.huc8}; "
            "this may not be the 2016 RGCT assessment"
        )
    viewport = _main_viewport(document, page)
    clip_box = box(*viewport.page_rect)

    # bboxlog entries and drawing seqnos share the same display-list index.
    # Unlike get_drawings() alone, bboxlog retains the ArcMap OCG layer name,
    # which precisely excludes the red legend sample and locator-map artwork.
    bboxlog = page.get_bboxlog(layers=True)
    raw_parts: list[tuple[int, int, LineString]] = []
    saw_layer = False
    for drawing in page.get_drawings():
        seqno = int(drawing.get("seqno", -1))
        if not 0 <= seqno < len(bboxlog):
            continue
        layer = _normalise_layer_name(bboxlog[seqno][2])
        if layer != LAYER_NAME:
            continue
        saw_layer = True

        # The layer name is authoritative; the color check additionally guards
        # against a malformed document whose symbology no longer represents the
        # red conservation lines.
        color = drawing.get("color")
        is_red_stroke = (
            drawing.get("type") == "s"
            and color is not None
            and color[0] >= 0.85
            and color[1] <= 0.08
            and color[2] <= 0.08
        )
        if not is_red_stroke:
            continue

        part_number = 0
        for chain in _drawing_chains(drawing["items"]):
            page_line = LineString(chain)
            clipped = page_line.intersection(clip_box)
            for visible_part in _line_parts(clipped):
                projected_coordinates = _dedupe_coordinates(
                    viewport.page_to_projected(x, y) for x, y in visible_part.coords
                )
                if len(projected_coordinates) < 2:
                    continue
                projected_line = LineString(projected_coordinates)
                if projected_line.length >= min_length_m:
                    raw_parts.append((seqno, part_number, projected_line))
                    part_number += 1

    if not saw_layer:
        raise ExtractionError(
            f"PDF page {spec.pdf_page} has no visible '{LAYER_NAME}' OCG paths"
        )
    if not raw_parts:
        raise ExtractionError(
            f"No red conservation paths survived clipping on page {spec.pdf_page}"
        )

    raw_parts.sort(
        key=lambda item: (
            item[0],
            item[1],
            tuple(round(value, 3) for value in item[2].bounds),
        )
    )
    lines = [
        RawLine(
            source_id=f"p{spec.pdf_page:03d}-raw-{index:04d}",
            drawing_seqno=seqno,
            drawing_part=part,
            geometry=geometry,
        )
        for index, (seqno, part, geometry) in enumerate(raw_parts, start=1)
    ]
    return viewport, lines


def _canonical_line(line: LineString) -> LineString:
    coordinates = list(line.coords)
    if tuple(coordinates[-1]) < tuple(coordinates[0]):
        coordinates.reverse()
    return LineString(coordinates)


def _merge_and_simplify(
    raw_lines: Sequence[RawLine], simplify_m: float, min_length_m: float
) -> list[LineString]:
    """Dissolve exact overlaps, merge touching paths, then smooth PDF steps."""

    network = unary_union([line.geometry for line in raw_lines])
    if isinstance(network, LineString):
        merged_geometry: Any = network
    else:
        try:
            merged_geometry = linemerge(network)
        except ValueError:
            # A GeometryCollection can include collapsed points.  Keep only its
            # line members before trying the merge again.
            merged_geometry = linemerge(list(_line_parts(network)))

    merged: list[LineString] = []
    for line in _line_parts(merged_geometry):
        simplified = line.simplify(simplify_m, preserve_topology=False)
        if simplified.length < min_length_m or len(simplified.coords) < 2:
            continue
        merged.append(_canonical_line(simplified))

    merged.sort(
        key=lambda line: (
            tuple(round(value, 3) for value in line.bounds),
            tuple(round(value, 3) for value in line.coords[0]),
            tuple(round(value, 3) for value in line.coords[-1]),
            len(line.coords),
        )
    )
    return merged


def _rounded(value: float, digits: int) -> float:
    result = round(float(value), digits)
    return 0.0 if result == 0 else result


def _wgs84_coordinates(
    line: LineString, viewport: GeoViewport, precision: int
) -> list[list[float]]:
    coordinates: list[list[float]] = []
    for east, north in line.coords:
        longitude, latitude = viewport.to_wgs84.transform(east, north)
        point = [_rounded(longitude, precision), _rounded(latitude, precision)]
        if not coordinates or point != coordinates[-1]:
            coordinates.append(point)
    return coordinates


def _feature(
    *,
    feature_id: str,
    stage: str,
    spec: MapSpec,
    line: LineString,
    viewport: GeoViewport,
    coordinate_precision: int,
    extra_properties: dict[str, Any] | None = None,
) -> dict[str, Any]:
    properties: dict[str, Any] = {
        "basin": spec.basin,
        "huc8": spec.huc8,
        "length_km": round(line.length / 1000.0, 6),
        "pdf_page": spec.pdf_page,
        "stage": stage,
    }
    if extra_properties:
        properties.update(extra_properties)
    return {
        "type": "Feature",
        "id": feature_id,
        "properties": properties,
        "geometry": {
            "type": "LineString",
            "coordinates": _wgs84_coordinates(line, viewport, coordinate_precision),
        },
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def extract(
    pdf_path: Path,
    *,
    include_raw: bool,
    simplify_points: float,
    min_length_m: float,
    coordinate_precision: int,
) -> tuple[dict[str, Any], list[PageResult]]:
    """Extract the known Appendix A maps and return GeoJSON plus diagnostics."""

    document = fitz.open(pdf_path)
    try:
        if document.page_count < max(spec.pdf_page for spec in MAP_SPECS):
            raise ExtractionError(
                f"Expected at least {max(spec.pdf_page for spec in MAP_SPECS)} pages; "
                f"input has {document.page_count}"
            )

        results: list[PageResult] = []
        features: list[dict[str, Any]] = []
        for spec in MAP_SPECS:
            viewport, raw_lines = _extract_page_lines(document, spec, min_length_m)
            simplify_m = simplify_points * viewport.meters_per_point
            merged_lines = _merge_and_simplify(raw_lines, simplify_m, min_length_m)
            result = PageResult(spec, viewport, raw_lines, merged_lines)
            results.append(result)

            if include_raw:
                for raw in raw_lines:
                    features.append(
                        _feature(
                            feature_id=raw.source_id,
                            stage="raw",
                            spec=spec,
                            line=raw.geometry,
                            viewport=viewport,
                            coordinate_precision=coordinate_precision,
                            extra_properties={
                                "source_drawing_part": raw.drawing_part,
                                "source_drawing_seqno": raw.drawing_seqno,
                            },
                        )
                    )

            for index, line in enumerate(merged_lines, start=1):
                features.append(
                    _feature(
                        feature_id=f"p{spec.pdf_page:03d}-merged-{index:04d}",
                        stage="merged",
                        spec=spec,
                        line=line,
                        viewport=viewport,
                        coordinate_precision=coordinate_precision,
                        extra_properties={
                            "simplify_m": round(simplify_m, 3),
                            "simplify_points": simplify_points,
                        },
                    )
                )
    finally:
        document.close()

    stage_rank = {"raw": 0, "merged": 1}
    features.sort(
        key=lambda feature: (
            feature["properties"]["pdf_page"],
            stage_rank[feature["properties"]["stage"]],
            feature["id"],
        )
    )
    all_coordinates = [
        coordinate
        for feature in features
        for coordinate in feature["geometry"]["coordinates"]
    ]
    overall_bbox = (
        [
            min(point[0] for point in all_coordinates),
            min(point[1] for point in all_coordinates),
            max(point[0] for point in all_coordinates),
            max(point[1] for point in all_coordinates),
        ]
        if all_coordinates
        else None
    )

    maps = [
        {
            "basin": result.spec.basin,
            "expected_km": result.spec.expected_km,
            "extracted_km": round(result.merged_length_km, 3),
            "huc8": result.spec.huc8,
            "length_recovery_pct": round(
                100.0 * result.merged_length_km / result.spec.expected_km, 2
            ),
            "merged_feature_count": len(result.merged_lines),
            "pdf_page": result.spec.pdf_page,
            "raw_feature_count": len(result.raw_lines),
        }
        for result in results
    ]
    geojson: dict[str, Any] = {
        "type": "FeatureCollection",
        "name": "rgct_2016_conservation_population_geopdf",
        "source_pdf": pdf_path.name,
        "source_pdf_sha256": _sha256(pdf_path),
        "target_crs": "EPSG:4326",
        "extraction": {
            "include_raw": include_raw,
            "layer": "Conservation Population",
            "simplify_points": simplify_points,
        },
        "summary": {
            "expected_km": round(sum(spec.expected_km for spec in MAP_SPECS), 3),
            "extracted_km": round(sum(result.merged_length_km for result in results), 3),
            "map_count": len(results),
            "merged_feature_count": sum(len(result.merged_lines) for result in results),
            "raw_feature_count": sum(len(result.raw_lines) for result in results),
        },
        "maps": maps,
        "features": features,
    }
    if overall_bbox is not None:
        geojson["bbox"] = overall_bbox
    return geojson, results


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Extract the red Conservation Population vector layer from the 16 "
            "georeferenced Appendix A maps in the 2016 RGCT status assessment."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog=(
            "Example: python scripts/extract_rgct_geopdf.py "
            "RGCT-Status-Assessment-2016.pdf rgct_traces.geojson"
        ),
    )
    parser.add_argument("pdf", type=Path, help="path to RGCT-Status-Assessment-2016.pdf")
    parser.add_argument("output", type=Path, help="GeoJSON output path")
    parser.add_argument(
        "--include-raw",
        action="store_true",
        help="also emit clipped, unsimplified source path parts (stage=raw)",
    )
    parser.add_argument(
        "--simplify-points",
        type=float,
        default=0.24,
        help=(
            "Douglas-Peucker tolerance in PDF points, converted per map to metres; "
            "0.24 matches the ArcMap export's vertex quantization"
        ),
    )
    parser.add_argument(
        "--min-length-m",
        type=float,
        default=1.0,
        help="discard collapsed line fragments shorter than this many metres",
    )
    parser.add_argument(
        "--coordinate-precision",
        type=int,
        default=6,
        help="decimal places retained in WGS84 output coordinates",
    )
    parser.add_argument(
        "--force", action="store_true", help="overwrite an existing output file"
    )
    parser.add_argument("--quiet", action="store_true", help="suppress validation summary")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if not args.pdf.is_file():
        raise SystemExit(f"Input PDF does not exist: {args.pdf}")
    if args.output.exists() and not args.force:
        raise SystemExit(f"Output already exists (use --force): {args.output}")
    if args.simplify_points < 0:
        raise SystemExit("--simplify-points must be non-negative")
    if args.min_length_m < 0:
        raise SystemExit("--min-length-m must be non-negative")
    if not 0 <= args.coordinate_precision <= 15:
        raise SystemExit("--coordinate-precision must be between 0 and 15")

    try:
        geojson, results = extract(
            args.pdf.resolve(),
            include_raw=args.include_raw,
            simplify_points=args.simplify_points,
            min_length_m=args.min_length_m,
            coordinate_precision=args.coordinate_precision,
        )
    except (ExtractionError, fitz.FileDataError, ValueError) as exc:
        raise SystemExit(f"Extraction failed: {exc}") from exc

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="\n") as destination:
        json.dump(
            geojson,
            destination,
            ensure_ascii=False,
            allow_nan=False,
            indent=2,
            sort_keys=True,
        )
        destination.write("\n")

    if not args.quiet:
        for result in results:
            recovery = 100.0 * result.merged_length_km / result.spec.expected_km
            print(
                f"p{result.spec.pdf_page:02d} {result.spec.huc8} "
                f"raw={len(result.raw_lines):3d} merged={len(result.merged_lines):3d} "
                f"length={result.merged_length_km:7.2f} km "
                f"expected={result.spec.expected_km:6.1f} km ({recovery:5.1f}%)"
            )
        total_extracted = sum(result.merged_length_km for result in results)
        total_expected = sum(result.spec.expected_km for result in results)
        print(
            f"TOTAL maps={len(results)} "
            f"raw={sum(len(result.raw_lines) for result in results)} "
            f"merged={sum(len(result.merged_lines) for result in results)} "
            f"length={total_extracted:.2f} km expected={total_expected:.1f} km "
            f"({100.0 * total_extracted / total_expected:.1f}%)"
        )
        print(f"Wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
