#!/usr/bin/env python3
"""Assign GeoPDF-extracted 2016 RGCT lines to conservation-population IDs.

This is deliberately an attribution/validation stage, separate from
``extract_rgct_geopdf.py``.  It combines three independent pieces of evidence:

* the CP labels georeferenced directly from the Appendix A GeoPDF maps;
* the existing attributed legacy portfolio geometries as spatial seeds; and
* each population's expected occupied kilometres from ``index.html``.

An optional Hanks/FishID audit report can add conservative whole-line anchors
and orientation-aware partial intervals.  Those constraints affect attribution
only: every output coordinate still comes from the 2016 GeoPDF red vectors.

The output always contains one feature per catalogued CPID and carries every
input ``stage=merged`` line exactly once (as deterministic pieces where a
high-evidence boundary cuts a merged line). Where evidence does not support a
unique boundary, the primary CPID remains explicit and alternatives are stored
separately in ``alternative_cpids`` with an ambiguity note.

Dependencies are the same as the extractor: PyMuPDF, pyproj, and Shapely.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import fitz
from pyproj import Transformer
from shapely.geometry import LineString, Point, shape
from shapely.ops import transform

# Reuse the extractor's authoritative page list and GeoPDF transform.  Keeping
# this import local to scripts/ also prevents two subtly different map models.
from extract_rgct_geopdf import MAP_SPECS, ExtractionError, _main_viewport


WORKING_EPSG = 26913  # NAD83 / UTM zone 13N, the maps' native metre CRS.
TO_WORKING = Transformer.from_crs(4326, WORKING_EPSG, always_xy=True)
TOPOLOGY_GAP_TOLERANCE_M = 100.0
LENGTH_WEIGHT = 100.0
BOUNDARY_WEIGHT = 8.0
COMPONENT_MATCH_TOLERANCE = 0.15
SAMPLE_STEP_M = 400.0
MAX_BOUNDARY_PASSES = 2000


@dataclass(frozen=True)
class Population:
    cpid: str
    huc8: str
    expected_km: float
    stream_names: tuple[str, ...]


@dataclass
class Segment:
    source_id: str
    pdf_page: int
    huc8: str
    feature: dict[str, Any]
    projected: LineString
    length_km: float
    parent_source_id: str = ""
    source_start_fraction: float = 0.0
    source_end_fraction: float = 1.0
    assignment: str = ""
    is_anchor: bool = False


def _balanced_objects(text: str, marker: str) -> list[str]:
    """Return JS object literals beginning with marker, respecting strings."""

    output: list[str] = []
    offset = 0
    while True:
        start = text.find(marker, offset)
        if start < 0:
            return output
        depth = 0
        quoted = False
        escaped = False
        for index in range(start, len(text)):
            char = text[index]
            if quoted:
                if escaped:
                    escaped = False
                elif char == "\\":
                    escaped = True
                elif char == '"':
                    quoted = False
                continue
            if char == '"':
                quoted = True
            elif char == "{":
                depth += 1
            elif char == "}":
                depth -= 1
                if depth == 0:
                    output.append(text[start : index + 1])
                    offset = index + 1
                    break
        else:
            raise ValueError(f"Unclosed JavaScript object beginning at byte {start}")


def read_populations(index_path: Path) -> dict[str, Population]:
    """Parse the compact population catalog embedded in index.html."""

    source = index_path.read_text(encoding="utf-8")
    begin = source.find("const P = [")
    if begin < 0:
        raise ValueError(f"Could not find 'const P' in {index_path}")
    end = source.find("\n];", begin)
    if end < 0:
        raise ValueError(f"Could not find the end of 'const P' in {index_path}")

    populations: dict[str, Population] = {}
    for object_text in _balanced_objects(source[begin:end], "{id:"):
        id_match = re.search(r'id:"(\d{8}cp\d{3})"', object_text)
        if not id_match:
            continue
        cpid = id_match.group(1)
        streams_at = object_text.rfind(",s:")
        if streams_at < 0:
            raise ValueError(f"Population {cpid} has no stream array")
        streams = json.loads(object_text[streams_at + 3 : -1])
        expected_km = round(sum(float(row[2]) for row in streams), 6)
        populations[cpid] = Population(
            cpid=cpid,
            huc8=cpid[:8],
            expected_km=expected_km,
            stream_names=tuple(str(row[0]) for row in streams),
        )

    if len(populations) != 129:
        raise ValueError(
            f"Expected 129 populations in {index_path}; parsed {len(populations)}"
        )
    if abs(sum(pop.expected_km for pop in populations.values()) - 1212.0) > 0.01:
        raise ValueError("Population lengths no longer total the Appendix A 1212.0 km")
    return populations


def read_portfolio(path: Path) -> dict[str, Any]:
    """Read ``window.RGCT_PORTFOLIO=...`` and project its CPID seed geometry."""

    source = path.read_text(encoding="utf-8")
    begin, end = source.find("{"), source.rfind("}")
    if begin < 0 or end < begin:
        raise ValueError(f"Could not parse feature collection in {path}")
    collection = json.loads(source[begin : end + 1])
    seeds: dict[str, Any] = {}
    for feature in collection.get("features", []):
        cpid = feature.get("properties", {}).get("cpid")
        if cpid:
            seeds[cpid] = transform(TO_WORKING.transform, shape(feature["geometry"]))
    return seeds


def read_segments(path: Path) -> tuple[dict[str, Any], list[Segment]]:
    collection = json.loads(path.read_text(encoding="utf-8"))
    segments: list[Segment] = []
    seen: set[str] = set()
    for feature in collection.get("features", []):
        properties = feature.get("properties", {})
        if properties.get("stage") != "merged":
            continue
        source_id = str(feature.get("id", ""))
        if not source_id or source_id in seen:
            raise ValueError(f"Missing or duplicate extracted feature id: {source_id!r}")
        seen.add(source_id)
        geometry = shape(feature["geometry"])
        if geometry.geom_type != "LineString" or geometry.is_empty:
            raise ValueError(f"{source_id} is not a non-empty LineString")
        projected = transform(TO_WORKING.transform, geometry)
        segments.append(
            Segment(
                source_id=source_id,
                pdf_page=int(properties["pdf_page"]),
                huc8=str(properties["huc8"]),
                feature=feature,
                projected=projected,
                length_km=projected.length / 1000.0,
                parent_source_id=source_id,
            )
        )
    if not segments:
        raise ValueError(f"No stage=merged lines in {path}")
    segments.sort(key=lambda item: (item.pdf_page, item.source_id))
    return collection, segments


def read_strong_constraints(
    path: Path,
    segments: list[Segment],
    populations: dict[str, Population],
) -> dict[str, dict[str, Any]]:
    """Validate analysis-only Hanks/FishID constraints for whole PDF segments."""

    report = json.loads(path.read_text(encoding="utf-8"))
    values = report.get("strong_red_segment_constraints")
    if not isinstance(values, list):
        raise ValueError(
            f"{path} has no strong_red_segment_constraints array"
        )
    segment_by_id = {segment.source_id: segment for segment in segments}
    constraints: dict[str, dict[str, Any]] = {}
    for value in values:
        if not isinstance(value, dict):
            raise ValueError(f"Invalid strong segment constraint in {path}")
        source_id = str(value.get("source_id", ""))
        cpid = str(value.get("target_cpid", ""))
        fishid = str(value.get("target_fishid", ""))
        if source_id not in segment_by_id or source_id in constraints:
            raise ValueError(f"Unknown or duplicate constrained source id: {source_id}")
        if cpid not in populations or not re.fullmatch(r"\d{8}cd\d{3}", fishid):
            raise ValueError(f"Invalid CPID/FishID constraint for {source_id}")
        segment = segment_by_id[source_id]
        if (
            int(value.get("pdf_page", -1)) != segment.pdf_page
            or str(value.get("huc8", "")) != segment.huc8
            or populations[cpid].huc8 != segment.huc8
        ):
            raise ValueError(f"Page/HUC mismatch in constraint for {source_id}")
        red_km = float(value.get("red_km", -1.0))
        if abs(red_km - segment.length_km) > max(0.01, 0.005 * segment.length_km):
            raise ValueError(f"Length mismatch in constraint for {source_id}")
        within = float(value.get("within_legacy_route_50m_fraction", 0.0))
        winner = float(value.get("nearest_route_winner_fraction", 0.0))
        if within < 0.9 or winner < 0.9:
            raise ValueError(f"Weak constraint was presented as strong: {source_id}")
        unique = float(value.get("unique_route_50m_fraction", 0.0))
        # Overlap and nearest-winner scores alone can still occur where two old
        # routes coincide.  Such segments remain soft evidence, never hard seeds.
        if unique < 0.9:
            continue
        constraints[source_id] = {
            "constraint_kind": "whole_segment",
            "target_cpid": cpid,
            "target_fishid": fishid,
            "within_legacy_route_50m_fraction": within,
            "nearest_route_winner_fraction": winner,
            "unique_route_50m_fraction": unique,
        }
    return constraints


def _slice_segment(
    parent: Segment,
    start_fraction: float,
    end_fraction: float,
    piece_index: int,
) -> Segment:
    """Cut a source line by projected length while retaining its PDF vertices."""

    projected_coordinates = list(parent.projected.coords)
    geographic_coordinates = [
        tuple(map(float, coordinate))
        for coordinate in parent.feature["geometry"]["coordinates"]
    ]
    if len(projected_coordinates) != len(geographic_coordinates):
        raise ValueError(f"Coordinate mismatch in {parent.source_id}")

    cumulative = [0.0]
    for first, second in zip(projected_coordinates, projected_coordinates[1:]):
        cumulative.append(
            cumulative[-1] + Point(first).distance(Point(second))
        )
    total = cumulative[-1]
    start_distance = start_fraction * total
    end_distance = end_fraction * total

    def at_distance(distance: float) -> tuple[tuple[float, float], tuple[float, float]]:
        if distance <= 0.0:
            return projected_coordinates[0], geographic_coordinates[0]
        if distance >= total:
            return projected_coordinates[-1], geographic_coordinates[-1]
        for index in range(1, len(cumulative)):
            if cumulative[index] + 1e-9 < distance:
                continue
            span = cumulative[index] - cumulative[index - 1]
            ratio = 0.0 if span == 0.0 else (distance - cumulative[index - 1]) / span
            projected = tuple(
                projected_coordinates[index - 1][axis]
                + ratio
                * (
                    projected_coordinates[index][axis]
                    - projected_coordinates[index - 1][axis]
                )
                for axis in (0, 1)
            )
            geographic = tuple(
                geographic_coordinates[index - 1][axis]
                + ratio
                * (
                    geographic_coordinates[index][axis]
                    - geographic_coordinates[index - 1][axis]
                )
                for axis in (0, 1)
            )
            return projected, geographic
        raise AssertionError("Distance interpolation fell off the source line")

    projected_start, geographic_start = at_distance(start_distance)
    projected_end, geographic_end = at_distance(end_distance)
    projected_piece = [projected_start]
    geographic_piece = [geographic_start]
    for index in range(1, len(cumulative) - 1):
        if start_distance < cumulative[index] < end_distance:
            projected_piece.append(projected_coordinates[index])
            geographic_piece.append(geographic_coordinates[index])
    projected_piece.append(projected_end)
    geographic_piece.append(geographic_end)

    # Collapse only exact duplicate vertices; never simplify a constrained cut.
    cleaned_projected = [projected_piece[0]]
    cleaned_geographic = [geographic_piece[0]]
    for projected, geographic in zip(projected_piece[1:], geographic_piece[1:]):
        if projected != cleaned_projected[-1]:
            cleaned_projected.append(projected)
            cleaned_geographic.append(geographic)
    if len(cleaned_projected) < 2:
        raise ValueError(f"Partial constraint collapsed {parent.source_id}")

    piece_id = f"{parent.source_id}#part{piece_index:02d}"
    properties = dict(parent.feature.get("properties", {}))
    properties.update(
        {
            "parent_source_id": parent.source_id,
            "source_start_fraction": round(start_fraction, 9),
            "source_end_fraction": round(end_fraction, 9),
        }
    )
    feature = {
        **parent.feature,
        "id": piece_id,
        "properties": properties,
        "geometry": {
            "type": "LineString",
            "coordinates": [list(coordinate) for coordinate in cleaned_geographic],
        },
    }
    projected = LineString(cleaned_projected)
    return Segment(
        source_id=piece_id,
        pdf_page=parent.pdf_page,
        huc8=parent.huc8,
        feature=feature,
        projected=projected,
        length_km=projected.length / 1000.0,
        parent_source_id=parent.source_id,
        source_start_fraction=start_fraction,
        source_end_fraction=end_fraction,
    )


def apply_partial_constraints(
    path: Path,
    segments: list[Segment],
    populations: dict[str, Population],
    whole_constraints: dict[str, dict[str, Any]],
) -> tuple[list[Segment], dict[str, dict[str, Any]]]:
    """Partition mixed source lines at high-evidence route interval boundaries."""

    report = json.loads(path.read_text(encoding="utf-8"))
    values = report.get("strong_partial_red_segment_constraints", [])
    if not isinstance(values, list):
        raise ValueError(
            f"{path} strong_partial_red_segment_constraints is not an array"
        )
    parent_by_id = {segment.source_id: segment for segment in segments}
    intervals_by_parent: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for value in values:
        if not isinstance(value, dict):
            raise ValueError(f"Invalid partial segment constraint in {path}")
        source_id = str(value.get("source_id", ""))
        cpid = str(value.get("target_cpid", ""))
        fishid = str(value.get("target_fishid", ""))
        parent = parent_by_id.get(source_id)
        if parent is None or cpid not in populations:
            raise ValueError(f"Unknown partial constraint target: {source_id}/{cpid}")
        if (
            int(value.get("pdf_page", -1)) != parent.pdf_page
            or str(value.get("huc8", "")) != parent.huc8
            or populations[cpid].huc8 != parent.huc8
            or not re.fullmatch(r"\d{8}cd\d{3}", fishid)
        ):
            raise ValueError(f"Page/HUC/FishID mismatch for partial {source_id}")
        start = float(value.get("start_fraction", -1.0))
        end = float(value.get("end_fraction", -1.0))
        if not 0.0 <= start < end <= 1.0:
            raise ValueError(f"Invalid partial interval for {source_id}: {start}-{end}")
        if (
            str(value.get("orientation", ""))
            != "fraction along stored PDF LineString coordinates"
            or int(value.get("sample_count", 0)) < 3
            or float(value.get("max_legacy_distance_m", math.inf)) > 50.0
            or float(value.get("boundary_resolution_m", math.inf)) > 50.0
        ):
            raise ValueError(f"Weak or unoriented partial constraint for {source_id}")
        interval = {
            "constraint_kind": "partial_segment",
            "parent_source_id": source_id,
            "target_cpid": cpid,
            "target_fishid": fishid,
            "source_start_fraction": start,
            "source_end_fraction": end,
            "mean_legacy_distance_m": float(value["mean_legacy_distance_m"]),
            "max_legacy_distance_m": float(value["max_legacy_distance_m"]),
            "boundary_resolution_m": float(value["boundary_resolution_m"]),
        }
        approximate_km = float(value.get("approx_red_km", -1.0))
        interval_km = (end - start) * parent.length_km
        allowed_error_km = max(
            0.01, 2.0 * interval["boundary_resolution_m"] / 1000.0
        )
        if abs(approximate_km - interval_km) > allowed_error_km:
            raise ValueError(f"Partial length mismatch for {source_id}")
        intervals_by_parent[source_id].append(interval)

    combined_constraints = dict(whole_constraints)
    pieces: list[Segment] = []
    for parent in segments:
        intervals = sorted(
            intervals_by_parent.get(parent.source_id, []),
            key=lambda value: (
                value["source_start_fraction"],
                value["source_end_fraction"],
                value["target_cpid"],
                value["target_fishid"],
            ),
        )
        if not intervals:
            pieces.append(parent)
            continue
        if parent.source_id in whole_constraints:
            raise ValueError(
                f"Source has both whole and partial constraints: {parent.source_id}"
            )
        for previous, current in zip(intervals, intervals[1:]):
            if (
                previous["source_end_fraction"]
                > current["source_start_fraction"] + 1e-9
            ):
                raise ValueError(f"Overlapping partial constraints: {parent.source_id}")
        boundaries = sorted(
            {
                0.0,
                1.0,
                *(
                    value
                    for interval in intervals
                    for value in (
                        interval["source_start_fraction"],
                        interval["source_end_fraction"],
                    )
                ),
            }
        )
        parent_pieces: list[Segment] = []
        for piece_index, (start, end) in enumerate(
            zip(boundaries, boundaries[1:]), start=1
        ):
            if end - start <= 1e-12:
                continue
            piece = _slice_segment(parent, start, end, piece_index)
            parent_pieces.append(piece)
            midpoint = (start + end) / 2.0
            matching = [
                interval
                for interval in intervals
                if interval["source_start_fraction"] - 1e-12
                <= midpoint
                <= interval["source_end_fraction"] + 1e-12
            ]
            if len(matching) > 1:
                raise ValueError(f"Ambiguous partial constraint: {piece.source_id}")
            if matching:
                combined_constraints[piece.source_id] = matching[0]
        recovered_km = sum(piece.length_km for piece in parent_pieces)
        if abs(recovered_km - parent.length_km) > 1e-9:
            raise AssertionError(f"Partial pieces do not cover {parent.source_id}")
        pieces.extend(parent_pieces)

    pieces.sort(key=lambda item: (item.pdf_page, item.source_id))
    return pieces, combined_constraints


def read_pdf_labels(pdf_path: Path) -> dict[tuple[int, str], list[LineString]]:
    """Georeference each CP word's actual baseline, not its rotated bbox center."""

    labels: dict[tuple[int, str], list[LineString]] = defaultdict(list)
    document = fitz.open(pdf_path)
    try:
        for spec in MAP_SPECS:
            page = document[spec.pdf_page - 1]
            viewport = _main_viewport(document, page)
            for block in page.get_text("dict").get("blocks", []):
                for line in block.get("lines", []):
                    text = "".join(span["text"] for span in line.get("spans", [])).strip()
                    if not re.fullmatch(r"cp\d{3}", text, re.IGNORECASE):
                        continue
                    span = line["spans"][0]
                    origin_x, origin_y = span["origin"]
                    direction_x, direction_y = line.get("dir", (1.0, 0.0))
                    # The PDF font is embedded, so its metrics are not portable.
                    # This measured approximation spans the rendered five-char word
                    # and is much more faithful for rotated labels than bbox centers.
                    advance = float(span.get("size", 10.0)) * 2.88
                    end_x = origin_x + direction_x * advance
                    end_y = origin_y + direction_y * advance
                    start_m = viewport.page_to_projected(origin_x, origin_y)
                    end_m = viewport.page_to_projected(end_x, end_y)
                    cpid = spec.huc8 + text.casefold()
                    labels[(spec.pdf_page, cpid)].append(LineString([start_m, end_m]))
    finally:
        document.close()
    return labels


def _sample_points(line: LineString) -> list[Point]:
    count = max(1, int(math.ceil(line.length / SAMPLE_STEP_M)))
    return [line.interpolate(index / count, normalized=True) for index in range(count + 1)]


def _directed_mean_distance(line: LineString, seed: Any) -> float:
    points = _sample_points(line)
    return sum(point.distance(seed) for point in points) / len(points)


def _spatial_cost(
    segment: Segment,
    cpid: str,
    portfolio: dict[str, Any],
    labels: dict[tuple[int, str], list[LineString]],
) -> float:
    """Dimensionless lower-is-better evidence cost for one line/CPID pair."""

    label_lines = labels.get((segment.pdf_page, cpid), [])
    label_distance = min(
        (segment.projected.distance(label) for label in label_lines), default=math.inf
    )
    legacy = portfolio.get(cpid)
    if legacy is not None:
        legacy_distance = _directed_mean_distance(segment.projected, legacy)
        cost = min(legacy_distance / 450.0, 80.0)
        if math.isfinite(label_distance):
            cost += min(label_distance / 8000.0, 4.0)
        return cost
    if math.isfinite(label_distance):
        return min(label_distance / 1200.0, 80.0) + 2.0
    # The one known case is 2016 cp019 on page 60: it has no printed label but
    # does have an exact legacy route seed, so this branch should remain unused.
    return 1000.0


def _length_penalty(length_km: float, target_km: float) -> float:
    return LENGTH_WEIGHT * (length_km - target_km) ** 2 / max(1.0, target_km)


def _candidate_pages(
    populations: dict[str, Population], labels: dict[tuple[int, str], list[LineString]]
) -> dict[int, list[str]]:
    by_huc: dict[str, list[int]] = defaultdict(list)
    for spec in MAP_SPECS:
        by_huc[spec.huc8].append(spec.pdf_page)
    output: dict[int, list[str]] = {}
    for spec in MAP_SPECS:
        all_huc = sorted(pid for pid, pop in populations.items() if pop.huc8 == spec.huc8)
        if len(by_huc[spec.huc8]) == 1:
            output[spec.pdf_page] = all_huc
        else:
            labelled = sorted(
                pid for page, pid in labels if page == spec.pdf_page and pid in populations
            )
            output[spec.pdf_page] = labelled
    assigned = [pid for values in output.values() for pid in values]
    if len(assigned) != len(populations) or set(assigned) != set(populations):
        missing = sorted(set(populations) - set(assigned))
        duplicate = sorted(pid for pid in set(assigned) if assigned.count(pid) > 1)
        raise ValueError(f"Page/CPID mapping failed; missing={missing}, duplicate={duplicate}")
    return output


def _topology_graph(
    segments: list[Segment], tolerance_m: float = TOPOLOGY_GAP_TOLERANCE_M
) -> dict[str, list[tuple[str, float]]]:
    """Connect extracted paths at endpoints and T-junctions, including small gaps.

    Distance between arbitrary line interiors is intentionally not sufficient:
    nearby parallel streams are not a connection.  An endpoint must touch or
    approach the other line, which also handles paths interrupted by map symbols.
    """

    neighbors: dict[str, list[tuple[str, float]]] = {
        segment.source_id: [] for segment in segments
    }
    endpoints = {
        segment.source_id: (
            Point(segment.projected.coords[0]),
            Point(segment.projected.coords[-1]),
        )
        for segment in segments
    }
    for first_index, first in enumerate(segments):
        for second in segments[:first_index]:
            gap = min(
                *(
                    point.distance(second.projected)
                    for point in endpoints[first.source_id]
                ),
                *(
                    point.distance(first.projected)
                    for point in endpoints[second.source_id]
                ),
            )
            if gap <= tolerance_m:
                neighbors[first.source_id].append((second.source_id, gap))
                neighbors[second.source_id].append((first.source_id, gap))
    for values in neighbors.values():
        values.sort(key=lambda item: (item[0], item[1]))
    return neighbors


def _topology_components(
    segments: list[Segment], neighbors: dict[str, list[tuple[str, float]]]
) -> list[list[Segment]]:
    lookup = {segment.source_id: segment for segment in segments}
    unseen = set(lookup)
    output: list[list[Segment]] = []
    while unseen:
        start = min(unseen)
        unseen.remove(start)
        stack = [start]
        component_ids: list[str] = []
        while stack:
            current = stack.pop()
            component_ids.append(current)
            for other_id, _gap in neighbors[current]:
                if other_id in unseen:
                    unseen.remove(other_id)
                    stack.append(other_id)
        output.append([lookup[source_id] for source_id in sorted(component_ids)])
    output.sort(key=lambda values: values[0].source_id)
    return output


def _choose_primary_anchors(
    segments: list[Segment],
    candidates: list[str],
    targets: dict[str, float],
    portfolio: dict[str, Any],
    labels: dict[tuple[int, str], list[LineString]],
    components: list[list[Segment]],
    unavailable_source_ids: set[str] | None = None,
) -> dict[str, str]:
    """Choose one distinct, geographically supported anchor per candidate."""

    component_by_id = {
        segment.source_id: component
        for component in components
        for segment in component
    }
    component_lengths = {
        id(component): sum(segment.length_km for segment in component)
        for component in components
    }
    rankings: dict[str, list[Segment]] = {}
    anchor_scores: dict[str, dict[str, float]] = {}
    page = segments[0].pdf_page
    for pid in candidates:
        label_lines = labels.get((page, pid), [])
        legacy = portfolio.get(pid)
        legacy_distances = (
            {
                segment.source_id: _directed_mean_distance(
                    segment.projected, legacy
                )
                for segment in segments
            }
            if legacy is not None
            else {}
        )
        minimum_legacy = min(legacy_distances.values(), default=math.inf)
        # Prefer the printed label within the subset demonstrably overlapping
        # that historical route.  This lets a stale route support geography
        # without forcing a 2016 split to keep its old attribution.
        legacy_limit = max(75.0, minimum_legacy + 50.0)
        anchor_scores[pid] = {}
        for segment in segments:
            label_distance = min(
                (segment.projected.distance(line) for line in label_lines),
                default=math.inf,
            )
            if legacy is not None and label_lines:
                legacy_distance = legacy_distances[segment.source_id]
                tier = 0.0 if legacy_distance <= legacy_limit else 1000.0
                score = tier + label_distance / 1000.0 + legacy_distance / 10000.0
            elif legacy is not None:
                score = legacy_distances[segment.source_id] / 1000.0
            elif label_lines:
                score = label_distance / 1000.0
            else:
                score = 1e9

            # A discrete network whose complete length matches one table row is
            # stronger boundary evidence than a nearby but offset label.  Keep
            # this bonus local (<20 km anchor score) and label-dependent so the
            # one unprinted label cannot jump to an unrelated equal-length reach.
            component = component_by_id[segment.source_id]
            component_km = component_lengths[id(component)]
            relative_error = abs(component_km - targets[pid]) / max(
                1.0, targets[pid]
            )
            if (
                label_lines
                and relative_error <= COMPONENT_MATCH_TOLERANCE
                and score < 20.0
            ):
                score -= 100.0 - relative_error
            anchor_scores[pid][segment.source_id] = score
        rankings[pid] = sorted(
            segments,
            key=lambda segment: (
                anchor_scores[pid][segment.source_id],
                segment.source_id,
            ),
        )

    # Resolve rare same-segment collisions in favour of the CPID whose next
    # choice loses the most evidence. Stable ordering makes this deterministic.
    available = {segment.source_id for segment in segments} - (
        unavailable_source_ids or set()
    )
    anchors: dict[str, str] = {}
    remaining = set(candidates)
    while remaining:
        choices: list[tuple[float, float, str, Segment]] = []
        for pid in remaining:
            ranked = [
                segment
                for segment in rankings[pid]
                if segment.source_id in available
            ]
            if not ranked:
                raise ValueError(f"No distinct anchor remains for {pid}")
            best = ranked[0]
            second_score = (
                anchor_scores[pid][ranked[1].source_id]
                if len(ranked) > 1
                else math.inf
            )
            margin = second_score - anchor_scores[pid][best.source_id]
            choices.append(
                (-margin, anchor_scores[pid][best.source_id], pid, best)
            )
        _negative_margin, _score, pid, best = min(choices)
        anchors[pid] = best.source_id
        available.discard(best.source_id)
        remaining.remove(pid)
    return anchors


def assign_page(
    page_segments: list[Segment],
    candidates: list[str],
    populations: dict[str, Population],
    portfolio: dict[str, Any],
    labels: dict[tuple[int, str], list[LineString]],
    strong_constraints: dict[str, dict[str, Any]] | None = None,
) -> dict[str, dict[str, Any]]:
    """Assign a page by growing CPID regions through the extracted line topology.

    The old implementation allowed any segment to move to any CPID on a page.
    That made table lengths look exact but could create alternating, unconnected
    fragments.  Here every CPID begins at a label/legacy anchor, can grow only
    over an endpoint or T-junction connection, and can move a boundary only as a
    connected fringe/subtree. Expected kilometres place boundaries *within* a
    connected red network; they can no longer pull an island from elsewhere.
    """

    page_total = sum(segment.length_km for segment in page_segments)
    expected_total = sum(populations[pid].expected_km for pid in candidates)
    scale = page_total / expected_total
    targets = {pid: populations[pid].expected_km * scale for pid in candidates}
    costs = {
        segment.source_id: {
            pid: _spatial_cost(segment, pid, portfolio, labels) for pid in candidates
        }
        for segment in page_segments
    }
    lookup = {segment.source_id: segment for segment in page_segments}
    neighbors = _topology_graph(page_segments)
    components = _topology_components(page_segments, neighbors)
    page_constraints = {
        source_id: value
        for source_id, value in (strong_constraints or {}).items()
        if source_id in lookup
    }
    for source_id, value in page_constraints.items():
        if value["target_cpid"] not in candidates:
            raise ValueError(
                f"Constraint {source_id} targets a CPID outside its PDF page"
            )
    constrained_cpids = {
        value["target_cpid"] for value in page_constraints.values()
    }
    anchors = _choose_primary_anchors(
        page_segments,
        [pid for pid in candidates if pid not in constrained_cpids],
        targets,
        portfolio,
        labels,
        components,
        set(page_constraints),
    )

    owner: dict[str, str] = {}
    lengths = {pid: 0.0 for pid in candidates}
    anchor_ids: dict[str, set[str]] = defaultdict(set)
    for source_id, value in sorted(page_constraints.items()):
        pid = value["target_cpid"]
        owner[source_id] = pid
        anchor_ids[pid].add(source_id)
        lengths[pid] += lookup[source_id].length_km
    for pid, source_id in anchors.items():
        if source_id in owner:
            raise AssertionError(f"Anchor collision on {source_id}")
        owner[source_id] = pid
        anchor_ids[pid].add(source_id)
        lengths[pid] += lookup[source_id].length_km

    seeded_component_ids = {
        segment.source_id
        for component in components
        if any(item.source_id in owner for item in component)
        for segment in component
    }
    pending_components = [
        component
        for component in components
        if not any(item.source_id in owner for item in component)
    ]

    # Competitive region growth: only an already owned neighbour can offer a
    # CPID.  The target-length term is deliberately soft relative to the former
    # optimizer; it chooses plausible branch boundaries rather than exact totals.
    while any(source_id not in owner for source_id in seeded_component_ids):
        best: tuple[float, float, float, str, str] | None = None
        for source_id, pid in sorted(owner.items()):
            for other_id, gap in neighbors[source_id]:
                if other_id in owner:
                    continue
                other = lookup[other_id]
                gap_cost = min(gap / 50.0, 10.0)
                delta = (
                    other.length_km * (costs[other_id][pid] + gap_cost)
                    + _length_penalty(lengths[pid] + other.length_km, targets[pid])
                    - _length_penalty(lengths[pid], targets[pid])
                )
                row = (delta, gap, costs[other_id][pid], pid, other_id)
                if best is None or row < best:
                    best = row
        if best is None:
            raise AssertionError("A seeded topology component could not be grown")
        _delta, _gap, _cost, pid, source_id = best
        owner[source_id] = pid
        lengths[pid] += lookup[source_id].length_km

    # Attribute genuinely disconnected, unlabelled reaches only after every
    # labelled component has been grown.  Scoring the whole component prevents
    # a stale legacy seed from consuming it one fragment at a time.
    while pending_components:
        best_pending: tuple[float, float, str, str, int] | None = None
        for component_index, component in enumerate(pending_components):
            component_km = sum(segment.length_km for segment in component)
            for pid in candidates:
                spatial = sum(
                    segment.length_km * costs[segment.source_id][pid]
                    for segment in component
                )
                delta = (
                    spatial
                    + _length_penalty(lengths[pid] + component_km, targets[pid])
                    - _length_penalty(lengths[pid], targets[pid])
                )
                source_id = min(segment.source_id for segment in component)
                row = (delta, spatial, pid, source_id, component_index)
                if best_pending is None or row[:4] < best_pending[:4]:
                    best_pending = row
        if best_pending is None:
            raise AssertionError("An unlabelled topology component was not assigned")
        _delta, _spatial, pid, source_id, component_index = best_pending
        component = pending_components.pop(component_index)
        component_km = sum(segment.length_km for segment in component)
        for segment in component:
            owner[segment.source_id] = pid
        anchor_ids[pid].add(source_id)
        lengths[pid] += component_km

    def orphan_bundle(source_id: str, old_pid: str) -> set[str]:
        """Return a boundary node plus old-owner pieces cut off from every anchor."""

        owned = {item for item, pid in owner.items() if pid == old_pid}
        remaining = owned - {source_id}
        reached: set[str] = set()
        stack = [item for item in anchor_ids[old_pid] if item in remaining]
        reached.update(stack)
        while stack:
            current = stack.pop()
            for other_id, _gap in neighbors[current]:
                if other_id in remaining and other_id not in reached:
                    reached.add(other_id)
                    stack.append(other_id)
        return {source_id} | (remaining - reached)

    def boundary_delta(bundle: set[str], old_pid: str, new_pid: str) -> float:
        delta = 0.0
        for source_id in bundle:
            for other_id, gap in neighbors[source_id]:
                if other_id in bundle:
                    continue
                weight = BOUNDARY_WEIGHT / (1.0 + gap / 25.0)
                other_pid = owner[other_id]
                delta += weight * (
                    int(other_pid != new_pid) - int(other_pid != old_pid)
                )
        return delta

    # Refine only by moving connected fringe/subtree bundles.  The old owner
    # always retains a path from every remaining piece to one of its anchors.
    for _pass in range(MAX_BOUNDARY_PASSES):
        best_move: tuple[float, float, str, str, str, set[str]] | None = None
        for source_id, old_pid in sorted(owner.items()):
            if source_id in anchor_ids[old_pid]:
                continue
            adjacent_pids = sorted(
                {owner[other_id] for other_id, _gap in neighbors[source_id]}
                - {old_pid}
            )
            if not adjacent_pids:
                continue
            bundle = orphan_bundle(source_id, old_pid)
            if bundle & anchor_ids[old_pid]:
                continue
            bundle_km = sum(lookup[item].length_km for item in bundle)
            for new_pid in adjacent_pids:
                unary = sum(
                    lookup[item].length_km
                    * (costs[item][new_pid] - costs[item][old_pid])
                    for item in bundle
                )
                delta = (
                    unary
                    + _length_penalty(lengths[old_pid] - bundle_km, targets[old_pid])
                    + _length_penalty(lengths[new_pid] + bundle_km, targets[new_pid])
                    - _length_penalty(lengths[old_pid], targets[old_pid])
                    - _length_penalty(lengths[new_pid], targets[new_pid])
                    + boundary_delta(bundle, old_pid, new_pid)
                )
                row = (delta, bundle_km, old_pid, new_pid, source_id, bundle)
                if best_move is None or row[:5] < best_move[:5]:
                    best_move = row
        if best_move is None or best_move[0] >= -1e-9:
            break
        _delta, bundle_km, old_pid, new_pid, _source_id, bundle = best_move
        for source_id in bundle:
            owner[source_id] = new_pid
        lengths[old_pid] -= bundle_km
        lengths[new_pid] += bundle_km

    for segment in page_segments:
        segment.assignment = owner[segment.source_id]
        segment.is_anchor = segment.source_id in anchor_ids[segment.assignment]

    output: dict[str, dict[str, Any]] = {}
    for segment in page_segments:
        ranked = sorted(
            (value, pid) for pid, value in costs[segment.source_id].items()
        )
        output[segment.source_id] = {
            "assigned_cost": costs[segment.source_id][segment.assignment],
            "best_cost": ranked[0][0],
            "best_cpid": ranked[0][1],
            "second_cost": ranked[1][0] if len(ranked) > 1 else math.inf,
            "second_cpid": ranked[1][1] if len(ranked) > 1 else None,
            "candidate_costs": costs[segment.source_id],
            "is_anchor": segment.is_anchor,
            "strong_fishid": page_constraints.get(segment.source_id, {}).get(
                "target_fishid"
            ),
            "strong_cpid": page_constraints.get(segment.source_id, {}).get(
                "target_cpid"
            ),
            "strong_constraint": page_constraints.get(segment.source_id),
        }
    return output


def _component_count(lines: list[LineString], tolerance_m: float = 5.0) -> int:
    if not lines:
        return 0
    parent = list(range(len(lines)))

    def root(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    for first in range(len(lines)):
        for second in range(first):
            if lines[first].distance(lines[second]) <= tolerance_m:
                a, b = root(first), root(second)
                if a != b:
                    parent[a] = b
    return len({root(index) for index in range(len(lines))})


def _topology_component_stats(
    segments: list[Segment],
) -> tuple[int, float, int]:
    """Return component count, largest-length fraction, and unanchored count."""

    if not segments:
        return 0, 0.0, 0
    neighbors = _topology_graph(segments)
    components = _topology_components(segments, neighbors)
    lengths = [sum(segment.length_km for segment in values) for values in components]
    total = sum(lengths)
    unanchored = sum(
        not any(segment.is_anchor for segment in values) for values in components
    )
    return len(components), max(lengths) / total, unanchored


def build_output(
    source: dict[str, Any],
    segments: list[Segment],
    populations: dict[str, Population],
    portfolio: dict[str, Any],
    all_costs: dict[str, dict[str, Any]],
    constraint_report_path: Path | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    by_cpid: dict[str, list[Segment]] = defaultdict(list)
    for segment in segments:
        by_cpid[segment.assignment].append(segment)

    features: list[dict[str, Any]] = []
    diagnostics: list[dict[str, Any]] = []
    for cpid in sorted(populations):
        population = populations[cpid]
        owned = sorted(by_cpid.get(cpid, []), key=lambda item: item.source_id)
        coordinates = [item.feature["geometry"]["coordinates"] for item in owned]
        extracted_km = sum(item.length_km for item in owned)
        error_km = extracted_km - population.expected_km
        error_pct = 100.0 * error_km / population.expected_km
        projected_lines = [item.projected for item in owned]
        vector_components = _component_count(projected_lines)
        topology_components, largest_topology_fraction, unanchored_components = (
            _topology_component_stats(owned)
        )
        if unanchored_components:
            raise AssertionError(
                f"{cpid} has {unanchored_components} unanchored topology component(s)"
            )
        supported_km = sum(
            item.length_km
            for item in owned
            if all_costs[item.source_id]["strong_fishid"]
            or all_costs[item.source_id]["assigned_cost"]
            <= all_costs[item.source_id]["best_cost"] + 0.75
        )
        support_fraction = supported_km / extracted_km if extracted_km else 0.0

        alternative_weights: dict[str, float] = defaultdict(float)
        for item in owned:
            row = all_costs[item.source_id]
            if row["strong_fishid"]:
                continue
            assigned_cost = row["assigned_cost"]
            ranked = sorted(
                (value, pid)
                for pid, value in row["candidate_costs"].items()
            )
            for value, pid in ranked[:3]:
                if pid != cpid and value <= assigned_cost + 1.5:
                    alternative_weights[pid] += item.length_km
        alternatives = [
            pid
            for pid, kilometres in sorted(
                alternative_weights.items(), key=lambda item: (-item[1], item[0])
            )
            if kilometres >= max(0.2, 0.05 * extracted_km)
        ][:3]

        notes: list[str] = []
        if abs(error_pct) > 10.0:
            notes.append(f"assigned length differs from table by {error_pct:+.1f}%")
        if support_fraction < 0.75:
            notes.append(
                f"only {support_fraction:.0%} of length has a clear spatial-seed preference"
            )
        if alternatives:
            notes.append(
                "plausible alternative spatial attribution: "
                + ", ".join(alternatives)
            )
        if cpid not in portfolio:
            notes.append("no legacy CPID geometry; assigned from PDF label and length")
        if topology_components > 1:
            notes.append(
                f"{topology_components} disconnected but independently anchored reaches"
            )
        if not owned:
            notes.append("no extracted geometry assigned")

        if (
            not owned
            or abs(error_pct) > 25.0
            or unanchored_components
            or topology_components > 2
        ):
            confidence = "low"
        elif (
            cpid not in portfolio
            or alternatives
            or abs(error_pct) > 5.0
            or support_fraction < 0.8
            or topology_components > 1
        ):
            confidence = "medium"
        else:
            confidence = "high"

        properties: dict[str, Any] = {
            "cpid": cpid,
            "huc8": population.huc8,
            "pdf_page": owned[0].pdf_page if owned else None,
            "expected_km": round(population.expected_km, 3),
            "extracted_km": round(extracted_km, 6),
            "length_error_km": round(error_km, 6),
            "length_error_pct": round(error_pct, 3),
            "confidence": confidence,
            "provenance": "2016 GeoPDF red vectors; CP label; expected km"
            + ("; 2009 legacy portfolio spatial seed" if cpid in portfolio else "")
            + (
                "; 2007 Hanks CPID/FishID route constraint (analysis seed only)"
                if any(
                    all_costs[item.source_id]["strong_fishid"] for item in owned
                )
                else ""
            ),
            "source_piece_count": len(owned),
            "source_piece_ids": [item.source_id for item in owned],
            "source_parent_segment_count": len(
                {item.parent_source_id for item in owned}
            ),
            "source_parent_segment_ids": sorted(
                {item.parent_source_id for item in owned}
            ),
            "source_piece_ranges": [
                {
                    "piece_id": item.source_id,
                    "parent_source_id": item.parent_source_id,
                    "start_fraction": round(item.source_start_fraction, 9),
                    "end_fraction": round(item.source_end_fraction, 9),
                }
                for item in owned
            ],
            "strong_fishid_piece_ids": [
                item.source_id
                for item in owned
                if all_costs[item.source_id]["strong_fishid"]
            ],
            "strong_fishids": sorted(
                {
                    all_costs[item.source_id]["strong_fishid"]
                    for item in owned
                    if all_costs[item.source_id]["strong_fishid"]
                }
            ),
            "anchor_source_piece_ids": [
                item.source_id for item in owned if item.is_anchor
            ],
            "connected_component_count": vector_components,
            "topology_component_count": topology_components,
            "largest_topology_component_fraction": round(
                largest_topology_fraction, 4
            ),
            "unanchored_topology_component_count": unanchored_components,
            "spatial_support_fraction": round(support_fraction, 4),
            "ambiguity_notes": notes,
        }
        if alternatives:
            properties["alternative_cpids"] = alternatives
        features.append(
            {
                "type": "Feature",
                "id": cpid,
                "properties": properties,
                "geometry": {"type": "MultiLineString", "coordinates": coordinates},
            }
        )
        diagnostics.append(properties)

    source_piece_ids = [segment.source_id for segment in segments]
    source_parent_ids = {segment.parent_source_id for segment in segments}
    assigned_ids = [
        segment.source_id for values in by_cpid.values() for segment in values
    ]
    exact_once = (
        len(source_piece_ids) == len(assigned_ids) == len(set(assigned_ids))
        and set(source_piece_ids) == set(assigned_ids)
    )
    if not exact_once:
        raise AssertionError("Extracted geometry was not assigned exactly once")
    expected_parent_count = int(
        source.get("summary", {}).get("merged_feature_count", len(source_parent_ids))
    )
    if len(source_parent_ids) != expected_parent_count:
        raise AssertionError(
            f"Expected {expected_parent_count} source parents; got {len(source_parent_ids)}"
        )

    spatial_best_km = sum(
        segment.length_km
        for segment in segments
        if segment.assignment == all_costs[segment.source_id]["best_cpid"]
    )
    displaced_segments = [
        segment
        for segment in segments
        if segment.assignment != all_costs[segment.source_id]["best_cpid"]
    ]
    strong_segments = [
        segment
        for segment in segments
        if all_costs[segment.source_id]["strong_fishid"]
    ]
    hard_constraint_violations = [
        segment.source_id
        for segment in strong_segments
        if segment.assignment != all_costs[segment.source_id]["strong_cpid"]
    ]
    if hard_constraint_violations:
        raise AssertionError(
            "Hard FishID constraints were violated: "
            + ", ".join(hard_constraint_violations[:10])
        )
    canonical_constraints = [
        {
            "source_id": segment.source_id,
            **all_costs[segment.source_id]["strong_constraint"],
        }
        for segment in sorted(strong_segments, key=lambda item: item.source_id)
    ]
    canonical_constraints_sha256 = hashlib.sha256(
        json.dumps(
            canonical_constraints,
            ensure_ascii=False,
            allow_nan=False,
            separators=(",", ":"),
            sort_keys=True,
        ).encode("utf-8")
    ).hexdigest()

    summary = {
        "population_count": len(features),
        "source_segment_count": len(source_parent_ids),
        "source_piece_count": len(source_piece_ids),
        "partitioned_source_segment_count": sum(
            sum(segment.parent_source_id == parent for segment in segments) > 1
            for parent in source_parent_ids
        ),
        "source_parent_segments_partitioned_without_loss": True,
        "geometry_assigned_exactly_once": exact_once,
        "expected_km": round(sum(pop.expected_km for pop in populations.values()), 6),
        "extracted_km": round(sum(segment.length_km for segment in segments), 6),
        "confidence_counts": {
            level: sum(item["confidence"] == level for item in diagnostics)
            for level in ("high", "medium", "low")
        },
        "within_5pct_count": sum(abs(item["length_error_pct"]) <= 5 for item in diagnostics),
        "within_10pct_count": sum(abs(item["length_error_pct"]) <= 10 for item in diagnostics),
        "max_abs_length_error_pct": round(
            max(abs(item["length_error_pct"]) for item in diagnostics), 3
        ),
        "spatial_best_piece_count": len(segments) - len(displaced_segments),
        "spatial_best_km": round(spatial_best_km, 6),
        "spatial_best_fraction": round(
            spatial_best_km / sum(segment.length_km for segment in segments), 6
        ),
        "spatially_displaced_piece_count": len(displaced_segments),
        "spatially_displaced_km": round(
            sum(segment.length_km for segment in displaced_segments), 6
        ),
        "anchor_piece_count": sum(segment.is_anchor for segment in segments),
        "topology_component_count": sum(
            item["topology_component_count"] for item in diagnostics
        ),
        "unanchored_topology_component_count": sum(
            item["unanchored_topology_component_count"] for item in diagnostics
        ),
        "strong_fishid_constraint_piece_count": len(strong_segments),
        "strong_fishid_constraint_parent_segment_count": len(
            {segment.parent_source_id for segment in strong_segments}
        ),
        "strong_fishid_constraint_km": round(
            sum(segment.length_km for segment in strong_segments), 6
        ),
        "strong_fishid_constraint_fishid_count": len(
            {
                all_costs[segment.source_id]["strong_fishid"]
                for segment in strong_segments
            }
        ),
        "hard_constraint_violation_count": len(hard_constraint_violations),
    }
    constraint_metadata: dict[str, Any] = {
        "enabled": constraint_report_path is not None,
        "accepted_piece_count": len(strong_segments),
        "accepted_parent_segment_count": len(
            {segment.parent_source_id for segment in strong_segments}
        ),
        "accepted_whole_segment_count": sum(
            all_costs[segment.source_id]["strong_constraint"]["constraint_kind"]
            == "whole_segment"
            for segment in strong_segments
        ),
        "accepted_partial_interval_count": sum(
            all_costs[segment.source_id]["strong_constraint"]["constraint_kind"]
            == "partial_segment"
            for segment in strong_segments
        ),
        "accepted_km": round(
            sum(segment.length_km for segment in strong_segments), 6
        ),
        "hard_constraint_violation_count": len(hard_constraint_violations),
        "accepted_constraints_sha256": canonical_constraints_sha256,
        "whole_segment_acceptance_thresholds": {
            "within_legacy_route_50m_fraction": 0.9,
            "nearest_route_winner_fraction": 0.9,
            "unique_route_50m_fraction": 0.9,
        },
        "partial_interval_acceptance_thresholds": {
            "minimum_sample_count": 3,
            "maximum_legacy_distance_m": 50.0,
            "maximum_boundary_resolution_m": 50.0,
            "required_orientation": (
                "fraction along stored PDF LineString coordinates"
            ),
        },
    }
    output = {
        "type": "FeatureCollection",
        "name": "rgct_2016_conservation_populations",
        "source_pdf": source.get("source_pdf"),
        "source_pdf_sha256": source.get("source_pdf_sha256"),
        "assignment": {
            "method": (
                "topology-constrained region growth from PDF-label and legacy "
                "spatial anchors; soft expected-km boundary refinement"
            ),
            "working_crs": f"EPSG:{WORKING_EPSG}",
            "topology": "endpoint/T-junction adjacency",
            "topology_gap_tolerance_m": TOPOLOGY_GAP_TOLERANCE_M,
            "length_weight": LENGTH_WEIGHT,
            "boundary_weight": BOUNDARY_WEIGHT,
            "component_match_tolerance_fraction": COMPONENT_MATCH_TOLERANCE,
            "manual_overrides": 0,
            "ambiguities_are_flagged": True,
            "source_piece_ids_embedded": True,
            "source_parent_segment_ids_embedded": True,
            "strong_fishid_constraints": constraint_metadata,
        },
        "summary": summary,
        "features": features,
    }
    report = {
        "assignment": output["assignment"],
        "summary": summary,
        "populations": diagnostics,
    }
    return output, report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Assign extracted 2016 GeoPDF red lines to all 129 RGCT CPIDs."
    )
    parser.add_argument("extracted", type=Path, help="extractor GeoJSON (merged stage)")
    parser.add_argument("output", type=Path, help="attributed GeoJSON output")
    parser.add_argument("--pdf", type=Path, required=True, help="source assessment PDF")
    parser.add_argument("--index", type=Path, default=Path("index.html"))
    parser.add_argument("--portfolio", type=Path, default=Path("rgct_portfolio.js"))
    parser.add_argument(
        "--fishid-report",
        type=Path,
        help=(
            "optional Hanks/FishID audit report containing strong whole-segment "
            "and partial-interval constraints; geometry still comes only from "
            "the GeoPDF"
        ),
    )
    parser.add_argument("--js-output", type=Path, help="optional file:// compatible JS output")
    parser.add_argument("--report", type=Path, help="optional JSON validation report")
    parser.add_argument("--force", action="store_true", help="overwrite output files")
    parser.add_argument("--quiet", action="store_true")
    return parser


def _write_json(path: Path, value: Any, force: bool) -> None:
    if path.exists() and not force:
        raise SystemExit(f"Output already exists (use --force): {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2, sort_keys=True)
        + "\n",
        encoding="utf-8",
        newline="\n",
    )


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    inputs = [args.extracted, args.pdf, args.index, args.portfolio]
    if args.fishid_report is not None:
        inputs.append(args.fishid_report)
    for path in inputs:
        if not path.is_file():
            raise SystemExit(f"Input does not exist: {path}")
    destinations = [args.output, args.js_output, args.report]
    for path in (item for item in destinations if item is not None):
        if path.exists() and not args.force:
            raise SystemExit(f"Output already exists (use --force): {path}")

    try:
        populations = read_populations(args.index)
        portfolio = read_portfolio(args.portfolio)
        source, segments = read_segments(args.extracted)
        expected_pdf_hash = str(source.get("source_pdf_sha256") or "")
        actual_pdf_hash = hashlib.sha256(args.pdf.read_bytes()).hexdigest()
        if not re.fullmatch(r"[0-9a-f]{64}", expected_pdf_hash):
            raise ValueError("Extracted input has no valid source PDF SHA-256")
        if actual_pdf_hash != expected_pdf_hash:
            raise ValueError(
                "--pdf does not match the PDF used to create the extracted input"
            )
        if args.fishid_report is not None:
            whole_constraints = read_strong_constraints(
                args.fishid_report, segments, populations
            )
            segments, strong_constraints = apply_partial_constraints(
                args.fishid_report,
                segments,
                populations,
                whole_constraints,
            )
        else:
            strong_constraints = {}
        labels = read_pdf_labels(args.pdf)
        page_candidates = _candidate_pages(populations, labels)
        all_costs: dict[str, dict[str, Any]] = {}
        for page in sorted(page_candidates):
            page_segments = [segment for segment in segments if segment.pdf_page == page]
            if not page_segments:
                raise ValueError(f"No extracted lines for PDF page {page}")
            all_costs.update(
                assign_page(
                    page_segments,
                    page_candidates[page],
                    populations,
                    portfolio,
                    labels,
                    strong_constraints,
                )
            )
        output, report = build_output(
            source,
            segments,
            populations,
            portfolio,
            all_costs,
            args.fishid_report,
        )
    except (ExtractionError, fitz.FileDataError, json.JSONDecodeError, ValueError) as exc:
        raise SystemExit(f"Assignment failed: {exc}") from exc

    _write_json(args.output, output, args.force)
    if args.report:
        _write_json(args.report, report, args.force)
    if args.js_output:
        args.js_output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(
            output, ensure_ascii=False, allow_nan=False, separators=(",", ":"), sort_keys=True
        )
        args.js_output.write_text(
            "window.RGCT_2016_TRACES=" + payload + ";\n",
            encoding="utf-8",
            newline="\n",
        )

    if not args.quiet:
        summary = output["summary"]
        counts = summary["confidence_counts"]
        print(
            f"populations={summary['population_count']} "
            f"source_segments={summary['source_segment_count']} "
            f"pieces={summary['source_piece_count']} "
            f"exact_once={summary['geometry_assigned_exactly_once']}"
        )
        print(
            f"length={summary['extracted_km']:.2f} km / "
            f"{summary['expected_km']:.1f} km; "
            f"within5%={summary['within_5pct_count']}/129 "
            f"within10%={summary['within_10pct_count']}/129"
        )
        print(
            f"confidence high={counts['high']} medium={counts['medium']} low={counts['low']}"
        )
        print(f"Wrote {args.output}")
        if args.js_output:
            print(f"Wrote {args.js_output}")
        if args.report:
            print(f"Wrote {args.report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
