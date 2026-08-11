#!/usr/bin/env python3
"""Audit how far the 2007 RGCT route events support 2016 FishID traces.

The script is intentionally analysis-only.  It reads a locally downloaded
GeoJSON response from the public ``Hanks_RGCT`` FeatureServer, but it never
copies that service geometry into an application asset.  Geometry is reduced
to aggregate distance/length metrics in the optional JSON report.

Example::

    python scripts/analyze_fishid_crosswalk.py \
      --hanks scripts/_tmp_hanks.geojson \
      --geopdf scripts/_tmp_rgct_extracted.geojson \
      --assigned scripts/_tmp_rgct_assigned.geojson \
      --output scripts/_tmp_fishid_crosswalk_report.json

PyProj and Shapely are required.  The GeoPDF input must be the extractor's
GeoJSON with ``stage=merged`` features.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable

from pyproj import Transformer
from shapely.geometry import shape
from shapely.ops import transform, unary_union


WORKING_EPSG = 26913
TO_WORKING = Transformer.from_crs(4326, WORKING_EPSG, always_xy=True)


def balanced_objects(text: str, marker: str) -> list[str]:
    """Return JavaScript object literals beginning at ``marker``."""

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
            raise ValueError(f"Unclosed JavaScript object at byte {start}")


def read_catalog(path: Path) -> tuple[list[dict[str, Any]], dict[tuple[str, str], dict[str, Any]]]:
    source = path.read_text(encoding="utf-8")
    begin = source.find("const P = [")
    end = source.find("\n];", begin)
    if begin < 0 or end < 0:
        raise ValueError(f"Could not locate the population catalog in {path}")

    rows: list[dict[str, Any]] = []
    groups: dict[tuple[str, str], dict[str, Any]] = {}
    for object_text in balanced_objects(source[begin:end], "{id:"):
        match = re.search(r'id:"(\d{8}cp\d{3})"', object_text)
        if not match:
            continue
        cpid = match.group(1)
        streams_at = object_text.rfind(",s:")
        streams = json.loads(object_text[streams_at + 3 : -1])
        for stream in streams:
            fishid = cpid[:8] + str(stream[1])
            row = {
                "cpid": cpid,
                "fishid": fishid,
                "name": str(stream[0]),
                "km": float(stream[2]),
            }
            rows.append(row)
            group = groups.setdefault(
                (cpid, fishid),
                {"cpid": cpid, "fishid": fishid, "names": [], "km": 0.0, "row_count": 0},
            )
            group["names"].append(row["name"])
            group["km"] += row["km"]
            group["row_count"] += 1

    if len(rows) != 227 or len(groups) != 187:
        raise ValueError(
            f"Expected 227 rows / 187 FishIDs; found {len(rows)} / {len(groups)}"
        )
    return rows, groups


def normalize_name(value: str | None) -> str:
    text = unicodedata.normalize("NFKD", value or "")
    text = text.encode("ascii", "ignore").decode().lower().replace("&", " and ")
    substitutions = (
        (r"\bcr\.?\b", "creek"),
        (r"\btrib\.?\b", "tributary"),
        (r"\bfk\.?\b", "fork"),
    )
    for pattern, replacement in substitutions:
        text = re.sub(pattern, replacement, text)
    return " ".join(re.sub(r"[^a-z0-9]+", " ", text).split())


def project(geometry: dict[str, Any]):
    return transform(TO_WORKING.transform, shape(geometry))


def sample_distances(geometry, target, step_m: float) -> Iterable[float]:
    parts = list(geometry.geoms) if hasattr(geometry, "geoms") else [geometry]
    for part in parts:
        count = max(1, math.ceil(part.length / step_m))
        for index in range(count):
            yield part.interpolate((index + 0.5) * part.length / count).distance(target)


def overlap_fraction(geometry, target, threshold_m: float, step_m: float) -> float:
    distances = list(sample_distances(geometry, target, step_m))
    return sum(distance <= threshold_m for distance in distances) / len(distances)


def read_hanks(path: Path):
    collection = json.loads(path.read_text(encoding="utf-8"))
    features = collection.get("features", [])
    grouped_geometry: dict[tuple[str, str], list[Any]] = defaultdict(list)
    grouped_names: dict[tuple[str, str], set[str]] = defaultdict(set)
    projected_features: list[dict[str, Any]] = []
    for feature in features:
        properties = feature.get("properties", {})
        key = (str(properties.get("cpID", "")), str(properties.get("fshID", "")))
        if not all(key):
            raise ValueError("Hanks feature is missing cpID or fshID")
        geometry = project(feature["geometry"])
        name = str(properties.get("NAME") or "")
        grouped_geometry[key].append(geometry)
        grouped_names[key].add(name)
        projected_features.append({"key": key, "name": name, "geometry": geometry})
    return (
        features,
        {key: unary_union(parts) for key, parts in grouped_geometry.items()},
        grouped_names,
        projected_features,
    )


def read_red_networks(path: Path) -> dict[str, Any]:
    collection = json.loads(path.read_text(encoding="utf-8"))
    by_huc: dict[str, list[Any]] = defaultdict(list)
    for feature in collection.get("features", []):
        properties = feature.get("properties", {})
        if properties.get("stage") == "merged":
            by_huc[str(properties["huc8"])].append(project(feature["geometry"]))
    if not by_huc:
        raise ValueError(f"No stage=merged GeoPDF lines in {path}")
    return {huc8: unary_union(parts) for huc8, parts in by_huc.items()}


def read_red_features(path: Path) -> list[dict[str, Any]]:
    """Project individual merged PDF features for strong-seed reporting."""

    collection = json.loads(path.read_text(encoding="utf-8"))
    output: list[dict[str, Any]] = []
    for feature in collection.get("features", []):
        properties = feature.get("properties", {})
        if properties.get("stage") != "merged":
            continue
        geometry = project(feature["geometry"])
        output.append(
            {
                "source_id": str(feature.get("id", "")),
                "pdf_page": int(properties["pdf_page"]),
                "huc8": str(properties["huc8"]),
                "geometry": geometry,
                "km": geometry.length / 1000.0,
            }
        )
    return output


def read_assigned_populations(path: Path) -> dict[str, Any]:
    """Read the provisional one-feature-per-CPID reconstruction."""

    collection = json.loads(path.read_text(encoding="utf-8"))
    populations: dict[str, Any] = {}
    for feature in collection.get("features", []):
        cpid = str(feature.get("properties", {}).get("cpid", ""))
        if cpid:
            populations[cpid] = project(feature["geometry"])
    if len(populations) != 129:
        raise ValueError(f"Expected 129 assigned populations in {path}; found {len(populations)}")
    return populations


def round_or_none(value: float | None, digits: int = 4):
    return None if value is None else round(value, digits)


def build_red_segment_constraints(
    red_features: list[dict[str, Any]],
    evidence_routes: dict[tuple[str, str], Any],
    step_m: float,
    threshold_m: float = 50.0,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    """Map unmodified PDF segments to uniquely dominant high-evidence routes.

    A strong whole-segment seed requires 90% proximity to one route, 90%
    nearest-route dominance, and 90% uniquely supported samples (no second
    route inside the tolerance).  Partial seeds are non-overlapping runs of
    uniquely supported sample cells on otherwise-unassigned merged lines.  The
    JSON carries only PDF segment IDs/fractions and metrics, never legacy
    coordinates.
    """

    by_huc: dict[str, list[tuple[tuple[str, str], Any]]] = defaultdict(list)
    for key, geometry in evidence_routes.items():
        by_huc[key[0][:8]].append((key, geometry))

    constraints: list[dict[str, Any]] = []
    partial_constraints: list[dict[str, Any]] = []
    covered_sample_count = 0
    total_sample_count = 0
    for feature in red_features:
        geometry = feature["geometry"]
        candidates = by_huc.get(feature["huc8"], [])
        count = max(1, math.ceil(geometry.length / step_m))
        total_sample_count += count
        winner_counts: Counter[tuple[str, str]] = Counter()
        unique_counts: Counter[tuple[str, str]] = Counter()
        within_counts: Counter[tuple[str, str]] = Counter()
        unique_labels: list[tuple[tuple[str, str], float] | None] = []
        for index in range(count):
            point = geometry.interpolate((index + 0.5) * geometry.length / count)
            distances = sorted((point.distance(route), key) for key, route in candidates)
            if not distances:
                unique_labels.append(None)
                continue
            nearest_distance, nearest_key = distances[0]
            if nearest_distance <= threshold_m:
                covered_sample_count += 1
                winner_counts[nearest_key] += 1
                if len(distances) == 1 or distances[1][0] > threshold_m:
                    unique_counts[nearest_key] += 1
                    unique_labels.append((nearest_key, nearest_distance))
                else:
                    unique_labels.append(None)
            else:
                unique_labels.append(None)
            for distance, key in distances:
                if distance <= threshold_m:
                    within_counts[key] += 1

        if not winner_counts:
            continue
        winner, winner_count = winner_counts.most_common(1)[0]
        within_fraction = within_counts[winner] / count
        winner_fraction = winner_count / count
        unique_fraction = unique_counts[winner] / count
        if (
            within_fraction >= 0.90
            and winner_fraction >= 0.90
            and unique_fraction >= 0.90
        ):
            constraints.append(
                {
                    "source_id": feature["source_id"],
                    "pdf_page": feature["pdf_page"],
                    "huc8": feature["huc8"],
                    "target_cpid": winner[0],
                    "target_fishid": winner[1],
                    "red_km": round(feature["km"], 6),
                    "within_legacy_route_50m_fraction": round(within_fraction, 4),
                    "nearest_route_winner_fraction": round(winner_fraction, 4),
                    "unique_route_50m_fraction": round(unique_fraction, 4),
                }
            )
            continue

        # Preserve coordinate orientation: [i/count, j/count] is an interval
        # along the PDF LineString exactly as stored by the extractor.  Cell
        # edges bound sample centres, so boundary precision is one cell rather
        # than an invented exact event measure.
        index = 0
        interval_number = 0
        while index < count:
            label = unique_labels[index]
            if label is None:
                index += 1
                continue
            interval_key = label[0]
            end = index + 1
            distances = [label[1]]
            while end < count and unique_labels[end] is not None:
                next_key, next_distance = unique_labels[end]
                if next_key != interval_key:
                    break
                distances.append(next_distance)
                end += 1
            interval_km = feature["km"] * (end - index) / count
            if interval_km >= 0.1:
                interval_number += 1
                partial_constraints.append(
                    {
                        "source_id": feature["source_id"],
                        "interval_index": interval_number,
                        "pdf_page": feature["pdf_page"],
                        "huc8": feature["huc8"],
                        "target_cpid": interval_key[0],
                        "target_fishid": interval_key[1],
                        "start_fraction": round(index / count, 6),
                        "end_fraction": round(end / count, 6),
                        "orientation": "fraction along stored PDF LineString coordinates",
                        "approx_red_km": round(interval_km, 6),
                        "sample_count": end - index,
                        "mean_legacy_distance_m": round(sum(distances) / len(distances), 3),
                        "max_legacy_distance_m": round(max(distances), 3),
                        "boundary_resolution_m": round(geometry.length / count, 3),
                    }
                )
            index = end

    constrained_routes = {(item["target_cpid"], item["target_fishid"]) for item in constraints}
    partially_constrained_routes = {
        (item["target_cpid"], item["target_fishid"]) for item in partial_constraints
    }
    any_constrained_routes = constrained_routes | partially_constrained_routes
    summary = {
        "distance_threshold_m": threshold_m,
        "sample_step_m": step_m,
        "constraint_count": len(constraints),
        "constrained_red_km": round(sum(item["red_km"] for item in constraints), 3),
        "whole_segment_minimum_unique_fraction": 0.90,
        "partial_constraint_count": len(partial_constraints),
        "partially_constrained_source_segment_count": len(
            {item["source_id"] for item in partial_constraints}
        ),
        "partial_constrained_red_km": round(
            sum(item["approx_red_km"] for item in partial_constraints), 3
        ),
        "total_constrained_source_segment_count": len(constraints)
        + len({item["source_id"] for item in partial_constraints}),
        "total_nonoverlapping_constrained_red_km": round(
            sum(item["red_km"] for item in constraints)
            + sum(item["approx_red_km"] for item in partial_constraints),
            3,
        ),
        "red_sample_coverage_fraction": round(
            covered_sample_count / total_sample_count, 4
        ),
        "high_evidence_route_count": len(evidence_routes),
        "high_evidence_routes_with_whole_segment_count": len(constrained_routes),
        "high_evidence_routes_with_partial_interval_count": len(
            partially_constrained_routes
        ),
        "high_evidence_routes_with_any_constraint_count": len(any_constrained_routes),
        "high_evidence_routes_without_whole_segment": [
            {"cpid": key[0], "fishid": key[1]}
            for key in sorted(set(evidence_routes) - constrained_routes)
        ],
        "high_evidence_routes_without_any_constraint": [
            {"cpid": key[0], "fishid": key[1]}
            for key in sorted(set(evidence_routes) - any_constrained_routes)
        ],
    }
    return constraints, partial_constraints, summary


def build_report(
    rows: list[dict[str, Any]],
    current: dict[tuple[str, str], dict[str, Any]],
    hanks_features: list[dict[str, Any]],
    hanks_groups: dict[tuple[str, str], Any],
    hanks_names: dict[tuple[str, str], set[str]],
    projected_features: list[dict[str, Any]],
    red_by_huc: dict[str, Any],
    red_features: list[dict[str, Any]],
    assigned_by_cpid: dict[str, Any] | None,
    threshold_m: float,
    step_m: float,
) -> dict[str, Any]:
    hanks_by_fishid: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for key in hanks_groups:
        hanks_by_fishid[key[1]].append(key)

    current_name_owners: dict[tuple[str, str], set[str]] = defaultdict(set)
    for group in current.values():
        for name in group["names"]:
            current_name_owners[(group["cpid"], normalize_name(name))].add(group["fishid"])

    audits: list[dict[str, Any]] = []
    full_evidence_routes: dict[tuple[str, str], Any] = {}
    for key in sorted(current):
        group = current[key]
        cpid, fishid = key
        hanks_key: tuple[str, str] | None = None
        key_relation = "absent"
        if key in hanks_groups:
            hanks_key = key
            key_relation = "exact_cpid_fishid"
        elif len(hanks_by_fishid.get(fishid, [])) == 1:
            hanks_key = hanks_by_fishid[fishid][0]
            key_relation = "same_fishid_different_cpid"

        hanks_geometry = hanks_groups.get(hanks_key) if hanks_key else None
        hanks_km = hanks_geometry.length / 1000.0 if hanks_geometry is not None else None
        group_overlap = (
            overlap_fraction(hanks_geometry, red_by_huc[cpid[:8]], threshold_m, step_m)
            if hanks_geometry is not None
            else None
        )
        group_assigned_overlap = (
            overlap_fraction(
                hanks_geometry, assigned_by_cpid[cpid], threshold_m, step_m
            )
            if hanks_geometry is not None
            and assigned_by_cpid is not None
            and cpid in assigned_by_cpid
            else None
        )
        length_error_pct = (
            (hanks_km - group["km"]) / group["km"] * 100.0
            if hanks_km is not None and group["km"] > 0
            else None
        )
        target_names = {normalize_name(name) for name in group["names"]}
        legacy_names = (
            {normalize_name(name) for name in hanks_names[hanks_key]}
            if hanks_key is not None
            else set()
        )
        key_name_agreement = bool(target_names & legacy_names)

        # A feature-name partition can recover a FishID that was split out of
        # an older group (for example South Fork West Indian Creek).  Require
        # the 2016 name to be unique among FishIDs in that population.
        named_parts = []
        named_source_keys: set[tuple[str, str]] = set()
        for item in projected_features:
            old_cpid, _ = item["key"]
            normalized = normalize_name(item["name"])
            if (
                old_cpid == cpid
                and normalized in target_names
                and current_name_owners[(cpid, normalized)] == {fishid}
            ):
                named_parts.append(item["geometry"])
                named_source_keys.add(item["key"])
        named_geometry = unary_union(named_parts) if named_parts else None
        named_km = named_geometry.length / 1000.0 if named_geometry is not None else None
        named_overlap = (
            overlap_fraction(named_geometry, red_by_huc[cpid[:8]], threshold_m, step_m)
            if named_geometry is not None
            else None
        )
        named_assigned_overlap = (
            overlap_fraction(
                named_geometry, assigned_by_cpid[cpid], threshold_m, step_m
            )
            if named_geometry is not None
            and assigned_by_cpid is not None
            and cpid in assigned_by_cpid
            else None
        )
        named_error_pct = (
            (named_km - group["km"]) / group["km"] * 100.0
            if named_km is not None and group["km"] > 0
            else None
        )

        exact_full = (
            key_relation == "exact_cpid_fishid"
            and group_overlap is not None
            and group_overlap >= 0.90
            and length_error_pct is not None
            and abs(length_error_pct) <= 5.0
        )
        named_full = (
            named_overlap is not None
            and named_overlap >= 0.90
            and named_error_pct is not None
            and abs(named_error_pct) <= 5.0
        )
        moved_partial = (
            key_relation == "same_fishid_different_cpid"
            and key_name_agreement
            and group_overlap is not None
            and group_overlap >= 0.90
        )
        exact_partial = (
            key_relation == "exact_cpid_fishid"
            and group_overlap is not None
            and group_overlap >= 0.90
        )

        if exact_full:
            assessment = "full_exact_key"
        elif named_full:
            assessment = "full_unique_name_partition"
        elif moved_partial:
            assessment = "partial_moved_fishid"
        elif exact_partial:
            assessment = "partial_exact_key"
        elif hanks_key is not None:
            assessment = "conflicting_or_weak_legacy_evidence"
        else:
            assessment = "no_legacy_route_evidence"

        evidence_assigned_overlap = (
            named_assigned_overlap if named_full else group_assigned_overlap
        )
        if assessment == "full_exact_key":
            full_evidence_routes[key] = hanks_geometry
        elif assessment == "full_unique_name_partition":
            full_evidence_routes[key] = named_geometry

        audits.append(
            {
                "cpid": cpid,
                "fishid": fishid,
                "names": group["names"],
                "row_count": group["row_count"],
                "expected_km": round(group["km"], 3),
                "assessment": assessment,
                "key_relation": key_relation,
                "hanks_source_pair": list(hanks_key) if hanks_key else None,
                "hanks_names": sorted(hanks_names.get(hanks_key, set())),
                "hanks_km": round_or_none(hanks_km, 3),
                "hanks_to_2016_overlap_fraction": round_or_none(group_overlap),
                "hanks_to_assigned_cpid_overlap_fraction": round_or_none(
                    group_assigned_overlap
                ),
                "legacy_length_error_pct": round_or_none(length_error_pct, 2),
                "name_agreement": key_name_agreement,
                "name_partition_source_pairs": [list(value) for value in sorted(named_source_keys)],
                "name_partition_km": round_or_none(named_km, 3),
                "name_partition_overlap_fraction": round_or_none(named_overlap),
                "name_partition_to_assigned_cpid_overlap_fraction": round_or_none(
                    named_assigned_overlap
                ),
                "name_partition_length_error_pct": round_or_none(named_error_pct, 2),
                "evidence_to_assigned_cpid_overlap_fraction": round_or_none(
                    evidence_assigned_overlap
                ),
            }
        )

    counts = Counter(item["assessment"] for item in audits)
    kilometres: dict[str, float] = defaultdict(float)
    row_counts: Counter[str] = Counter()
    for item in audits:
        kilometres[item["assessment"]] += item["expected_km"]
        row_counts[item["assessment"]] += item["row_count"]

    exact = [item for item in audits if item["key_relation"] == "exact_cpid_fishid"]
    moved = [item for item in audits if item["key_relation"] == "same_fishid_different_cpid"]
    multi = [group for group in current.values() if group["row_count"] > 1]
    summary = {
        "current": {
            "population_count": len({row["cpid"] for row in rows}),
            "row_count": len(rows),
            "fishid_count": len(current),
            "expected_km": round(sum(row["km"] for row in rows), 3),
            "multi_row_fishid_count": len(multi),
            "rows_in_multi_row_fishids": sum(group["row_count"] for group in multi),
        },
        "hanks_2007": {
            "feature_count": len(hanks_features),
            "population_count": len({key[0] for key in hanks_groups}),
            "fishid_count": len(hanks_groups),
        },
        "identifier_join": {
            "exact_cpid_fishid_count": len(exact),
            "exact_cpid_fishid_rows": sum(item["row_count"] for item in exact),
            "exact_cpid_fishid_expected_km": round(sum(item["expected_km"] for item in exact), 3),
            "same_fishid_different_cpid_count": len(moved),
        },
        "validation": {
            "distance_threshold_m": threshold_m,
            "sample_step_m": step_m,
            "exact_groups_with_at_least_90pct_geometry_overlap": sum(
                (item["hanks_to_2016_overlap_fraction"] or 0) >= 0.90 for item in exact
            ),
            "exact_groups_with_at_least_99pct_geometry_overlap": sum(
                (item["hanks_to_2016_overlap_fraction"] or 0) >= 0.99 for item in exact
            ),
            "exact_groups_with_length_within_5pct": sum(
                item["legacy_length_error_pct"] is not None
                and abs(item["legacy_length_error_pct"]) <= 5.0
                for item in exact
            ),
        },
        "assessment": {
            value: {
                "fishid_count": counts[value],
                "row_count": row_counts[value],
                "expected_km": round(kilometres[value], 3),
            }
            for value in sorted(counts)
        },
    }
    if assigned_by_cpid is not None:
        full = [item for item in audits if item["assessment"].startswith("full_")]
        summary["assigned_population_validation"] = {
            "exact_groups_with_at_least_90pct_in_assigned_cpid": sum(
                (item["hanks_to_assigned_cpid_overlap_fraction"] or 0) >= 0.90
                for item in exact
            ),
            "full_evidence_groups_with_at_least_90pct_in_assigned_cpid": sum(
                (item["evidence_to_assigned_cpid_overlap_fraction"] or 0) >= 0.90
                for item in full
            ),
            "full_evidence_group_count": len(full),
        }
    constraints, partial_constraints, constraint_summary = build_red_segment_constraints(
        red_features, full_evidence_routes, step_m
    )
    summary["strong_red_segment_constraints"] = constraint_summary
    return {
        "summary": summary,
        "fishids": audits,
        "strong_red_segment_constraints": constraints,
        "strong_partial_red_segment_constraints": partial_constraints,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=Path, default=Path("index.html"))
    parser.add_argument("--hanks", type=Path, required=True)
    parser.add_argument("--geopdf", type=Path, required=True)
    parser.add_argument("--assigned", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--force", action="store_true", help="overwrite an existing output file")
    parser.add_argument("--threshold-m", type=float, default=100.0)
    parser.add_argument("--sample-step-m", type=float, default=40.0)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.output and args.output.exists() and not args.force:
        raise SystemExit(f"Output already exists (use --force): {args.output}")
    rows, current = read_catalog(args.index)
    hanks_features, hanks_groups, hanks_names, projected_features = read_hanks(args.hanks)
    red_by_huc = read_red_networks(args.geopdf)
    red_features = read_red_features(args.geopdf)
    assigned_by_cpid = read_assigned_populations(args.assigned) if args.assigned else None
    report = build_report(
        rows,
        current,
        hanks_features,
        hanks_groups,
        hanks_names,
        projected_features,
        red_by_huc,
        red_features,
        assigned_by_cpid,
        args.threshold_m,
        args.sample_step_m,
    )
    payload = json.dumps(report, indent=2, ensure_ascii=False) + "\n"
    if args.output:
        args.output.write_text(payload, encoding="utf-8")
    print(json.dumps(report["summary"], indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
