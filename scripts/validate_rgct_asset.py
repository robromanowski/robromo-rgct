#!/usr/bin/env python3
"""Validate the browser-ready 2016 RGCT trace asset.

The assignment command already validates its in-memory output. This separate
check catches damage introduced while copying, regenerating, or hand-editing
the committed JavaScript asset.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Sequence

from shapely.geometry import shape
from shapely.ops import transform

from assign_rgct_populations import TO_WORKING, read_populations


PREFIX = "window.RGCT_2016_TRACES="


def read_asset(path: Path) -> dict[str, Any]:
    source = path.read_text(encoding="utf-8").strip()
    if not source.startswith(PREFIX) or not source.endswith(";"):
        raise ValueError(f"{path} is not a {PREFIX[:-1]} JavaScript asset")
    value = json.loads(source[len(PREFIX) : -1])
    if value.get("type") != "FeatureCollection":
        raise ValueError("Trace asset is not a GeoJSON FeatureCollection")
    return value


def validate(
    collection: dict[str, Any], populations: dict[str, Any], pdf_path: Path | None
) -> list[str]:
    errors: list[str] = []
    features = collection.get("features")
    if not isinstance(features, list):
        return ["FeatureCollection.features is not an array"]

    expected_ids = set(populations)
    actual_ids: list[str] = []
    source_piece_ids: list[str] = []
    parent_ranges: dict[str, list[tuple[float, float, str]]] = defaultdict(list)
    strong_piece_ids: list[str] = []
    strong_piece_parent_ids: list[str] = []
    strong_fishids: set[str] = set()
    strong_piece_km = 0.0
    projected_total_km = 0.0
    within_5pct_count = 0
    within_10pct_count = 0
    allowed_confidence = {"high", "medium", "low"}
    confidence_counts = {level: 0 for level in sorted(allowed_confidence)}

    for index, feature in enumerate(features):
        properties = feature.get("properties") or {}
        cpid = str(properties.get("cpid") or "")
        actual_ids.append(cpid)
        label = cpid or f"feature[{index}]"

        if cpid not in expected_ids:
            errors.append(f"{label}: unknown or missing CPID")
        if str(feature.get("id") or "") != cpid:
            errors.append(f"{label}: feature.id does not equal properties.cpid")
        confidence = properties.get("confidence")
        if confidence not in allowed_confidence:
            errors.append(f"{label}: invalid confidence {confidence!r}")
        else:
            confidence_counts[confidence] += 1
        if "cpids" in properties:
            errors.append(
                f"{label}: ambiguous 'cpids' field; use cpid, associated_cpids, or alternative_cpids"
            )
        if not isinstance(properties.get("provenance"), str) or not properties["provenance"].strip():
            errors.append(f"{label}: provenance is missing")
        if not isinstance(properties.get("ambiguity_notes", []), list):
            errors.append(f"{label}: ambiguity_notes is not an array")

        alternatives = properties.get("alternative_cpids", [])
        if alternatives is None:
            alternatives = []
        if not isinstance(alternatives, list):
            errors.append(f"{label}: alternative_cpids is not an array")
        else:
            bad = [item for item in alternatives if item not in expected_ids or item == cpid]
            if bad:
                errors.append(f"{label}: invalid alternative CPIDs {bad}")

        if "source_segment_ids" in properties or "source_segment_count" in properties:
            errors.append(f"{label}: stale source_segment_* schema; use source_piece_*")
        ids = properties.get("source_piece_ids", [])
        ranges = properties.get("source_piece_ranges", [])
        parent_ids = properties.get("source_parent_segment_ids", [])
        if not isinstance(ids, list):
            errors.append(f"{label}: source_piece_ids is not an array")
            ids = []
        else:
            ids = [str(item) for item in ids]
            source_piece_ids.extend(ids)
            if properties.get("source_piece_count") != len(ids):
                errors.append(
                    f"{label}: source_piece_count does not match {len(ids)} listed IDs"
                )
        if not isinstance(ranges, list) or len(ranges) != len(ids):
            errors.append(f"{label}: source_piece_ranges does not align with piece IDs")
            ranges = []
        if not isinstance(parent_ids, list):
            errors.append(f"{label}: source_parent_segment_ids is not an array")
            parent_ids = []
        else:
            parent_ids = [str(item) for item in parent_ids]
            if len(parent_ids) != len(set(parent_ids)):
                errors.append(f"{label}: duplicate source parent IDs within feature")
            if properties.get("source_parent_segment_count") != len(parent_ids):
                errors.append(f"{label}: source_parent_segment_count is incorrect")

        range_parents: set[str] = set()
        for piece_index, value in enumerate(ranges):
            if not isinstance(value, dict):
                errors.append(f"{label}: invalid source piece range at index {piece_index}")
                continue
            piece_id = str(value.get("piece_id") or "")
            parent_id = str(value.get("parent_source_id") or "")
            start = value.get("start_fraction")
            end = value.get("end_fraction")
            if piece_index >= len(ids) or piece_id != ids[piece_index]:
                errors.append(f"{label}: piece range order/ID mismatch at index {piece_index}")
            if not parent_id or not (
                piece_id == parent_id or piece_id.startswith(parent_id + "#part")
            ):
                errors.append(f"{label}: invalid parent relationship for {piece_id!r}")
            if not all(isinstance(number, (int, float)) and math.isfinite(number) for number in (start, end)):
                errors.append(f"{label}: non-finite range for {piece_id!r}")
                continue
            start, end = float(start), float(end)
            if not 0.0 <= start < end <= 1.0:
                errors.append(f"{label}: invalid range {start}-{end} for {piece_id!r}")
                continue
            range_parents.add(parent_id)
            parent_ranges[parent_id].append((start, end, piece_id))
        if set(parent_ids) != range_parents:
            errors.append(f"{label}: parent ID list does not match piece ranges")

        strong_ids = properties.get("strong_fishid_piece_ids", [])
        if not isinstance(strong_ids, list):
            errors.append(f"{label}: strong_fishid_piece_ids is not an array")
            strong_ids = []
        else:
            strong_ids = [str(item) for item in strong_ids]
            if len(strong_ids) != len(set(strong_ids)) or not set(strong_ids) <= set(ids):
                errors.append(f"{label}: invalid strong FishID piece references")
            strong_piece_ids.extend(strong_ids)
            parent_for_piece = {
                str(value.get("piece_id")): str(value.get("parent_source_id"))
                for value in ranges
                if isinstance(value, dict)
            }
            strong_piece_parent_ids.extend(
                parent_for_piece[item] for item in strong_ids if item in parent_for_piece
            )
        fishids = properties.get("strong_fishids", [])
        if not isinstance(fishids, list) or any(
            not re.fullmatch(r"\d{8}cd\d{3}", str(item)) for item in fishids
        ):
            errors.append(f"{label}: invalid strong_fishids")
        else:
            strong_fishids.update(map(str, fishids))
        anchors = properties.get("anchor_source_piece_ids", [])
        if not isinstance(anchors, list) or not set(map(str, anchors)) <= set(ids):
            errors.append(f"{label}: invalid anchor piece references")

        try:
            geometry = shape(feature["geometry"])
        except Exception as exc:  # Shapely supplies the actionable detail.
            errors.append(f"{label}: invalid geometry ({exc})")
            continue
        if geometry.is_empty or geometry.geom_type not in {"LineString", "MultiLineString"}:
            errors.append(f"{label}: expected non-empty line geometry")
            continue
        if not geometry.is_valid:
            errors.append(f"{label}: invalid line geometry")
        raw_geometry = feature.get("geometry") or {}
        if raw_geometry.get("type") != "MultiLineString" or len(
            raw_geometry.get("coordinates", [])
        ) != len(ids):
            errors.append(f"{label}: geometry parts do not align 1:1 with piece IDs")
        min_x, min_y, max_x, max_y = geometry.bounds
        if not (-108.5 <= min_x <= max_x <= -104.0 and 33.0 <= min_y <= max_y <= 39.5):
            errors.append(f"{label}: geometry bounds are outside the RGCT map extent")
        projected_km = transform(TO_WORKING.transform, geometry).length / 1000.0
        projected_total_km += projected_km
        recorded = properties.get("extracted_km")
        if not isinstance(recorded, (int, float)) or not math.isfinite(recorded):
            errors.append(f"{label}: extracted_km is missing or non-finite")
        elif abs(projected_km - recorded) > 0.002:
            errors.append(
                f"{label}: geometry length {projected_km:.6f} km != recorded {recorded:.6f} km"
            )

        if raw_geometry.get("type") == "MultiLineString":
            for piece_id, coordinates in zip(ids, raw_geometry.get("coordinates", [])):
                if piece_id in strong_ids:
                    try:
                        strong_piece_km += transform(
                            TO_WORKING.transform,
                            shape({"type": "LineString", "coordinates": coordinates}),
                        ).length / 1000.0
                    except Exception as exc:
                        errors.append(f"{label}: invalid strong piece {piece_id} ({exc})")

        population = populations.get(cpid)
        recorded_expected = properties.get("expected_km")
        if population and (
            not isinstance(recorded_expected, (int, float))
            or not math.isfinite(recorded_expected)
            or abs(recorded_expected - population.expected_km) > 0.001
        ):
            errors.append(f"{label}: expected_km does not match index.html")
        if population:
            computed_error_pct = 100.0 * (
                projected_km - population.expected_km
            ) / population.expected_km
            recorded_error_pct = properties.get("length_error_pct")
            if not isinstance(recorded_error_pct, (int, float)) or abs(
                computed_error_pct - recorded_error_pct
            ) > 0.01:
                errors.append(f"{label}: length_error_pct is inconsistent")
            within_5pct_count += abs(computed_error_pct) <= 5.0
            within_10pct_count += abs(computed_error_pct) <= 10.0

    duplicates = sorted({item for item in actual_ids if actual_ids.count(item) > 1})
    missing = sorted(expected_ids - set(actual_ids))
    if duplicates:
        errors.append(f"duplicate CPIDs: {duplicates}")
    if missing:
        errors.append(f"missing CPIDs: {missing}")
    if len(features) != len(populations):
        errors.append(f"feature count {len(features)} != population count {len(populations)}")

    summary = collection.get("summary") or {}
    recorded_total = summary.get("extracted_km")
    if not isinstance(recorded_total, (int, float)) or abs(projected_total_km - recorded_total) > 0.002:
        errors.append(
            f"geometry total {projected_total_km:.6f} km != summary {recorded_total!r}"
        )
    if summary.get("population_count") != len(populations):
        errors.append("summary.population_count is incorrect")
    if summary.get("confidence_counts") != confidence_counts:
        errors.append(
            f"summary confidence counts {summary.get('confidence_counts')!r} "
            f"!= actual {confidence_counts!r}"
        )
    if summary.get("geometry_assigned_exactly_once") is not True:
        errors.append("summary does not confirm exact-once source assignment")
    if summary.get("source_parent_segments_partitioned_without_loss") is not True:
        errors.append("summary does not confirm lossless source partitioning")
    if len(source_piece_ids) != len(set(source_piece_ids)):
        errors.append("source_piece_ids contains duplicates")
    if summary.get("source_piece_count") != len(source_piece_ids):
        errors.append(
            f"listed source pieces {len(source_piece_ids)} != summary count "
            f"{summary.get('source_piece_count')!r}"
        )
    if summary.get("source_segment_count") != len(parent_ranges):
        errors.append(
            f"source parents {len(parent_ranges)} != summary count "
            f"{summary.get('source_segment_count')!r}"
        )
    partitioned_count = 0
    for parent_id, intervals in sorted(parent_ranges.items()):
        intervals.sort()
        if len(intervals) > 1:
            partitioned_count += 1
        if abs(intervals[0][0]) > 1e-9 or abs(intervals[-1][1] - 1.0) > 1e-9:
            errors.append(f"{parent_id}: piece ranges do not span [0,1]")
        for previous, current in zip(intervals, intervals[1:]):
            if abs(previous[1] - current[0]) > 1e-9:
                errors.append(f"{parent_id}: piece ranges have a gap or overlap")
    if summary.get("partitioned_source_segment_count") != partitioned_count:
        errors.append("summary.partitioned_source_segment_count is incorrect")
    if summary.get("within_5pct_count") != within_5pct_count:
        errors.append("summary.within_5pct_count is incorrect")
    if summary.get("within_10pct_count") != within_10pct_count:
        errors.append("summary.within_10pct_count is incorrect")

    assignment = collection.get("assignment") or {}
    if assignment.get("manual_overrides") != 0:
        errors.append("assignment.manual_overrides must be zero")
    if assignment.get("source_piece_ids_embedded") is not True:
        errors.append("assignment does not confirm embedded piece IDs")
    if assignment.get("source_parent_segment_ids_embedded") is not True:
        errors.append("assignment does not confirm embedded parent IDs")
    constraints = assignment.get("strong_fishid_constraints") or {}
    if constraints.get("enabled") is not True:
        errors.append("strong FishID constraints are not enabled")
    if len(strong_piece_ids) != len(set(strong_piece_ids)):
        errors.append("strong FishID piece IDs contain duplicates")
    if summary.get("strong_fishid_constraint_piece_count") != len(strong_piece_ids):
        errors.append("summary strong FishID piece count is incorrect")
    if summary.get("strong_fishid_constraint_parent_segment_count") != len(
        set(strong_piece_parent_ids)
    ):
        errors.append("summary strong FishID parent count is incorrect")
    if summary.get("strong_fishid_constraint_fishid_count") != len(strong_fishids):
        errors.append("summary strong FishID count is incorrect")
    summary_strong_km = summary.get("strong_fishid_constraint_km")
    if not isinstance(summary_strong_km, (int, float)) or not math.isfinite(
        summary_strong_km
    ) or abs(summary_strong_km - strong_piece_km) > 0.002:
        errors.append("summary strong FishID kilometres are incorrect")
    if constraints.get("accepted_piece_count") != len(strong_piece_ids):
        errors.append("constraint accepted-piece count is incorrect")
    if constraints.get("accepted_parent_segment_count") != len(set(strong_piece_parent_ids)):
        errors.append("constraint accepted-parent count is incorrect")
    accepted_km = constraints.get("accepted_km")
    if not isinstance(accepted_km, (int, float)) or not math.isfinite(
        accepted_km
    ) or abs(accepted_km - strong_piece_km) > 0.002:
        errors.append("constraint accepted kilometres are incorrect")
    partial_count = sum("#part" in item for item in strong_piece_ids)
    if constraints.get("accepted_partial_interval_count") != partial_count:
        errors.append("constraint partial-interval count is incorrect")
    if constraints.get("accepted_whole_segment_count") != len(strong_piece_ids) - partial_count:
        errors.append("constraint whole-segment count is incorrect")
    if constraints.get("hard_constraint_violation_count") != 0 or summary.get(
        "hard_constraint_violation_count"
    ) != 0:
        errors.append("hard FishID constraint violation recorded")
    if not re.fullmatch(
        r"[0-9a-f]{64}", str(constraints.get("accepted_constraints_sha256") or "")
    ):
        errors.append("accepted constraints SHA-256 is invalid")

    source_pdf = str(collection.get("source_pdf") or "")
    if source_pdf and Path(source_pdf).name != source_pdf:
        errors.append("source_pdf exposes a filesystem path instead of a basename")
    if pdf_path:
        digest = hashlib.sha256(pdf_path.read_bytes()).hexdigest()
        if digest != collection.get("source_pdf_sha256"):
            errors.append("source PDF SHA-256 does not match the asset")
    elif not re.fullmatch(r"[0-9a-f]{64}", str(collection.get("source_pdf_sha256") or "")):
        errors.append("source PDF SHA-256 is invalid")
    return errors


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Validate rgct_2016_traces.js")
    parser.add_argument("asset", type=Path, nargs="?", default=Path("rgct_2016_traces.js"))
    parser.add_argument("--index", type=Path, default=Path("index.html"))
    parser.add_argument("--pdf", type=Path, help="optionally verify the source PDF hash")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    for path in (args.asset, args.index, args.pdf):
        if path is not None and not path.is_file():
            raise SystemExit(f"Input does not exist: {path}")
    try:
        collection = read_asset(args.asset)
        populations = read_populations(args.index)
        errors = validate(collection, populations, args.pdf)
    except (json.JSONDecodeError, OSError, ValueError) as exc:
        raise SystemExit(f"Validation failed: {exc}") from exc
    if errors:
        print("Validation failed:")
        for error in errors:
            print(f"- {error}")
        return 1
    summary = collection["summary"]
    confidence = summary.get("confidence_counts", {})
    print(
        f"OK: {len(collection['features'])} populations, "
        f"{summary['source_segment_count']} source lines / "
        f"{summary['source_piece_count']} pieces, "
        f"{summary['extracted_km']:.2f} km, confidence={confidence}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
