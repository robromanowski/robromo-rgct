# robromo-rgct

Interactive explorer for the **Rio Grande Cutthroat Trout (RGCT) 2016 Range-Wide Status Assessment**
(Bakevich, Paggen & Felt 2019): a filterable data table and Leaflet map of the
occupied reaches drawn in the assessment.

Live: https://rgct.robromo.dev

## What's here

- `index.html` — the standalone app, population/stream table, filters, and map
- `rgct_2016_traces.js` — the only geometry rendered as 2016 occupied habitat
- `nhd_traces.js` — named USGS NHD flowlines used only to corroborate marker placement
- `rgct_portfolio.js` — legacy 2009 population geometry retained as a reconstruction seed, not rendered
- `scripts/extract_rgct_geopdf.py` — extracts the Appendix A `Conservation Population` vector layer
- `scripts/analyze_fishid_crosswalk.py` — derives conservative CPID/FishID constraints from public legacy events
- `scripts/assign_rgct_populations.py` — attributes extracted map lines to all 129 CPIDs and records uncertainty
- `scripts/validate_rgct_asset.py` — independently checks the committed browser asset and source hash
- `scripts/FISHID_CROSSWALK_AUDIT.md` — FishID evidence, conflicts, and unresolved boundaries
- `DATA_SOURCES.md` — detailed provenance, source links, limitations, and reuse cautions

The app is a static site with no runtime build step.

`MAPBOX_TOKEN` in `index.html` is intentionally a browser/public (`pk.`)
token. Restrict its allowed URLs to `rgct.robromo.dev` (and any local preview
origins you need) in the Mapbox account; leaving it blank falls back to the
free topographic/Esri basemaps.

## Stream reconstruction

The assessment PDF is an Esri GeoPDF, not a flat scanned map. Its 16 Appendix
A basin maps preserve georeferencing and the red occupied-reach linework as a
named vector layer. The extractor uses those embedded controls rather than
image tracing or stream-name matching. With the checked settings it recovers
1,207.85 km against 1,212.0 km summed from Appendix A (99.66%); every basin is
within 1.4% of its reported total.

The map geometry is therefore much stronger than the previous named-NHD
approximation. Named NHD lines now corroborate marker placement but are never
rendered as occupied habitat. A remaining limitation is that the PDF does not encode every
boundary between adjacent conservation populations or every FishID-to-line
relationship. Those assignments combine PDF labels, reported lengths, and
legacy population/route-event evidence. Every original vector is retained;
22 source lines are deterministically partitioned where strong FishID evidence
crosses a population boundary. The production result has all 129 populations,
124 within 5% and 127 within 10% of their reported lengths, with 107 high-, 21
medium-, and one low-confidence population assignment. Each feature carries
heuristic population-assignment confidence and ambiguity metadata; it does not
claim exact endpoint confidence and is not represented as an official export
of the interagency RGCT database.

## Regenerating the trace asset

Python 3 plus `PyMuPDF`, `pyproj`, and `Shapely` are required. Replace the PDF
path below with a local copy of the 2016 assessment:

```powershell
python -m pip install -r scripts\requirements.txt
python scripts\extract_rgct_geopdf.py "C:\path\to\RGCT-Status-Assessment-2016.pdf" scripts\_tmp_rgct_extracted.geojson --force
$hanksUrl = 'https://services1.arcgis.com/754BERmVIq3RqSf8/arcgis/rest/services/Hanks_RGCT/FeatureServer/0/query?where=1%3D1&outFields=cpID%2CfshID%2CNAME&returnGeometry=true&outSR=4326&f=geojson'
Invoke-WebRequest -Uri $hanksUrl -OutFile scripts\_tmp_hanks.geojson
python scripts\analyze_fishid_crosswalk.py --hanks scripts\_tmp_hanks.geojson --geopdf scripts\_tmp_rgct_extracted.geojson --output scripts\_tmp_fishid_crosswalk_report.json --force
python scripts\assign_rgct_populations.py scripts\_tmp_rgct_extracted.geojson scripts\_tmp_rgct_assigned.geojson --pdf "C:\path\to\RGCT-Status-Assessment-2016.pdf" --fishid-report scripts\_tmp_fishid_crosswalk_report.json --js-output rgct_2016_traces.js --report scripts\_tmp_rgct_assignment_report.json --force
python scripts\validate_rgct_asset.py --pdf "C:\path\to\RGCT-Status-Assessment-2016.pdf"
```

The generated JavaScript assigns a GeoJSON FeatureCollection to
`window.RGCT_2016_TRACES`, so the app still works when opened directly from
disk. Temporary extraction/report files are ignored by Git; the browser asset
is versioned. The public 2007 service supplies assignment evidence only; none
of its coordinates are copied into the browser asset. See the FishID audit for
the exact evidence thresholds and limitations.

## Primary data sources

- Population attributes and occupied-map vectors: 2016 range-wide assessment
- Hydrographic corroboration: USGS/NMED NHD, including the 2016-06-30 New Mexico service
- Population assignment cross-check: public 2007 RGCT route events and 2009 conservation portfolio
- Current comparison overlay: NMDGF Special Trout Waters
- Basemaps: Mapbox Outdoors, OpenTopoMap, and Esri

See [DATA_SOURCES.md](DATA_SOURCES.md) for exact services and the provenance hierarchy.
