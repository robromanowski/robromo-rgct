# robromo-rgct

Interactive explorer for the **Rio Grande Cutthroat Trout (RGCT) 2016 Range-Wide Status Assessment**
(Bakevich, Paggen & Felt 2019) — a filterable/sortable data table plus a real basemap with
per-stream occupied-habitat traces.

Live: https://rgct.robromo.dev

## What's here
- `index.html` — the entire standalone app (neubrutalist UI, Leaflet map, data table, favorites)
- `nhd_traces.js` — embedded stream-course geometry (USGS NHD flowlines + WNTI occupied-habitat lines)

## Data sources
- Population/stream attributes: Bakevich, Paggen & Felt (2019), RGCT status assessment
- Stream courses: USGS National Hydrography Dataset (NHD)
- Authoritative occupied reaches (where available): Western Native Trout Initiative (WNTI)
- Special Trout Waters overlay: New Mexico Dept. of Game & Fish
- Basemaps: Mapbox Outdoors, OpenTopoMap, Esri

Static site, no build step — just HTML/JS served via GitHub Pages.
