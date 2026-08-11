# RGCT stream-trace data sources and provenance

This document records the best sources found for reconstructing the occupied
stream reaches shown in the *Range-Wide Status of Rio Grande Cutthroat Trout:
2016* assessment. It separates verified source facts from reconstruction
inferences. Links and service counts were checked on 2026-08-11.

## 1. Authoritative 2016 assessment

- NMDGF download page: [RGCT Status Assessment 2016](https://wildlife.dgf.nm.gov/download/rgct-status-assessment-2016/)
- Stable public-record copy: [assessment PDF](https://downloads.regulations.gov/FWS-R2-ES-2024-0193-0003/attachment_34.pdf)
- Mapping protocol used by the earlier range-wide assessment: [2007 RGCT protocol](https://downloads.regulations.gov/FWS-R2-ES-2024-0193-0003/attachment_18.pdf)
- Earlier assessment methods and NHD limitations: [2008 assessment](https://downloads.regulations.gov/FWS-R2-ES-2024-0193-0003/attachment_15.pdf)

**Verified facts:** The 2016 assessment reports data gathered through the end
of 2016, entered into the database in 2017, and subsequently reviewed. It
reports 129 conservation populations occupying 1,210 km. Appendix A maps each
population by HUC8 and depicts occupied reaches in red.

The local source PDF with SHA-256
`b46e9172261b2b16b602dc3792388539c09574db8671c1a7f8b5e6b99dc4e87c` is an
Esri ArcMap 10.2.2 GeoPDF. All 16 Appendix A basin maps retain a named
`Conservation Population` optional-content layer containing vector red
centerlines. Their main-map viewports contain `/Measure`, `/GPTS`, `/LPTS`,
and WKT controls for NAD83 / UTM zone 13N. The PDF also retains separate
historic-distribution, barrier, HUC, and label layers.

The documented mapping protocol used an NRIS event-creation tool to reference
population segments against the NHD stream network. The earlier assessment
used 1:24,000 NHD where available and some 1:100,000 NHD, and explicitly noted
that some occupied perennial channels were absent from the available NHD.

**Inference:** The Appendix A red vectors are therefore evidence of NHD-based
linear events, not arbitrary freehand stream sketches. They recover the
selected routes closely, although their PDF-export quantization does not make
them identical to the unpublished source event geometry.

### Extracting the Appendix A lines

The reproducible extractor is [`scripts/extract_rgct_geopdf.py`](scripts/extract_rgct_geopdf.py).
It selects the named vector layer, chooses each page's main geographic
viewport, clips ArcMap's off-frame paths, transforms through the embedded CRS,
and removes the export's 0.24-point stair-step quantization. With its default
settings it recovers 1,207.85 of the 1,212.0 km summed from Appendix A
(99.66%); every basin is within 1.4% of its tabulated total. The remaining
difference includes rounded table values and endpoint/generalization effects.

Population and component-stream attribution still requires the Appendix
`cp###` labels, FishIDs, legacy route events, topology, and reported lengths.
Treat endpoints as map-derived unless corroborated by the source database.

The production assignment retains all 824 merged GeoPDF source lines. It
partitions 22 parents at 33 conservative legacy-evidence intervals, yielding
864 pieces without changing the total 1,207.85 km. All 129 CPIDs receive
geometry; 124 are within 5% and 127 within 10% of the Appendix table lengths.
Confidence is 107 high, 21 medium, and one low. The low-confidence case is
`13010002cp020` (1.322 mapped versus 0.8 reported km), which has no usable
legacy route evidence and is intentionally disclosed rather than trimmed to
an invented endpoint.

The FishID crosswalk method and its rejected/conflicting cases are documented
in [`scripts/FISHID_CROSSWALK_AUDIT.md`](scripts/FISHID_CROSSWALK_AUDIT.md).
It supports complete route evidence for 142 of 187 FishIDs and constrains
946.562 km of the red PDF geometry. The public legacy coordinates are used
only to choose or validate ownership; the shipped coordinates remain the 2016
GeoPDF vectors.

## 2. Why name matching misses real streams

NHD geometry and fish-population records are separate datasets. An agency can
know a local stream or population name without that name being an official
GNIS name attached to every NHD segment.

The USGS [NHD feature-class dictionary](https://www.usgs.gov/ngp-standards-and-specifications/national-hydrography-dataset-nhd-data-dictionary-feature-classes)
states that `GNIS_ID` is null when no name is associated and documents
`ReachCode` as the 14-digit route identifier. USGS also explains that NHD
displays official names linked to GNIS; local, historic, and alternate names
may differ: [Hydrography and Geographic Names](https://www.usgs.gov/national-hydrography/hydrography-and-geographic-names).

**Verified REST result:** In the official New Mexico 2016 NHD line service
described below, perennial stream/river features (`FCode = 46006`) comprise
51,574 segments. Of those, 15,604 have no `GNIS_Name`: **30.3% are unnamed**
and only 69.7% are name-addressable.

That percentage makes a roughly 74% name-match result unsurprising, but it is
not proof that every unmatched RGCT record is one of those unnamed segments:
the NHD statistic is segment-weighted, while the application match rate may be
population- or stream-weighted. Other failure modes include spelling and
variant names, duplicated names, tributary branches, changed NHD identifiers,
and channels absent from the historical NHD.

Consequently, `GNIS_Name` should be a clue, not the primary join key. Prefer
source `cpID`, NHD route/reach identifiers and measures, HUC, geometry,
topology, reported length, and confluence/barrier context.

## 3. Public occupied-reach services

### 2007 Hanks RGCT route events

- [ArcGIS item](https://www.arcgis.com/home/item.html?id=67f3bb66e68e4ca1ba967258a0027468)
- [FeatureServer](https://services1.arcgis.com/754BERmVIq3RqSf8/arcgis/rest/services/Hanks_RGCT/FeatureServer)
- [Layer 0: `RGCT_ConPop_2007`](https://services1.arcgis.com/754BERmVIq3RqSf8/arcgis/rest/services/Hanks_RGCT/FeatureServer/0)
- [Layer 1: `RGCT_CurDist_2007`](https://services1.arcgis.com/754BERmVIq3RqSf8/arcgis/rest/services/Hanks_RGCT/FeatureServer/1)

**Verified facts:** Layer 0 is a public polyline service with 662 segments and
121 unique `cpID` values. Its fields include `rid`, `fmeas`, `tmeas`, `cpID`,
`fshID`, `HUC8`, `STATE`, `Status`, `Map_Code`, `NAME`, and `strahler`. Partial
`fmeas`/`tmeas` values occur, so the data describe subsections of routes rather
than only whole named streams. Layer 1 contains 738 current-distribution
segments and additional assessment attributes.

**Inference:** The layer name, 2007 date, linear-event fields, and documented
NRIS/NHD workflow strongly indicate that this is a public copy or derivative
of the earlier interagency assessment GIS. A 14-digit `rid` is consistent with
an NHD reach/route key, but it should be verified against the appropriate
historical NHD before being treated as an exact foreign key. This is not a
2016 snapshot.

### 2009 Trout Unlimited conservation portfolio

- [ArcGIS item](https://www.arcgis.com/home/item.html?id=e800f390ed98492a934179975fdfa0f6)
- [FeatureServer](https://services1.arcgis.com/754BERmVIq3RqSf8/arcgis/rest/services/RGCT_Conservation_Portfolio/FeatureServer)
- [Layer 0: RGCT Conservation Portfolio 2009](https://services1.arcgis.com/754BERmVIq3RqSf8/arcgis/rest/services/RGCT_Conservation_Portfolio/FeatureServer/0)

**Verified facts:** Layer 0 contains 121 population polylines. Useful fields
include `CPID`, `SUM_KM`, `POP09`, `HUC4`, `HUC8`, `PORTFOL_ID`, `RESILIENT`,
and `REDUNDANT`. It does not expose stream names or NHD route measures.

**Inference:** This layer is best used as a population-level cross-check for
the 2007 route-event layer. Neither public legacy layer can be copied blindly
into a 2016 product: populations, endpoints, status, or identifiers may have
changed between assessments.

## 4. Official same-era New Mexico hydrography

- [NMED/USGS NHD High Resolution for New Mexico, 2016-06-30](https://mercator.env.nm.gov/server/rest/services/usgs/nhd/MapServer)
- [Line layer metadata](https://mercator.env.nm.gov/server/rest/services/usgs/nhd/MapServer/1)
- [Line query endpoint](https://mercator.env.nm.gov/server/rest/services/usgs/nhd/MapServer/1/query)

**Verified facts:** This official NMED service is dated 2016-06-30, closely
matching the assessment year. The polyline layer exposes identifiers and
network attributes including `Permanent_Identifier`, `GNIS_ID`, `GNIS_Name`,
`ReachCode`, `FType`, `FCode`, `NHDPlusID`, nodes, hydrosequence, level path,
length, elevation, slope, and flow attributes. It supports JSON, GeoJSON, and
PBF queries.

This is the preferred base network for recovering New Mexico routes from the
2016 maps. Do not silently substitute a current NHD or 3DHP line when the goal
is to reproduce a 2016 state. Route identifiers and geometry can change
between hydrography releases. Current USGS hydrography is available through
[3DHP](https://www.usgs.gov/3d-hydrography-program/access-3dhp-data-products)
and should be labeled as a later proxy when used to fill a historical gap.

## 5. Reconstruction and provenance hierarchy

Use the highest available tier for each population or segment, and store the
tier in the output rather than combining sources without attribution.

1. **Authoritative 2016 database export.** Request the 2016/2017 snapshot from
   NMDGF, CPW, or the RGCT Conservation Team, ideally as polylines or as the
   route layer plus `cpID`, `rid`/`ReachCode`, `fmeas`, `tmeas`, map code,
   HUC, status, and source date.
2. **Appendix GeoPDF vector.** Use the georeferenced 2016 red vector directly,
   preserving its PDF source ID, page, transformation, attribution evidence,
   and boundary confidence. This is the tier used by the current app.
3. **Verified unchanged legacy event.** Use the 2007 NHD event geometry only
   after the 2016 Appendix and attributes support that the route/endpoints did
   not change. Record the legacy source and the evidence for the crosswalk.
4. **Map-constrained 2016 NHD route.** Extract/georeference the Appendix red
   stroke and solve for a connected path on the 2016-06-30 NHD network. Record
   fit error, length difference, control points, and endpoint confidence.
5. **Later-network proxy.** Use current 3DHP/NHD or another authoritative
   network only when the historical line is absent. Retain the source vintage
   and explain the substitution.
6. **Manual approximation.** Digitize only when no network geometry exists.
   Label it approximate and do not represent its endpoints as surveyed facts.

A practical provenance field might use values such as `official_2016_event`,
`appendix_geopdf_vector`, `legacy_event_verified`,
`appendix_snapped_2016_nhd`, `later_network_proxy`, and
`manual_approximation`. Keep source URLs, access dates, original identifiers,
and transformation notes alongside every derived geometry.

## 6. Licensing, sensitivity, and permission

- Public ArcGIS access is not the same as a redistribution license. The public
  Hanks and TU items do not currently state a clear reuse license or copyright
  grant. Obtain written permission before shipping their geometry in a public
  derivative dataset.
- The assessment is publicly downloadable, but that alone does not establish
  permission to republish extracted cartography. Cite it and ask NMDGF about
  reuse of derived linework.
- NHD is U.S. government hydrography, but preserve the USGS/NMED source,
  release date, identifiers, and service metadata in all derived outputs.
- An export from the interagency RGCT Database may include state, federal,
  tribal, private-land, or biologically sensitive location data. Ask the data
  owner which records may be displayed and whether generalization or redaction
  is required.
- Keep raw licensed/restricted source data separate from publishable derived
  assets. Record permission terms rather than inferring them from an endpoint
  being reachable without authentication.

The central unresolved dependency is the unpublished 2016/2017 database
snapshot. PDF/NHD reconstruction is defensible for filling gaps, but it should
remain visibly distinct from agency-supplied occupied-reach geometry.
