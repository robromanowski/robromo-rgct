# 2016 FishID crosswalk audit

This audit asks a narrower question than the GeoPDF extraction: which of the
2016 catalog's stream/FishID reaches can be attributed from the public 2007
route events without pretending that an old line is the 2016 source geometry?

The answer is: most FishIDs have strong legacy evidence, but the old layer does
not resolve all 2016 additions, trims, splits, or row-level boundaries.  The app
should continue to publish only the red 2016 GeoPDF coordinates.  The Hanks
layer is suitable as a crosswalk/validation input, not as a redistributed
geometry asset.

## Inputs and method

- Current catalog: `index.html` (129 CPIDs, 227 table rows, 187 unique FishIDs,
  1,212.0 expected km).
- 2016 geometry: `extract_rgct_geopdf.py` output, restricted to the 824
  `stage=merged` red-vector features.
- Legacy attributes: the public 2007
  [`Hanks_RGCT` route-event layer](https://services1.arcgis.com/754BERmVIq3RqSf8/arcgis/rest/services/Hanks_RGCT/FeatureServer/0)
  (662 features, 121 CPIDs, 161 FishIDs).
- Working CRS: NAD83 / UTM zone 13N (EPSG:26913).
- Geometry validation: length-weighted samples every 40 m; a legacy route is
  considered aligned when at least 90% of samples are within 100 m of any red
  2016 line in the same HUC8.  This deliberately tests against the raw red
  network rather than accepting the provisional CPID assignment as truth.

The high-confidence set is unchanged with a stricter 50 m tolerance.  The
100 m default accommodates the GeoPDF's map-scale quantization and avoids
turning small georeferencing offsets into false negatives.

Reproduce the report (the downloaded service response and generated report are
ignored temporary files):

```powershell
python scripts/analyze_fishid_crosswalk.py `
  --hanks scripts/_tmp_hanks.geojson `
  --geopdf scripts/_tmp_rgct_extracted.geojson `
  --assigned scripts/_tmp_rgct_assigned.geojson `
  --output scripts/_tmp_fishid_crosswalk_report.json `
  --force
```

## Results

The literal CPID+FishID join finds 151 of 187 current FishIDs (80.7%), covering
175 of 227 rows (77.1%) and 1,000.8 of 1,212.0 expected km (82.6%).  Identifier
matching alone is not the final test:

- 144 of the 151 exact-key groups have at least 90% spatial alignment to the
  raw red 2016 network; 143 have at least 99% alignment.
- 139 exact-key groups also retain length within 5% of the 2016 catalog.
- Three more full FishIDs are recoverable by a unique NAME-based partition of
  an older grouped route: South Fork Cat Creek (`13010002cd036`), West Indian
  Creek (`13010002cd021`), and South Fork West Indian Creek
  (`13010002cd037`).  Their old named subroutes agree with 2016 lengths within
  1% and spatially align with the red linework.

That yields this evidence hierarchy:

| Assessment | FishIDs | Rows | Expected km | Share of 1,212 km |
| --- | ---: | ---: | ---: | ---: |
| Full exact key | 139 | 161 | 929.5 | 76.7% |
| Full unique-name partition | 3 | 3 | 22.5 | 1.9% |
| Partial exact key | 4 | 5 | 22.8 | 1.9% |
| Partial FishID moved to a new CPID | 3 | 11 | 39.2 | 3.2% |
| Conflicting or weak legacy evidence | 8 | 9 | 42.3 | 3.5% |
| No legacy route evidence | 30 | 38 | 155.7 | 12.8% |

In total, 142 FishIDs / 164 rows / 952.0 km have defensible full-route
crosswalk evidence.  Seven more FishIDs have a defensible legacy core, but the
old route does not fix the 2016 endpoint or extension.

The report also converts the full-route evidence into conservative ownership
seeds for the unmodified PDF geometry.  It emits 606 unique
`pNNN-merged-*` segments (893.839 km) where one FishID route is within 50 m for
at least 90% of segment samples, is the nearest route for at least 90%, and is
the only route inside 50 m for at least 90%.  Each whole segment appears at
most once; ambiguous or cross-boundary segments are omitted.  The top-level
`strong_red_segment_constraints` records contain only the PDF source ID,
target CPID/FishID, red length, and validation fractions--no legacy
coordinates.

For merged lines that cross a supported boundary, 33 non-overlapping partial
constraints cover 52.722 km on 22 source segments.  Each
`strong_partial_red_segment_constraints` record carries an orientation-aware
`start_fraction` and `end_fraction` along the stored PDF LineString, plus a
roughly 40 m boundary-resolution warning.  Whole and partial anchors together
constrain 946.562 km on 628 source segments, and every one of the 142
high-evidence FishIDs has at least one anchor.

## Partial and conflicting cases

The partial exact-key cases are:

- `13010002cd017` Torcido Creek: the old continuous 13.229 km route was split
  into current `cd017` (6.9 km) and `cd051` (6.3 km).  Names and the red line do
  not reveal which point on that continuous route is the new FishID boundary.
- `13010002cd010` Alamosito Creek: old 5.635 km versus current 4.9 km.
- `13020202cd001` Rio Cebolla: old 7.251 km versus current 6.7 km.
- `13060001cd012` Macho Creek: old 3.383 km versus current 4.3 km.

Three FishIDs retain their identity after a CPID move, but gained substantial
2016 extensions: `13010002cd025` Placer Creek (13.367 to 18.6 km),
`13010002cd027` Middle/South Fork Placer (8.190 to 14.5 km), and
`13020101cd051` Rio de la Cebolla (3.453 to 6.1 km).

The eight conflict/weak cases are:

- `13010002cd003` Cat Creek
- `13010002cd001` Jim Creek
- `13010002cd024` Placer / Sangre de Cristo Creek
- `13020101cd032` Tienditas Creek
- `13020101cd039` Alamitos Creek
- `13020101cd019` Chuckwagon Creek
- `13020102cd015` Wolf Creek
- `13060001cd006` Rio Mora

Chuckwagon is an especially useful warning: the same FishID existed in the old
layer under a different CPID and name, but that route is not evidence for the
current Chuckwagon reach.  A same-FishID join without name and geometry checks
would silently misattribute it.

The 30 FishIDs with no usable Hanks route are:

```text
11080001cd005  11080001cd006  11080001cd007  11080001cd008
13010002cd012  13010002cd044  13010002cd045  13010002cd046
13010002cd047  13010002cd048  13010002cd049  13010002cd050
13010002cd051  13020101cd063  13020101cd064  13020101cd065
13020101cd066  13020101cd067  13020101cd068  13020101cd069
13020101cd077  13020101cd078  13020101cd079  13020101cd080
13020101cd081  13020101cd082  13020102cd020  13020102cd021
13060001cd018  13060005cd001
```

Many are genuine 2016 additions.  For example, North Vallejos adds 10.7 km to
an otherwise unchanged old population, the two Trinchera tributaries add 10.4
km, four Glacier tributaries add 5.2 km, and Pinelodge belongs to an entirely
new CPID.  Their absence from a 2007 route layer is therefore expected; it is
not evidence that the streams do not exist.

## Effect on the provisional CPID assignment

The crosswalk also exposes a separate allocation problem.  Of the 142
high-confidence FishID routes, only 116 have at least 90% of their supporting
legacy path inside the corresponding feature in the current provisional
`_tmp_rgct_assigned.geojson`.  The 26 misses total 203.5 expected km.

Examples include Leandro Creek in `11080001cp003` and Fernandez Creek in
`13020101cp007` (both 0% fit), Columbine Creek in `13020101cp011` (4%), South
Fork Polvadera in `13020102cp009` (8%), and Rhodes Gulch in
`13010002cp003` (26%).  Because those old routes strongly align with the raw
2016 red network and retain their IDs/lengths, they should become hard or
high-weight spatial constraints in the population assignment stage.

Leandro illustrates why a whole-segment constraint is deliberately not always
emitted: its 3.076 km evidence route occupies `[0.0, 0.598485]` in stored-line
orientation (approximately 3.142 km) of the 5.249 km
`p023-merged-0002`.  That is a reproducible endpoint-growth seed with 39.8 m
boundary resolution, but assigning the entire merged line to
`11080001cp003` would cross a real boundary.

## Recommended staging

1. **Population release:** publish the complete 2016 red network at CPID level,
   with the existing high/medium/low population attribution disclosure.  Do
   not claim every table row has its own trace yet.
2. **FishID reconstruction:** snap/partition the *PDF red coordinates* using the
   142 high-confidence crosswalks.  Store the evidence class and validation
   metrics on every generated feature.  Use Hanks only to choose/validate red
   segments; never substitute or ship the old service coordinates.
3. **Partial reaches:** expose the seven legacy cores only if the UI clearly
   distinguishes `partial` from `full`; leave the unproven extension attached
   at population level.
4. **Remaining reaches:** request the 2016 route-event table/geodatabase from
   NMDGF/CPW/RGCT partners.  NHD names can identify the underlying hydrography
   for many additions, but NHD alone cannot establish occupied endpoints or a
   boundary between two FishIDs on one continuous named stream.
5. **Row semantics:** 27 FishIDs correspond to 67 catalog rows.  The FishID is
   the defensible filter unit for those records.  A row-specific line requires
   an additional name/event boundary; otherwise selecting any of those rows
   should highlight the shared FishID and disclose that grouping.
