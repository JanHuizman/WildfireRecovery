# Post-Fire Succession Mapping with Google Earth Engine

A Python pipeline for mapping and analysing vegetation recovery after wildfires using satellite remote sensing. The script automates the full workflow from raw satellite imagery to classified recovery maps and time-series charts across multiple fire events.

---

## What it does

For each fire in the study, the pipeline:

1. Derives the fire perimeter from the MODIS MCD64A1 burned area product
2. Builds cloud-free Sentinel-2 median composites for four time windows: pre-fire, 1 year post, 2 years post, and 3 years post
3. Calculates NBR (Normalized Burn Ratio) and NDVI (Normalized Difference Vegetation Index) for each time step
4. Produces a dNBR (delta NBR) burn severity map classified into six USGS severity classes
5. Classifies vegetation recovery at 3 years post-fire into low, medium, and high recovery classes based on the NDVI recovery ratio
6. Generates NDVI time-series charts comparing burned area against an unburned control zone
7. Exports GeoTIFFs for all outputs and a cross-fire summary statistics table

---

## Case studies

| Fire | Date | Area | Country |
|---|---|---|---|
| Pedrógão Grande | 17 June 2017 | ~188 km² | Portugal |
| Baldomar, Catalonia | 15 June 2022 | ~27 km² | Spain |
| Knysna | 7 June 2017 | ~84 km² | South Africa |

---

## Methods

### Data sources
- **Sentinel-2 SR Harmonized** (`COPERNICUS/S2_SR_HARMONIZED`) — 10–20 m multispectral imagery, cloud-masked using the QA60 band
- **MODIS MCD64A1** (`MODIS/061/MCD64A1`) — 500 m monthly burned area product used to derive fire perimeters

### Spectral indices
- **NDVI** = (B8 − B4) / (B8 + B4) — measures vegetation greenness and density
- **NBR** = (B8 − B12) / (B8 + B12) — sensitive to fire-induced vegetation loss and soil exposure
- **dNBR** = pre-fire NBR − 1yr post-fire NBR — quantifies burn severity

### Recovery classification
The NDVI recovery ratio is calculated as 3yr post-fire NDVI divided by pre-fire NDVI. Pixels are classified as:

| Class | Recovery ratio | Interpretation |
|---|---|---|
| Low | < 0.50 | Less than 50% of pre-fire vegetation has returned |
| Medium | 0.50 – 0.85 | Partial recovery |
| High | ≥ 0.85 | Near-complete canopy recovery |

### Burn severity classification (USGS)
| Class | dNBR range | Severity |
|---|---|---|
| 1 | < −0.25 | High regrowth |
| 2 | −0.25 to 0.10 | Unburned |
| 3 | 0.10 to 0.27 | Low |
| 4 | 0.27 to 0.44 | Moderate-low |
| 5 | 0.44 to 0.66 | Moderate-high |
| 6 | > 0.66 | High |

---

## Requirements

- Python 3.10+
- Google Earth Engine account with a registered cloud project
- Python packages:

```
earthengine-api
pandas
matplotlib
```

Install with:

```bash
pip install earthengine-api pandas matplotlib
```

Authenticate GEE before first use:

```bash
earthengine authenticate
```

---

## Usage

1. Open `post_fire_succession.py` and set your GEE project ID on line 15:

```python
ee.Initialize(project='your-gee-project-id')
```

2. To add a new fire, append a dictionary to the `FIRES` list at the top of the script:

```python
{
    'name':      'FireName_Country_Year',
    'fire_date': 'YYYY-MM-DD',
    'bbox':      [min_lon, min_lat, max_lon, max_lat],
    'burn_doy':  (start_doy, end_doy),   # MODIS day-of-year range for this fire
    'crs':       'EPSG:XXXXX',           # UTM zone for the fire location
},
```

3. Run the script:

```bash
python post_fire_succession.py
```

---

## Outputs

All outputs are saved to the `outputs/` folder:

| File | Description |
|---|---|
| `ndvi_timeseries_<fire>.png` | NDVI recovery chart, burned vs. control area |
| `dNBR_<fire>.tif` | Burn severity raster (continuous dNBR values) |
| `NDVI_stack_<fire>.tif` | 4-band raster: NDVI at pre-fire, 1yr, 2yr, 3yr |
| `recovery_class_<fire>.tif` | Recovery classification raster (1=low, 2=medium, 3=high) |
| `fire_comparison_summary.csv` | Summary statistics table across all fires |

---

## Limitations

- Fire perimeters are derived from MODIS at 500 m resolution. Small or fast-moving fires may be underrepresented.
- The control area is a 10 km buffer around the fire perimeter and includes all land cover types, not just comparable forest. This can introduce noise into the NDVI time-series comparison.
- NDVI recovery ratio does not distinguish between native vegetation recovery and colonisation by invasive or pioneer species.

---

## Skills demonstrated

Google Earth Engine (Python API) · Sentinel-2 processing · MODIS burned area · Spectral indices (NDVI, NBR, dNBR) · Cloud masking · Multi-temporal raster analysis · Vegetation recovery classification · Automated multi-site workflows · GeoTIFF export · Python (pandas, matplotlib)
