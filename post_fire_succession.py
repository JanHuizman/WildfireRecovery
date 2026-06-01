# ============================================================
# Post-Fire Succession Mapping — Multi-fire Python Script
# Sentinel-2 SR Harmonized + MODIS Burned Area
# ============================================================

import ee
import os
import zipfile
import urllib.request
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

# ── 1. INITIALISE GEE ────────────────────────────────────────────────────────
ee.Initialize(project='thesis-471115')


# ── 2. FIRE LIST — add or remove fires here ──────────────────────────────────
# burn_doy: range of MODIS day-of-year values that capture this fire event
# crs: UTM zone appropriate for the fire location (affects export accuracy)

FIRES = [
    {
        'name':      'PedrogaoGrande_Portugal_2017',
        'fire_date': '2017-06-17',
        'bbox':      [-8.35, 39.65, -7.95, 39.95],
        'burn_doy':  (165, 185),
        'crs':       'EPSG:32629',   # UTM 29N
    },
    {
        'name': 'Baldomar_Catalonia_Spain_2022',
        'fire_date': '2022-06-15',
        'bbox': [0.80, 41.70, 1.30, 42.10],
        'burn_doy': (160, 185),
        'crs': 'EPSG:32631',  # UTM 31N
    },
    {
        'name':      'Knysna_SouthAfrica_2017',
        'fire_date': '2017-06-07',
        'bbox':      [22.9, -34.15, 23.45, -33.85],
        'burn_doy':  (155, 175),
        'crs':       'EPSG:32734',   # UTM 34S
    },
]


# ── 3. GLOBAL SETTINGS ───────────────────────────────────────────────────────

CLOUD_FILTER = 85       # max scene-level cloud %
LOW_THR      = 0.5      # NDVI recovery ratio: below = low recovery
HIGH_THR     = 0.85     # NDVI recovery ratio: above = high recovery
EXPORT_SCALE = 20       # metres

# Time windows relative to fire date (days)
WINDOWS = [
    {'label': 'Pre-fire', 'start': -395, 'end': -30},
    {'label': '1yr post', 'start':  305, 'end':  425},
    {'label': '2yr post', 'start':  670, 'end':  790},
    {'label': '3yr post', 'start': 1035, 'end': 1155},
]

OUTPUT_DIR = r'C:\Portfolio_project1_Post-fire_succession_mapping_in_GEE\PortfolioProject1_PostFireSuccession\outputs'
os.makedirs(OUTPUT_DIR, exist_ok=True)


# ── 4. HELPER FUNCTIONS ──────────────────────────────────────────────────────

def mask_s2_clouds(image):
    qa = image.select('QA60')
    cloud_mask = (qa.bitwiseAnd(1 << 10).eq(0)
                    .And(qa.bitwiseAnd(1 << 11).eq(0)))
    return (image.updateMask(cloud_mask)
                 .divide(10000)
                 .copyProperties(image, ['system:time_start']))


def add_nbr(image):
    return image.addBands(
        image.normalizedDifference(['B8', 'B12']).rename('NBR'))


def add_ndvi(image):
    return image.addBands(
        image.normalizedDifference(['B8', 'B4']).rename('NDVI'))


def make_composite(fire_perimeter, start_date, end_date):
    return (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
              .filterBounds(fire_perimeter)
              .filterDate(start_date, end_date)
              .select(['B2', 'B3', 'B4', 'B8', 'B12', 'QA60'])
              .map(mask_s2_clouds)
              .map(add_nbr)
              .map(add_ndvi)
              .median()
              .clip(fire_perimeter))


def get_fire_perimeter(bbox, fire_date, burn_doy):
    """Derive fire perimeter from MODIS burned area product."""
    bbox_geom = ee.Geometry.Rectangle(bbox)
    modis_ba  = (ee.ImageCollection('MODIS/061/MCD64A1')
                 .filterDate(
                    ee.Date(fire_date).advance(-60, 'day').format('YYYY-MM-dd'),
                    ee.Date(fire_date).advance(90, 'day').format('YYYY-MM-dd'))
                   .filterBounds(bbox_geom)
                   .select('BurnDate'))
    burn_mask = modis_ba.max().gte(burn_doy[0]).And(modis_ba.max().lte(burn_doy[1]))
    burn_vectors = burn_mask.selfMask().reduceToVectors(
        geometry=bbox_geom,
        scale=500,
        geometryType='polygon',
        eightConnected=True,
        maxPixels=1e9
    )
    burn_with_area = burn_vectors.map(
        lambda f: f.set('area', f.geometry().area(maxError=100)))
    return (burn_with_area
              .sort('area', ascending=False)
              .first()
              .geometry())


def get_ndvi_timeseries(s2_collection, region):
    """Extract mean NDVI per image date for a given region."""
    def extract(image):
        stat = image.select('NDVI').reduceRegion(
            reducer=ee.Reducer.mean(),
            geometry=region,
            scale=100,
            maxPixels=1e9
        )
        return ee.Feature(None, {
            'date': image.date().format('YYYY-MM-dd'),
            'NDVI': stat.get('NDVI')
        })
    fc   = s2_collection.map(extract).filter(ee.Filter.notNull(['NDVI']))
    data = fc.getInfo()['features']
    dates = [f['properties']['date'] for f in data]
    ndvi  = [f['properties']['NDVI']  for f in data]
    return pd.DataFrame({'date': pd.to_datetime(dates), 'NDVI': ndvi}).sort_values('date')


def download_geotiff(image, name, fire_perimeter, crs):
    """Download a GEE image as a GeoTIFF to OUTPUT_DIR."""
    url = image.getDownloadURL({
        'name':      name,
        'region':    fire_perimeter,
        'scale':     EXPORT_SCALE,
        'crs':       crs,
        'fileFormat': 'GeoTIFF',
        'maxPixels': 1e10
    })
    zip_path = os.path.join(OUTPUT_DIR, f'{name}.zip')
    urllib.request.urlretrieve(url, zip_path)
    with zipfile.ZipFile(zip_path, 'r') as z:
        z.extractall(OUTPUT_DIR)
    os.remove(zip_path)


# ── 5. MAIN LOOP ─────────────────────────────────────────────────────────────

all_stats = []   # collect summary rows for final comparison table

for fire in FIRES:
    name       = fire['name']
    fire_date  = fire['fire_date']
    crs        = fire['crs']
    fire_ee    = ee.Date(fire_date)

    print(f'\n{"="*60}')
    print(f'Processing: {name}')
    print(f'{"="*60}')

    # ── Perimeter ────────────────────────────────────────────
    print('  Deriving fire perimeter from MODIS...')
    fire_perimeter = get_fire_perimeter(fire['bbox'], fire_date, fire['burn_doy'])
    area_km2 = fire_perimeter.area(maxError=100).divide(1e6).getInfo()
    print(f'  Perimeter area: {area_km2:.1f} km²')

    control_buffer = fire_perimeter.buffer(10000)
    control_only   = control_buffer.difference(fire_perimeter, maxError=100)

    # ── Composites ───────────────────────────────────────────
    print('  Building Sentinel-2 composites...')
    composites = []
    for w in WINDOWS:
        start = fire_ee.advance(w['start'], 'day').format('YYYY-MM-dd')
        end   = fire_ee.advance(w['end'],   'day').format('YYYY-MM-dd')
        composites.append(make_composite(fire_perimeter, start, end))

    pre_fire, post_1yr, post_2yr, post_3yr = composites

    # ── dNBR & severity ──────────────────────────────────────
    dNBR = (pre_fire.select('NBR')
                    .subtract(post_1yr.select('NBR'))
                    .rename('dNBR'))

    severity = (dNBR
        .where(dNBR.lt(-0.25), 1)
        .where(dNBR.gte(-0.25).And(dNBR.lt(0.10)), 2)
        .where(dNBR.gte(0.10).And(dNBR.lt(0.27)),  3)
        .where(dNBR.gte(0.27).And(dNBR.lt(0.44)),  4)
        .where(dNBR.gte(0.44).And(dNBR.lt(0.66)),  5)
        .where(dNBR.gte(0.66), 6)
        .rename('severity')
        .clip(fire_perimeter))

    # ── NDVI recovery classification ─────────────────────────
    pre_ndvi  = pre_fire.select('NDVI')
    post_ndvi = post_3yr.select('NDVI')

    recovery_ratio = (post_ndvi
        .divide(pre_ndvi.where(pre_ndvi.abs().lt(0.01), 0.01))
        .rename('recovery_ratio'))

    recovery_class = (recovery_ratio
        .where(recovery_ratio.lt(LOW_THR), 1)
        .where(recovery_ratio.gte(LOW_THR).And(recovery_ratio.lt(HIGH_THR)), 2)
        .where(recovery_ratio.gte(HIGH_THR), 3)
        .rename('recovery_class')
        .clip(fire_perimeter))

    # ── Summary statistics ───────────────────────────────────
    print('  Calculating statistics...')
    reduce_args = dict(reducer=ee.Reducer.mean(), geometry=fire_perimeter,
                       scale=100, maxPixels=1e9)

    ndvi_pre  = pre_fire.select('NDVI').reduceRegion(**reduce_args).get('NDVI').getInfo()
    ndvi_1yr  = post_1yr.select('NDVI').reduceRegion(**reduce_args).get('NDVI').getInfo()
    ndvi_2yr  = post_2yr.select('NDVI').reduceRegion(**reduce_args).get('NDVI').getInfo()
    ndvi_3yr  = post_3yr.select('NDVI').reduceRegion(**reduce_args).get('NDVI').getInfo()
    mean_dnbr = dNBR.reduceRegion(**reduce_args).get('dNBR').getInfo()

    recovery_area = (recovery_class.eq(1).multiply(ee.Image.pixelArea())
        .addBands(recovery_class.eq(2).multiply(ee.Image.pixelArea()))
        .addBands(recovery_class.eq(3).multiply(ee.Image.pixelArea()))
        .rename(['low_m2', 'medium_m2', 'high_m2'])
        .reduceRegion(reducer=ee.Reducer.sum(), geometry=fire_perimeter,
                      scale=100, maxPixels=1e9)
        .getInfo())


    def fmt(v):
        return f'{v:.4f}' if v is not None else 'N/A'


    print(f'  Pre-fire NDVI: {fmt(ndvi_pre)}  |  1yr: {fmt(ndvi_1yr)}  |  '
          f'2yr: {fmt(ndvi_2yr)}  |  3yr: {fmt(ndvi_3yr)}  |  dNBR: {fmt(mean_dnbr)}')
    print(f'  Recovery — Low: {recovery_area["low_m2"]/1e6:.1f} km²  '
          f'Medium: {recovery_area["medium_m2"]/1e6:.1f} km²  '
          f'High: {recovery_area["high_m2"]/1e6:.1f} km²')

    all_stats.append({
        'Fire': name,
        'Area (km²)': round(area_km2, 1),
        'NDVI pre': round(ndvi_pre, 4) if ndvi_pre is not None else None,
        'NDVI 1yr': round(ndvi_1yr, 4) if ndvi_1yr is not None else None,
        'NDVI 2yr': round(ndvi_2yr, 4) if ndvi_2yr is not None else None,
        'NDVI 3yr': round(ndvi_3yr, 4) if ndvi_3yr is not None else None,
        'dNBR mean': round(mean_dnbr, 4) if mean_dnbr is not None else None,
        'Low (km²)': round(recovery_area['low_m2'] / 1e6, 2),
        'Medium (km²)': round(recovery_area['medium_m2'] / 1e6, 2),
        'High (km²)': round(recovery_area['high_m2'] / 1e6, 2),
    })

    # ── NDVI time-series chart ───────────────────────────────
    print('  Fetching NDVI time-series...')

    s2_full = (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
                 .filterBounds(control_buffer)
                 .filterDate(
                     fire_ee.advance(-400, 'day').format('YYYY-MM-dd'),
                     fire_ee.advance(1200, 'day').format('YYYY-MM-dd'))
                 .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', CLOUD_FILTER))
                 .map(mask_s2_clouds)
                 .map(add_ndvi))

    df_inside  = get_ndvi_timeseries(s2_full, fire_perimeter)
    df_control = get_ndvi_timeseries(s2_full, control_only)

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.plot(df_inside['date'],  df_inside['NDVI'],  color='#d73027', alpha=0.25, linewidth=0.8)
    ax.plot(df_control['date'], df_control['NDVI'], color='#1a9850', alpha=0.25, linewidth=0.8)
    ax.plot(df_inside['date'],  df_inside['NDVI'].rolling(5, center=True).mean(),
            color='#d73027', linewidth=2, label='Inside perimeter (30-day avg)')
    ax.plot(df_control['date'], df_control['NDVI'].rolling(5, center=True).mean(),
            color='#1a9850', linewidth=2, label='Control area (30-day avg)')
    ax.axvline(pd.to_datetime(fire_date), color='black', linestyle='--', label='Fire date')
    ax.set_title(f'NDVI recovery — burned vs. control ({name.replace("_", " ")})')
    ax.set_xlabel('Date')
    ax.set_ylabel('Mean NDVI')
    ax.legend()
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m'))
    plt.xticks(rotation=45)
    plt.tight_layout()
    chart_path = os.path.join(OUTPUT_DIR, f'ndvi_timeseries_{name}.png')
    plt.savefig(chart_path, dpi=150)
    plt.close()
    print(f'  Chart saved: ndvi_timeseries_{name}.png')

    # ── Download GeoTIFFs ────────────────────────────────────
    print('  Downloading GeoTIFFs...')

    ndvi_stack = (pre_fire.select('NDVI').rename('NDVI_pre')
        .addBands(post_1yr.select('NDVI').rename('NDVI_1yr'))
        .addBands(post_2yr.select('NDVI').rename('NDVI_2yr'))
        .addBands(post_3yr.select('NDVI').rename('NDVI_3yr')))

    for image, label in [
        (dNBR,           f'dNBR_{name}'),
        (ndvi_stack,     f'NDVI_stack_{name}'),
        (recovery_class, f'recovery_class_{name}'),
    ]:
        download_geotiff(image, label, fire_perimeter, crs)
        print(f'    Saved: {label}.tif')


# ── 6. COMPARISON TABLE ──────────────────────────────────────────────────────

print(f'\n{"="*60}')
print('CROSS-FIRE SUMMARY')
print(f'{"="*60}')
df_summary = pd.DataFrame(all_stats)
print(df_summary.to_string(index=False))

csv_path = os.path.join(OUTPUT_DIR, 'fire_comparison_summary.csv')
df_summary.to_csv(csv_path, index=False)
print(f'\nSummary table saved: fire_comparison_summary.csv')
print('\nAll fires processed.')
