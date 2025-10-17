import argparse
from datetime import datetime
import enum
import ee

from ccdc_utils import (
    build_ccd_image,
    get_multi_coefs,
    build_segment_tag,
    get_multi_synthetic,
)
from dates import convert_date

ee.Initialize(opt_url=ee.data.HIGH_VOLUME_API_BASE_URL)

class CCDC(enum.Enum):
    BAND_PREFIX = "ccdc"
    FIT = "ccdc_fit"
    SEGMENTS = "segments"

HARMONIC_TAGS = ["INTP", "SLP", "COS", "SIN", "COS2", "SIN2", "COS3", "SIN3"]


CCDC_FIELDNAMES = [f"{CCDC.BAND_PREFIX.value}_{t}" for t in HARMONIC_TAGS] + [CCDC.FIT.value]


def fetch_ccdc_coefficients(image, date, bands):
    ccdc_asset = ee.ImageCollection("GOOGLE/GLOBAL_CCDC/V1").mosaic()

    coefs = HARMONIC_TAGS

    segments_count = 10
    segments = build_segment_tag(segments_count)

    ccdc_image = build_ccd_image(ccdc_asset, segments_count, bands)

    date = convert_date(
        {
            "input_format": 2,
            "input_date": date,
            "output_format": 1,
        }
    )

    coefs = get_multi_coefs(
        ccdc_image,
        date,
        bands,
        coef_list=HARMONIC_TAGS,
        cond=True,
        segment_names=segments,
        behavior="before",
    ).rename([*[f"{CCDC.BAND_PREFIX.value}_{x}" for x in HARMONIC_TAGS]])

    synthetic_image = get_multi_synthetic(
        ccdc_image,
        date,
        date_format=1,
        band_list=bands,
        segments=segments,
    ).rename(CCDC.FIT.value)

    return image.addBands(coefs.addBands(synthetic_image), overwrite=True)


def mask_l8(img):
    qa = img.select('QA_PIXEL')
    clear = qa.bitwiseAnd(1 + 2 + 4 + 8 + 16).eq(0)
    sat = img.select('QA_RADSAT').eq(0)
    return img.updateMask(clear).updateMask(sat)

def scale_l8(i):
    optical = i.select("SR_B.*").multiply(0.0000275).add(-0.2)
    thermal = i.select("ST_B.*").multiply(0.00341802).add(149.0)
    return i.addBands(optical, None, True).addBands(thermal, None, True)

def mask_s2(i):
    qa = i.select('QA60')
    cloud = qa.bitwiseAnd(1 << 10).eq(0)
    cirrus = qa.bitwiseAnd(1 << 11).eq(0)
    return i.updateMask(cloud.And(cirrus))

def scale_s2(i):
    return i.addBands(i.select("B.*").multiply(0.0001), None, True)

class SensorConfig:
    def __init__(self, name, collection_id, band_map, scale, mask_fn=None, scale_fn=None, start_date=None):
        self.name = name
        self.collection_id = collection_id
        self.band_map = band_map
        self.scale = scale
        self.mask_fn = mask_fn
        self.scale_fn = scale_fn
        self.start_date = start_date

def build_sensor_configs():
    return {
        "Landsat8": SensorConfig(
            "Landsat8", "LANDSAT/LC08/C02/T1_L2",
            {"SWIR2": "SR_B7"},
            30, mask_fn=mask_l8, scale_fn=scale_l8, start_date="2013-03-18"),
        # "Sentinel2": SensorConfig(
        #     "Sentinel2", "COPERNICUS/S2_SR_HARMONIZED",
        #     {"SWIR2": "B12", "NIR": "B8", "RED": "B4"},
        #     20, mask_fn=mask_s2, scale_fn=scale_s2, start_date="2017-03-28")
    }

def add_time_band(img):
    millis = ee.Image.constant(ee.Number(img.get('system:time_start'))).toInt64().rename('millis')
    return ee.Image(img).addBands(millis)

def prepare_collection(config, band_selector, band_label, start_date, end_date, points):
    collection = ee.ImageCollection(config.collection_id).filterBounds(points).filterDate(start_date, end_date)

    def process_image(img):
        if config.scale_fn:
            img = config.scale_fn(img)
        if config.mask_fn:
            img = config.mask_fn(img)
        v = ee.Image(img).select([band_selector]).rename("observed")
        v = v.copyProperties(img, ['system:time_start'])
        v = add_time_band(v).toFloat()
        v = fetch_ccdc_coefficients(v, ee.Number(v.get("system:time_start")), [band_label])
        return v

    return collection.map(process_image).sort('system:time_start')

def format_feature(f, set_type, sensor_name, band_label):
    geometry = f.geometry()
    coordinates = ee.List(geometry.coordinates())
    millis = ee.Number(f.get('millis'))

    props = {
        "point_id": f.get('point_id'),
        "set_type": set_type,
        "sensor": sensor_name,
        "band": band_label,
        "longitude": ee.Number(coordinates.get(0)),
        "latitude": ee.Number(coordinates.get(1)),
        "timestamp": millis.format('%d'),
        "date": ee.Date(millis).format('YYYY-MM-dd'),
        "observed": ee.Number(f.get('observed'))
    }
    for key in CCDC_FIELDNAMES:
        props[key] = f.get(key)
    return ee.Feature(geometry, props)

def sample_features(collection, points, sensor_config, band, set_type, projection):
    def sample(img):
        return img.sampleRegions(
            collection=points,
            scale=sensor_config.scale,
            projection=projection,
            geometries=True)

    sampled = ee.FeatureCollection(collection.map(sample).flatten())
    return sampled.map(lambda f: format_feature(f, set_type, sensor_config.name, band))

def yearly_chunks(start, end):
    start = datetime.strptime(start, "%Y-%m-%d")
    end = datetime.strptime(end, "%Y-%m-%d")


    output = []
    year = start.year

    while True:
        year_start, year_end = datetime(year, 1, 1), datetime(year + 1, 1, 1)

        chunk_start, chunk_end = max(start, year_start), min(end, year_end)
        if chunk_start >= chunk_end:
            break


        output.append((chunk_start.strftime("%Y-%m-%d"), chunk_end.strftime("%Y-%m-%d"), year))
        year += 1
        if chunk_end == end:
            break

    return output

def clamp_chunk(year_start, year_end, sensor_start_str):
    if sensor_start_str:
        sensor_start = datetime.strptime(sensor_start_str, "%Y-%m-%d")
        year_start_dt = datetime.strptime(year_start, "%Y-%m-%d")
        year_end_dt = datetime.strptime(year_end, "%Y-%m-%d")
        start = max(year_start_dt, sensor_start)
        end = year_end_dt
    else:
        start = datetime.strptime(year_start, "%Y-%m-%d")
        end = datetime.strptime(year_end, "%Y-%m-%d")
    return start.strftime("%Y-%m-%d"), end.strftime("%Y-%m-%d")

def export_to_drive(rows, desc):
    ee.batch.Export.table.toDrive(
        collection=rows,
        description=desc,
        fileNamePrefix=desc,
        fileFormat='CSV',
        folder="kalman-exports"
    ).start()

def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--asset-type", choices=["train", "test"], required=True)
    parser.add_argument("--asset-id", required=True)
    parser.add_argument("--start-date", default="2012-01-01")
    parser.add_argument("--end-date", default="2019-12-31")
    parser.add_argument("--shard", required=True)
    args = parser.parse_args()

    sensors = build_sensor_configs()
    points = ee.FeatureCollection(args.asset_id)
    year_chunks = yearly_chunks(args.start_date, args.end_date)

    for sensor_name, config in sensors.items():
        for band_label, band_selector in config.band_map.items():
            for year_start, year_end, year in year_chunks:

                year_start, year_end = clamp_chunk(year_start, year_end, config.start_date)
                if year_start >= year_end:
                    continue

                value_collection = prepare_collection(config, band_selector, band_label, year_start, year_end, points)

                projection = value_collection.first().select('observed').projection()

                data = sample_features(value_collection, points, config, band_label, args.asset_type, projection)

                desc = f"ObservedVSCCDC.Shard.{args.shard}.{band_label}.{sensor_name}.{args.asset_type}.Y{year}"

                export_to_drive(data, desc)

if __name__ == "__main__":
    main()
