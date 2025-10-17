#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${PYTHON_BIN:-/opt/anaconda3/envs/ee/bin/python}"

OUTPUT_DIR="kalman/random_pixel_datasets"
START_DATE="2012-01-01"
END_DATE="2019-12-31"
ASSET_COLLECTION="projects/lakeharvest2021/assets/Kalman-Training-Points"
ASSET_TYPE="train"

for shard in $(seq -w 0 0); do
  asset="${ASSET_COLLECTION}/${ASSET_TYPE}_shard_0${shard}"
  "${PYTHON_BIN}" "${SCRIPT_DIR}/sample_from_points.py" \
    --start-date "${START_DATE}" \
    --end-date "${END_DATE}" \
    --asset-id "${asset}" \
    --asset-type "${ASSET_TYPE}" \
    --shard "${shard}"
done
