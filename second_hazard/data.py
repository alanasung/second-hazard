"""Download, checksum and trim the two USGS tables; load them as column arrays.

The trimmed tables are committed (both sources are US public domain / CC0), so nothing in the test
suite or the analysis touches the network. `python -m second_hazard.data` rebuilds them.
"""

import csv
import gzip
import hashlib
import io
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"

SOURCES = {
    "usgs_pfdf_inventory_v1.csv": (
        "https://www.sciencebase.gov/catalog/file/get/69612c8ed4be02298529c522"
        "?f=__disk__33%2F41%2F73%2F3341735a5292e0943dec6938f37dc6765e4aa69b",
        "37b9a43175391c56b3ce54351fe329bc80eee4d1d0f9bbe787519d8e47b68494",
    ),
    "ofr20161106_appx-1.xlsx": (
        "https://pubs.usgs.gov/of/2016/1106/ofr20161106_appx-1.xlsx",
        "ef9c3ad960f042ee4ca7c52af1384d10a0a484814d6c694f060f5736251c7cc4",
    ),
}

INVENTORY_COLUMNS = {
    "FireName": "fire",
    "FireYear": "year",
    "FireState": "state",
    "ObservationLatitude": "lat",
    "Response": "y",
    "DaysSinceFire": "days",
    "PeakI15": "i15",
    "HM23": "hm23",
    "dNBR/1000": "dnbr",
    "KF": "kf",
    "UpstreamArea": "area",
    "1YearStormI15": "i15_1yr",
    "PreviousUSGSInventory": "previous",
}
APPENDIX_COLUMNS = {
    "Fire Name": "fire",
    "Database": "split",
    "Response": "y",
    "Acc015_mm": "r15",
    "PropHM23": "hm23",
    "dNBR/1000": "dnbr",
    "KF": "kf",
}
TEXT = {"fire", "state", "previous", "split"}


def _write(name, rows, header):
    text = io.StringIO()
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    (DERIVED / name).write_bytes(gzip.compress(text.getvalue().encode(), mtime=0))


def rebuild():
    RAW.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)
    for name, (url, sha) in SOURCES.items():
        path = RAW / name
        if not path.exists():
            with urllib.request.urlopen(url, timeout=60) as reply:
                path.write_bytes(reply.read())
        found = hashlib.sha256(path.read_bytes()).hexdigest()
        if found != sha:
            raise SystemExit(f"{name}: sha256 {found}, expected {sha}")

    with open(RAW / "usgs_pfdf_inventory_v1.csv", encoding="utf-8-sig") as handle:
        rows = [[r[c] for c in INVENTORY_COLUMNS] for r in csv.DictReader(handle)]
    _write("inventory.csv.gz", rows, INVENTORY_COLUMNS.values())

    import openpyxl

    book = openpyxl.load_workbook(RAW / "ofr20161106_appx-1.xlsx", read_only=True)
    table = book["Appendix1_ModelData"].iter_rows(values_only=True)
    where = {c: i for i, c in enumerate(next(table))}
    rows = [[r[where[c]] for c in APPENDIX_COLUMNS] for r in table if r[0]]
    _write("staley2016.csv.gz", rows, APPENDIX_COLUMNS.values())


def _load(name):
    with gzip.open(DERIVED / name, "rt") as handle:
        rows = list(csv.DictReader(handle))
    out = {}
    for key in rows[0]:
        column = [r[key] for r in rows]
        if key in TEXT:
            out[key] = np.array(column)
        else:
            number = np.array([float(v) if v not in ("", "NaN") else np.nan for v in column])
            out[key] = np.where(number == -9999, np.nan, number)
    return out


def take(table, mask):
    return {k: v[mask] for k, v in table.items()}


def inventory():
    """Storm-level observations with every M1 predictor present. `r15` is mm in 15 minutes."""
    t = _load("inventory.csv.gz")
    t["r15"] = t["i15"] / 4.0
    t["fire"] = np.array([f"{f} {int(y)}" for f, y in zip(t["fire"], t["year"], strict=True)])
    keep = np.all([np.isfinite(t[k]) for k in ("r15", "hm23", "dnbr", "kf")], axis=0)
    return take(t, keep)


def staley2016():
    t = _load("staley2016.csv.gz")
    return take(t, np.all([np.isfinite(t[k]) for k in ("r15", "hm23", "dnbr", "kf")], axis=0))


def first_debris_flow_days():
    """Days from ignition to the first recorded debris flow, one number per California fire."""
    t = _load("inventory.csv.gz")
    hit = take(t, (t["state"] == "CA") & (t["y"] == 1) & np.isfinite(t["days"]))
    fires = [f"{f} {int(y)}" for f, y in zip(hit["fire"], hit["year"], strict=True)]
    first = {}
    for fire, day in zip(fires, hit["days"], strict=True):
        first[fire] = min(first.get(fire, np.inf), day)
    return first


if __name__ == "__main__":
    rebuild()
