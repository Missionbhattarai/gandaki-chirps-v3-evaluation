# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""Readers for CHC CHIRPS v3 files (names may contain commas).
stationsUsed: latitude,longitude,country_seqnum,country_name,station_name
monthly_station_data: id,source,latitude,longitude,elevation,name,value (name may contain commas; value is last field)."""
import pandas as pd


def read_list(path):
    rows = []
    with open(path, encoding='utf-8', errors='replace') as f:
        next(f)
        for ln in f:
            p = ln.rstrip('\r\n').split(',', 4)
            if len(p) == 5:
                try: rows.append((float(p[0]), float(p[1]), p[2], p[3], p[4]))
                except ValueError: pass
    return pd.DataFrame(rows, columns=['latitude', 'longitude', 'country_seqnum', 'country_name', 'station_name'])


def read_monthly(path):
    rows = []
    with open(path, encoding='utf-8', errors='replace') as f:
        next(f)
        for ln in f:
            p = ln.rstrip('\r\n').split(',')
            if len(p) >= 7:
                try: rows.append((p[0], p[1], float(p[2]), float(p[3]), p[4], ','.join(p[5:-1]), float(p[-1])))
                except ValueError: pass
    return pd.DataFrame(rows, columns=['id', 'source', 'latitude', 'longitude', 'elevation', 'name', 'value'])
