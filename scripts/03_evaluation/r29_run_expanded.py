# Copyright (c) 2026 Mission Bhattarai, Somnath Luitel, Dilip Rayamajhi, Suraj Thapa
# Licensed under the MIT License (see LICENSE).
"""R29: run an existing, already-verified evaluation script (r10, r10b, r25, ...) unchanged on the expanded network by
substituting precip_data_x for precip_data. Period/set via env GX_PERIOD / GX_SET (see precip_data_x).
Usage: python -I r29_run_expanded.py <script.py> <new_output_folder> [extra args]"""
import sys, os, runpy
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import precip_data_x
sys.modules['precip_data'] = precip_data_x
script = os.path.join(HERE, sys.argv[1]); sys.argv = [script] + sys.argv[2:]
print('expanded network:', len(precip_data_x.S16), 'primary,', len(precip_data_x.S17), 'with near-boundary; period', precip_data_x.Y0, precip_data_x.Y1, flush=True)
runpy.run_path(script, run_name='__main__')
