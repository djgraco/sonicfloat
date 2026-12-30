#!/usr/bin/env python3
"""Tabular/accessible summary of the 5b.4 diagnostic CSVs (Apache-2.0)."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

def read(path):return list(csv.DictReader(path.open(encoding="utf-8")))
def write(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument("directory");a=p.parse_args()
    root=Path(a.directory)
    groups=defaultdict(list)
    for x in read(root/"tones.csv"):
        key=tuple(x[k] for k in ("bits","mode","input_sr","nominal_output_sr"))
        groups[key].append(x)
    rows=[]
    for (bits,mode,sr,dr),a in groups.items():
        def val(x,key):return float(x[key])
        passband=[x for x in a if val(x,"fraction_lower_nyquist")<=.95]
        pass80=[x for x in a if val(x,"fraction_lower_nyquist")<=.8]
        stop=[x for x in a if val(x,"fraction_lower_nyquist")>=1.001]
        images=[x for x in a if x["first_image_db_relative_input"]]
        def first(bound):
            return next((val(x,"fraction_lower_nyquist") for x in a if val(x,"gain_db")<=bound),None)
        rows.append(dict(bits=bits,mode=mode,input_sr=sr,nominal_output_sr=dr,
            pass95_max_abs_gain_error_db=max(abs(val(x,"gain_db")) for x in passband),
            pass80_max_abs_gain_error_db=max(abs(val(x,"gain_db")) for x in pass80),
            pass80_max_abs_corrected_phase_deg=max(abs(val(x,"corrected_phase_deg")) for x in pass80),
            first_measured_below_0_01db=first(-.01),first_measured_below_3db=first(-3),
            first_measured_below_6db=first(-6),first_measured_below_100db=first(-100),
            sampled_stop_worst_gain_db=max((val(x,"gain_db") for x in stop),default=None),
            sampled_image_worst_relative_input_db=max((val(x,"first_image_db_relative_input") for x in images),default=None),
            tone_count=len(a)))
    write(root/"summary_frequency.csv",rows)
    groups=defaultdict(list)
    for x in read(root/"sweeps.csv"):
        groups[tuple(x[k] for k in ("bits","mode","input_sr","nominal_output_sr","sweep"))].append(x)
    rows=[]
    for (bits,mode,sr,dr,sweep),a in groups.items():
        pb=[x for x in a if x["region"]=="pass"];sb=[x for x in a if x["region"]=="stop"]
        rows.append(dict(bits=bits,mode=mode,input_sr=sr,nominal_output_sr=dr,sweep=sweep,
            pass_worst_aligned_rms_error_db=max(float(x["aligned_error_db_relative_input"]) for x in pb),
            stop_worst_output_rms_db=max((float(x["output_rms_relative_db"]) for x in sb),default=None),
            pass_windows=len(pb),stop_windows=len(sb)))
    write(root/"summary_sweeps.csv",rows)
    groups=defaultdict(list)
    for x in read(root/"impulses.csv"):
        groups[tuple(x[k] for k in ("bits","mode","input_sr","nominal_output_sr"))].append(x)
    rows=[]
    for (bits,mode,sr,dr),a in groups.items():
        b=[x for x in a if float(x["peak"])>0]
        rows.append(dict(bits=bits,mode=mode,input_sr=sr,nominal_output_sr=dr,
            phases=len(a),nonzero_phases=len(b),
            mean_centroid_offset_input_frames=sum(float(x["centroid_offset_input_frames"]) for x in b)/len(b) if b else None,
            mean_pre_energy_percent=sum(float(x["pre_energy_percent"]) for x in b)/len(b) if b else None,
            mean_post_energy_percent=sum(float(x["post_energy_percent"]) for x in b)/len(b) if b else None,
            worst_pre_tail_1ms_dbc=max((float(x["tail_before_1ms_dbc"]) for x in b if x["tail_before_1ms_dbc"]),default=None),
            worst_post_tail_1ms_dbc=max((float(x["tail_after_1ms_dbc"]) for x in b if x["tail_after_1ms_dbc"]),default=None)))
    write(root/"summary_impulses.csv",rows)

if __name__=="__main__":main()
