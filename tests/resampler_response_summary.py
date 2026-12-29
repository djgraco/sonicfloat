#!/usr/bin/env python3
"""Aggregate 5b.1 audit CSVs for human inspection (Apache-2.0)."""
import argparse
import csv
from pathlib import Path
from collections import Counter

p=argparse.ArgumentParser()
p.add_argument("--results",type=Path,required=True)
a=p.parse_args()
root=a.results
names=("upstream","stage4a_64","current_32","current_64")

def read(name,kind):
    with open(root/f"{name}_{kind}.csv",newline="") as f: return list(csv.DictReader(f))

def write(filename,rows):
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with open(root/filename,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)

def num(row,key):
    return float(row[key])
def lo(rows,key):
    return min((num(r,key) for r in rows),default=None)
def hi(rows,key):
    return max((num(r,key) for r in rows),default=None)

totals=[]; per_ratio=[]
for name in names:
    t=read(name,"tones");i=read(name,"impulses");d=read(name,"dc")
    s=read(name,"startup");img=read(name,"images");ex=read(name,"impulse_samples")
    eq=read(name,"equivalence") if name.startswith("current") else []
    all_len=t+i+d
    examples={(r["rate"],r["input_index"]) for r in ex}
    totals.append(dict(implementation=name,tone_cases=len(t),impulse_cases=len(i),dc_cases=len(d),
                       startup_cases=len(s),image_cases=len(img),equivalence_cases=len(eq),
                       total_cases=len(all_len)+len(s)+len(img)+len(eq),
                       additional_impulse_example_cases=len(examples),
                       duration_error_cases=sum(int(r["duration_error_frames"])!=0 for r in all_len),
                       max_duration_error_frames=max(abs(int(r["duration_error_frames"])) for r in all_len),
                       zero_impulses=sum(int(r["exactly_zero"]) for r in i),
                       max_abs_clock_error_ppm=max(abs(num(r,"clock_error_ppm")) for r in t),
                       equivalence_exact=sum(int(r["exact_equal"]) for r in eq),
                       equivalence_total=len(eq)))
    for pitch,rate in sorted({(num(r,"pitch"),num(r,"rate")) for r in t if r["sample_rate"]=="44100"}):
        def match(r): return r["sample_rate"]=="44100" and num(r,"pitch")==pitch and num(r,"rate")==rate and r["quality"]=="0"
        tones=[r for r in t if match(r) and r["fit_status"]=="ok"]
        passed=[r for r in tones if r["band"]=="pass"]
        stopped=[r for r in tones if r["band"]=="stop"]
        imp=[r for r in i if match(r)]
        dc=next(r for r in d if match(r))
        start=next(r for r in s if match(r))
        per_ratio.append(dict(implementation=name,pitch=pitch,rate=rate,ratio=num(start,"requested_ratio"),
                        pass_tones=len(passed),pass_gain_min_db=lo(passed,"main_gain_db"),
                        pass_gain_max_db=hi(passed,"main_gain_db"),
                        pass_worst_spur_rms_relative_db=hi(passed,"spur_rms_relative_db"),
                        stop_tones=len(stopped),stop_alias_min_db=lo(stopped,"main_gain_db"),
                        stop_alias_max_db=hi(stopped,"main_gain_db"),
                        stop_total_output_max_db=hi(stopped,"output_rms_relative_db"),
                        impulse_cases=len(imp),zero_impulses=sum(int(r["exactly_zero"]) for r in imp),
                        impulse_peak_min=lo(imp,"peak"),impulse_peak_max=hi(imp,"peak"),
                        impulse_energy_min=lo(imp,"energy_ratio"),impulse_energy_max=hi(imp,"energy_ratio"),
                        max_dc_error_ppm=dc["gain_ppm_max"],first_output_input_frames=start["first_available_after_input_frames"]))
write("summary_counts.csv",totals)
write("summary_44100_ratios.csv",per_ratio)
# Explicit precision comparison only over common matching tone cases.
a32=read("current_32","tones");a64=read("current_64","tones")
key=lambda r:(r["sample_rate"],r["quality"],r["pitch"],r["rate"],r["input_nyquist_fraction"])
assert [key(r) for r in a32]==[key(r) for r in a64]
write("summary_precision.csv",[
    dict(measure=col,matched_rows=len(a32),
         max_abs_difference_db=max(abs(num(x,col)-num(y,col)) for x,y in zip(a32,a64)),
         max_abs_difference_above_minus100_db=max(abs(num(x,col)-num(y,col)) for x,y in zip(a32,a64)
                                                  if min(num(x,col),num(y,col))>-100))
    for col in ("main_gain_db","output_rms_relative_db","spur_rms_relative_db")
])
