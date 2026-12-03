#!/bin/bash
# run_waveform_map.sh
for m in commander nilc sevem smica; do
    python3 waveform_map.py --map $m
done
