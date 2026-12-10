#!/bin/bash
for m in nilc commander sevem smica; do
    python phase_null.py --map $m
    python phase_null.py --map $m --recenter
done

