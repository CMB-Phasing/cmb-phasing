#!/bin/bash
for m in nilc commander sevem smica; do
    python3 excursion_set.py --map $m
    python3 excursion_set.py --map $m --recenter
done
