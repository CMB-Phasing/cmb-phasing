#!/bin/bash
for m in nilc commander sevem smica; do
    python3 polarity_netting_v2.py --map $m
    python3 polarity_netting_v2.py --map $m --cs
    python3 polarity_netting_v3.py --map $m
    python3 polarity_netting_v3.py --map $m --cs
done
