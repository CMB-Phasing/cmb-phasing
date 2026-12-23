#!/bin/bash
for m in nilc commander sevem smica; do
    python3 map_klein.py --map $m --node equator
    python3 map_klein.py --map $m --node pole
done
