#!/usr/bin/env python3
"""Usable flat-histogram seeds by crossings only (cut fixed before beta was looked at): >= 1000 crossings, present in >= 15 of 20 blocks. h_muca_select.py files..."""
import sys, re
for f in sys.argv[1:]:
    n = [int(x) for x in re.findall(r"# block \d+ crossings (\d+)", open(f).read())]
    if len(n) == 20 and sum(n) >= 1000 and sum(x > 0 for x in n) >= 15: print(f)
