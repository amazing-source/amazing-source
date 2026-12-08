#!/usr/bin/env python3
"""Build the B_m-symmetric degree-d Nullstellensatz system of the frame and cache it.
usage: python3 -I build.py DIR m d      (writes DIR/cache/sys_m{m}_d{d}.pkl)"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from frame_ns import Frame, build_system

D, m, d = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
os.makedirs(os.path.join(D, "cache"), exist_ok=True)
rows, keyidx, keydeg, k0 = build_system(Frame(m), d)
fn = os.path.join(D, "cache", f"sys_m{m}_d{d}.pkl")
with open(fn + ".tmp", "wb") as fh:
    pickle.dump((rows, keydeg, k0), fh)
os.replace(fn + ".tmp", fn)
print("saved", fn, flush=True)
