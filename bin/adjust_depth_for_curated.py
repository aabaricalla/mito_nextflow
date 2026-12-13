#!/usr/bin/env python3
import sys

orig_depth_path = sys.argv[1]
out_depth_path = sys.argv[2]

with open(orig_depth_path, "r") as f:
    lines = [line.strip().split("\t") for line in f if line.strip()]

depths = [int(p[2]) for p in lines]
print(f"Original depth rows: {len(depths)}")

# Insertions at original positions (1-based): 2027, 4999, 8537
insert_positions = {2027, 4999, 8537}
new_depths = []
for idx, d in enumerate(depths, 1):
    new_depths.append(d)
    if idx in insert_positions:
        new_depths.append(d)

print(f"Curated depth rows: {len(new_depths)}")
with open(out_depth_path, "w") as out:
    for pos, d in enumerate(new_depths, 1):
        out.write(f"contig_2\t{pos}\t{d}\n")
print(f"Curated depth table saved to {out_depth_path}")
