#!/usr/bin/env python3
"""Write every `Table_<number><part>_<description>.tsv` in `si_tables/` to one workbook.

Output is `Supplementary_Tables_2-6_and_11.xlsx`, one sheet per file in table order,
named from the file (`Table_2A_...` -> `Table 2A`). Values are written as read.

    python3 build_xlsx.py [si_tables_dir] [out_dir]

Defaults: `si_tables/` beside this script, and `out/` in the current folder.
"""
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "si_tables"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("out")
OUT.mkdir(parents=True, exist_ok=True)

FILE = re.compile(r"^Table_(\d+)([A-Z]?)_.+\.tsv$")
parts = []
for f in SRC.glob("Table_*.tsv"):
    m = FILE.match(f.name)
    if not m:
        raise SystemExit(f"unexpected file name in {SRC}: {f.name}")
    parts.append((int(m.group(1)), m.group(2), f))
parts.sort(key=lambda p: (p[0], p[1]))

path = OUT / "Supplementary_Tables_2-6_and_11.xlsx"
with pd.ExcelWriter(path, engine="openpyxl") as xw:
    for number, letter, f in parts:
        sheet = f"Table {number}{letter}"
        df = pd.read_csv(f, sep="\t", dtype=str)
        df.to_excel(xw, sheet_name=sheet, index=False)
        print(f"{sheet:9} {df.shape[0]:>5} rows x {df.shape[1]:>3} cols  {f.stem}")
print("wrote", path, f"({path.stat().st_size:,} bytes)")
