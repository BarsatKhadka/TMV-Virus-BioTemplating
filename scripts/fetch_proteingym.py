"""Download the ProteinGym DMS substitution assays.

URL pattern from the ProteinGym README:
    https://marks.hms.harvard.edu/proteingym/ProteinGym_{VERSION}/{FILENAME}

Only the substitution assay measurements are needed. The MSA archives are
~100 GB and this study uses structure-conditioned models, not alignments.
"""
from __future__ import annotations

import sys
import urllib.request
import zipfile
from pathlib import Path

VERSION = "v1.3"
FILENAME = "DMS_ProteinGym_substitutions.zip"
BASE = f"https://marks.hms.harvard.edu/proteingym/ProteinGym_{VERSION}/{FILENAME}"
DEST = Path("/root/pg")


def main() -> None:
    DEST.mkdir(parents=True, exist_ok=True)
    zp = DEST / FILENAME
    if not zp.exists() or zp.stat().st_size < 1000:
        print(f"downloading {BASE}")
        req = urllib.request.Request(BASE, headers={"User-Agent": "asmctx/0.1"})
        with urllib.request.urlopen(req, timeout=120) as r:
            total = int(r.headers.get("Content-Length") or 0)
            print(f"  size: {total/1e6:.0f} MB")
            done = 0
            with open(zp, "wb") as f:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    f.write(chunk)
                    done += len(chunk)
                    if total and done % (50 << 20) < (1 << 20):
                        print(f"  {done/1e6:.0f} / {total/1e6:.0f} MB", flush=True)
    print(f"archive: {zp.stat().st_size/1e6:.0f} MB")

    out = DEST / "DMS_substitutions"
    if not out.exists():
        print("extracting...")
        with zipfile.ZipFile(zp) as z:
            names = z.namelist()
            print(f"  {len(names)} entries")
            z.extractall(DEST)
    csvs = sorted(DEST.rglob("*.csv"))
    print(f"CSV files on disk: {len(csvs)}")
    for c in csvs[:5]:
        print("  ", c.relative_to(DEST))


if __name__ == "__main__":
    sys.exit(main())
