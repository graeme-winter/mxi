#!/usr/bin/env python3
"""mxi-kabsch: the indexed spots in Kabsch space (mxi_ui/kabsch.py,
docs/ui.md) -- from a points file that mxi grid --points writes:

    mxi grid refined.rflx --points points.h5
    mxi-kabsch points.h5

Three orthogonal views of the chosen spots summed in their reflections'
frames, a profile along each axis with the single Gaussian's over it; raw or
scaled by sigma_D and sigma_M, eps3 or the rotation angle, about each spot's
prediction or centroid; the spots chosen by resolution, crossing time and
strength, or one at a time (Graeme, 29 November).
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

VERSION = "@PROJECT_VERSION@"
if VERSION.startswith("@"):
    try:
        from importlib.metadata import version as _version

        try:
            VERSION = _version("mxi")
        except Exception:  # noqa: BLE001 -- the CUDA build's wheel
            VERSION = _version("mxi-cuda")
    except Exception:  # noqa: BLE001 -- run from a checkout, not installed
        VERSION = "unknown"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="mxi-kabsch",
        description="the indexed spots in Kabsch space, from mxi grid --points",
    )
    parser.add_argument("points", help="the points file, from mxi grid --points")
    parser.add_argument("--version", action="version", version=f"mxi-kabsch {VERSION}")
    args = parser.parse_args(argv)
    import tkinter as tk

    from mxi_ui.kabsch import Viewer

    root = tk.Tk()
    root.withdraw()
    try:
        viewer = Viewer(root, args.points)
    except (OSError, ValueError, KeyError) as e:
        print(f"mxi-kabsch: {e}", file=sys.stderr)
        root.destroy()
        return 1
    viewer.top.bind(
        "<Destroy>", lambda e: root.quit() if e.widget is viewer.top else None
    )
    root.mainloop()
    try:
        root.destroy()
    except tk.TclError:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
