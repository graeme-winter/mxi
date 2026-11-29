"""mxeq capture: did integration's boxes hold all of each strong spot?

Graeme (29 November): on a clean data set in mxi-view a strong spot at low
resolution appears on images before its integration box does -- the
prediction misses the extremes of the rotation, so a box can lose the tails
of its spot, a loss that would scale with the intensity and so show in the
error model's b term. The indexed spots say where the signal was: spot
finding's bounding box holds every pixel of the spot above its threshold.
Each is matched to its reflection in the integrated table -- the same
experiment and Miller index, the nearest in rotation (a reflection can be
seen twice in a turn) -- and the two boxes compared:

    before   frames of the spot before its box begins
    after    frames of the spot after its box ends
    side     pixels of the spot outside the box on the detector
    dz       the spot's centroid less its prediction, in frames

reported overall and by crossing time (1/|zeta|), resolution and the spot's
strength, beside the median frames each spot and each box spans: a box
spans n_sigma rocking-curve widths either side of its prediction, so a
systematic overrun reads as a rocking curve wider, or heavier in its tails,
than the mosaicity model says. dz changing with the spot's strength says the
rocking curve is asymmetric: spot finding's threshold keeps a strong spot's
tails and only a weak one's peak, and refinement fits their average. On
insulin (ins10_1, the first 30 degrees) strong spots began before their box
twelve times as often as they ended after it, and dz ran from +0.13 frames
for the weakest quarter to -0.16 for the strongest, the same at every
crossing time, entering and exiting alike.

Spot finding can merge neighbouring spots into one box, which would read as
an overrun; such spots are counted like the rest.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import refl


@dataclass
class Bin:
    label: str
    n: int
    frac_before: float
    frac_after: float
    frac_side: float
    frames_before: float  #: median frames, over the spots that overrun before
    frames_after: float
    spot_depth: float  #: median frames the spot spans
    box_depth: float  #: median frames the box spans
    t_median: float = float("nan")
    dz: float = float("nan")  #: median spot centroid - prediction, frames


@dataclass
class Result:
    matched: int = 0
    unmatched: int = 0
    overlong: int = 0  #: spots deeper than twice their box, set aside
    overall: Bin | None = None
    by_crossing: list = field(default_factory=list)
    by_resolution: list = field(default_factory=list)
    by_strength: list = field(default_factory=list)


def overruns(spot, box):
    """Frames before and after, and pixels to the sides, by which each spot's
    bounding box (x0, x1, y0, y1, z0, z1, half-open) passes its box's."""
    before = np.maximum(0, box[:, 4] - spot[:, 4])
    after = np.maximum(0, spot[:, 5] - box[:, 5])
    side = (
        np.maximum(0, box[:, 0] - spot[:, 0])
        + np.maximum(0, spot[:, 1] - box[:, 1])
        + np.maximum(0, box[:, 2] - spot[:, 2])
        + np.maximum(0, spot[:, 3] - box[:, 3])
    )
    return before, after, side


def match(spot_id, spot_hkl, spot_z, box_id, box_hkl, box_z):
    """For each spot, the row of the box with its experiment and Miller index
    nearest it in rotation; -1 where there is none."""
    index = {}
    for r in range(len(box_id)):
        index.setdefault((int(box_id[r]), *map(int, box_hkl[r])), []).append(r)
    out = np.full(len(spot_id), -1, dtype=np.int64)
    for s in range(len(spot_id)):
        rows = index.get((int(spot_id[s]), *map(int, spot_hkl[s])))
        if rows:
            out[s] = rows[int(np.argmin(np.abs(box_z[rows] - spot_z[s])))]
    return out


def _bin(label, before, after, side, spot_depth, box_depth, t, dz):
    n = len(before)
    if n == 0:
        nan = float("nan")
        return Bin(label, 0, nan, nan, nan, nan, nan, nan, nan, nan, nan)
    b, a = before > 0, after > 0
    return Bin(
        label=label,
        n=n,
        frac_before=float(b.mean()),
        frac_after=float(a.mean()),
        frac_side=float((side > 0).mean()),
        frames_before=float(np.median(before[b])) if b.any() else 0.0,
        frames_after=float(np.median(after[a])) if a.any() else 0.0,
        spot_depth=float(np.median(spot_depth)),
        box_depth=float(np.median(box_depth)),
        t_median=float(np.median(t)),
        dz=float(np.nanmedian(dz)) if np.any(np.isfinite(dz)) else float("nan"),
    )


def analyse_arrays(spot_bbox, box_bbox, d, t, strength, bins=4, dz=None):
    """The comparison on matched arrays: each spot's bounding box and its
    box's, with resolution, the crossing time's proxy, the spot's summed
    intensity and its centroid less its prediction."""
    # A spot deeper than twice its box is likely not one spot -- neighbours
    # merged by spot finding, or a streak -- and would read as a long
    # overrun: set aside and counted (Graeme's case 3, 29 November: mean
    # overruns of hundreds of frames from a few such).
    spot_depth_all = (spot_bbox[:, 5] - spot_bbox[:, 4]).astype(float)
    box_depth_all = (box_bbox[:, 5] - box_bbox[:, 4]).astype(float)
    single = spot_depth_all <= 2.0 * box_depth_all
    if dz is None:
        dz = np.full(len(d), np.nan)
    spot_bbox, box_bbox = spot_bbox[single], box_bbox[single]
    d, t, strength, dz = d[single], t[single], strength[single], dz[single]
    before, after, side = overruns(spot_bbox, box_bbox)
    spot_depth = spot_depth_all[single]
    box_depth = box_depth_all[single]
    r = Result(matched=int(single.sum()), overlong=int((~single).sum()))
    r.overall = _bin("all", before, after, side, spot_depth, box_depth, t, dz)

    def split(values, labeller):
        edges = np.quantile(values, np.linspace(0, 1, bins + 1))
        out = []
        for k in range(bins):
            lo, hi = edges[k], edges[k + 1]
            upper = (values < hi) if k < bins - 1 else (values <= hi)
            sel = (values >= lo) & upper
            out.append(
                _bin(
                    labeller(lo, hi),
                    before[sel],
                    after[sel],
                    side[sel],
                    spot_depth[sel],
                    box_depth[sel],
                    t[sel],
                    dz[sel],
                )
            )
        return out

    r.by_crossing = split(t, lambda lo, hi: f"1/|z| {lo:.2f}-{hi:.2f}")
    r.by_resolution = split(-d, lambda lo, hi: f"d {-lo:.2f}-{-hi:.2f} A")
    r.by_strength = split(strength, lambda lo, hi: f"I {lo:.3g}-{hi:.3g}")
    return r


def gather(indexed, integrated):
    """Matched arrays from an indexed table (spot finding's boxes) and an
    integrated one (integration's boxes)."""
    for name, table, needs in (
        ("indexed", indexed, ("miller_index", "bbox", "xyzobs.px.value")),
        ("integrated", integrated, ("miller_index", "bbox", "xyzcal.px", "d", "zeta")),
    ):
        for need in needs:
            if need not in table.columns:
                raise ValueError(f"the {name} table needs the {need} column")

    def ids(table, n):
        if "id" in table.columns:
            return np.asarray(table["id"]).astype(int)
        return np.zeros(n, int)

    s_hkl = np.asarray(indexed["miller_index"]).reshape(-1, 3)
    s_id = ids(indexed, len(s_hkl))
    s_bbox = np.asarray(indexed["bbox"]).reshape(-1, 6).astype(np.int64)
    s_z = np.asarray(indexed["xyzobs.px.value"], dtype=float).reshape(-1, 3)[:, 2]
    if "intensity.sum.value" in indexed.columns:
        s_int = np.asarray(indexed["intensity.sum.value"], dtype=float)
    else:
        s_int = np.ones(len(s_hkl))
    keep = np.any(s_hkl != 0, axis=1) & (s_id >= 0)
    b_hkl = np.asarray(integrated["miller_index"]).reshape(-1, 3)
    b_id = ids(integrated, len(b_hkl))
    b_bbox = np.asarray(integrated["bbox"]).reshape(-1, 6).astype(np.int64)
    b_z = np.asarray(integrated["xyzcal.px"], dtype=float).reshape(-1, 3)[:, 2]
    d = np.asarray(integrated["d"], dtype=float)
    zeta = np.asarray(integrated["zeta"], dtype=float)
    idx = np.nonzero(keep)[0]
    m = match(s_id[idx], s_hkl[idx], s_z[idx], b_id, b_hkl, b_z)
    ok = m >= 0
    ok[ok] &= np.isfinite(zeta[m[ok]]) & (np.abs(zeta[m[ok]]) > 1e-6)
    rows, boxes = idx[ok], m[ok]
    return (
        s_bbox[rows],
        b_bbox[boxes],
        d[boxes],
        1.0 / np.abs(zeta[boxes]),
        s_int[rows],
        int(keep.sum() - ok.sum()),
        s_z[rows] - b_z[boxes],
    )


def report(r):
    def row(b):
        return (
            f"  {b.label:<24s} {b.n:7d} {100 * b.frac_before:7.1f} "
            f"{b.frames_before:6.1f} {100 * b.frac_after:7.1f} {b.frames_after:6.1f} "
            f"{100 * b.frac_side:6.1f} {b.spot_depth:6.1f} {b.box_depth:6.1f} "
            f"{b.dz:+7.3f}"
        )

    head = (
        f"  {'':<24s} {'spots':>7s} {'%before':>7s} {'frames':>6s} "
        f"{'%after':>7s} {'frames':>6s} {'%side':>6s} {'spot':>6s} {'box':>6s} "
        f"{'dz':>7s}"
    )
    unmatched = (
        f", {r.unmatched} not (no prediction of that index)" if r.unmatched else ""
    )
    lines = [
        "Integration's boxes against the indexed strong spots",
        f"{r.matched} spots matched to their reflections{unmatched}"
        + (
            f"; {r.overlong} set aside, deeper than twice their box (merged or "
            "streaked, likely not one spot)"
            if r.overlong
            else ""
        )
        + ".",
        "%before, %after: spots beginning before their box, ending after it, with "
        "the median frames by which; %side: spots passing it on the detector; spot, "
        "box: median frames each spans; dz: median spot centroid less its "
        "prediction, in frames (negative, early).",
        "",
        head,
        row(r.overall),
        "",
        "  by crossing time, fast to slow:",
    ]
    lines += [row(b) for b in r.by_crossing]
    lines += ["", "  by resolution, low to high:"]
    lines += [row(b) for b in r.by_resolution]
    lines += ["", "  by the spot's summed intensity, weak to strong:"]
    lines += [row(b) for b in r.by_strength]
    lines += [
        "",
        "  A box spans n_sigma (3) rocking-curve widths either side of the "
        "prediction: spots overrunning it systematically, more as they cross "
        "slowly or as they are strong, say the rocking curve is wider, or heavier "
        "in its tails, than the mosaicity model -- the signal beyond the box lost "
        "in proportion to the intensity. dz changing with the spot's strength says "
        "the rocking curve is asymmetric: spot finding's threshold keeps a strong "
        "spot's tails and a weak one's peak, and refinement fits their average.",
    ]
    return "\n".join(lines)


def run(indexed_path, integrated_path, bins=4):
    sb, bb, d, t, strength, unmatched, dz = gather(
        refl.load(indexed_path), refl.load(integrated_path)
    )
    if len(d) == 0:
        raise ValueError("no indexed spot matched a reflection in the integrated table")
    r = analyse_arrays(sb, bb, d, t, strength, bins, dz)
    r.unmatched = unmatched
    return report(r)
