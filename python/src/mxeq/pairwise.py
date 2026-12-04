"""Data sets scaled together, compared two at a time by resolution shell.

Several crystals -- or sweeps -- scaled together are on one scale, so two of
them that are isomorphous should agree within their errors, and two that are
not disagree, most where the difference in structure shows: often at high
resolution, sometimes in the low shells, where a change of solvent or cell
shows first. One number a pair for the whole data hides that; a matrix a shell,
every matrix on one colour scale, shows it.

Each data set is merged on its own -- inverse-variance means over the space
group's equivalents, Friedel mates together unless --anomalous -- and for each
pair, over the unique reflections both have in a shell,

    R_ij = sum |I_i - I_j| / sum (|I_i| + |I_j|) / 2

No scale is fitted between the two: they were scaled together, and a
difference of scale is part of what is to be seen. The denominator takes the
magnitudes: with signed intensities, a shell of weak data has a denominator
near zero and R without bound, which would set the colour scale; with
magnitudes, two data sets of pure noise read R = sqrt 2, 141 per cent, and
data with signal read as the usual R.

Each pair's R is also given as the R its sigmas alone predict, if the two were
the same crystal measured twice -- the mean |difference| of two Gaussians,
sqrt(2/pi) sqrt(sigma_i^2 + sigma_j^2), over the same denominator. R well above
it is a difference between the crystals (or their scaling); R at it is
counting noise, and says nothing of isomorphism. The page draws both.

Resolution comes from the experiments' cells, the mean of their reciprocal
metrics, not from the d column, so that a reflection is in one shell for every
pair. Shells hold equal numbers of the unique reflections any data set has.
The data sets are assumed consistently indexed: no operator is searched for.

    mxeq pairwise-r scaled.rflx
    mxeq pairwise-r scaled.expt scaled.refl --shells 8 --html pairwise.html
"""

from __future__ import annotations

import html
import json
import math
import os
from dataclasses import dataclass, field

import numpy as np

from . import equivalents as eq
from . import expt as expt_module
from . import refl

#: E|x| for x Gaussian of unit variance.
ROOT_2_OVER_PI = math.sqrt(2.0 / math.pi)


@dataclass
class DataSet:
    index: int  # the experiment's, as the table's id column numbers it
    name: str
    hkl: np.ndarray
    intensity: np.ndarray
    variance: np.ndarray


@dataclass
class Loaded:
    hall: str
    data_sets: list[DataSet]
    #: The mean of the data sets' reciprocal metrics, A^T A: 1/d^2 = h^T G h.
    metric: np.ndarray
    notes: list[str] = field(default_factory=list)


def _names(doc: dict) -> list[str]:
    """Each experiment's images, as a short name, or "" where there are none."""
    imagesets = doc.get("imageset", []) or []
    scans = doc.get("scan", []) or []
    out = []
    for e in doc.get("experiment", []):
        name = ""
        i = e.get("imageset")
        if isinstance(i, int) and 0 <= i < len(imagesets):
            s = imagesets[i] or {}
            path = s.get("template") or ""
            if not path and s.get("images"):
                path = s["images"][0]
            name = os.path.basename(str(path))
        j = e.get("scan")
        if name and isinstance(j, int) and 0 <= j < len(scans):
            r = scans[j].get("image_range")
            if r and len(r) == 2:
                name += f" {r[0]}-{r[1]}"
        out.append(name)
    return out


def load(expt_path: str, refl_path: str | None = None) -> Loaded:
    """Scaled data: one .rflx, or an .expt and its .refl.

    Observations as merging takes them, as `mxeq unique` does:
    intensity.scale.value over inverse_scale_factor, flagged scaled and not an
    outlier or excluded."""
    from . import rflx

    if refl_path is None and not rflx.is_hdf5(expt_path):
        raise ValueError(
            f"{expt_path} is not a .rflx: give the scaled .expt and its .refl"
        )
    refl_path = refl_path or expt_path
    e = expt_module.load(expt_path)
    try:
        names = _names(rflx.experiments_dict(expt_path))
    except Exception:  # a name is a courtesy; the numbers do not need it
        names = []
    t = refl.load(refl_path)
    c = t.columns
    for name in (
        "miller_index",
        "intensity.scale.value",
        "intensity.scale.variance",
        "inverse_scale_factor",
    ):
        if name not in c:
            raise ValueError(f"{refl_path} has no {name}: is it scaled?")
    if "id" not in c:
        raise ValueError(f"{refl_path} has no id column, to tell the data sets apart")

    flags = (
        np.asarray(c["flags"]).astype(np.int64)
        if "flags" in c
        else np.zeros(t.nrows, np.int64)
    )
    keep = (flags & (eq.OUTLIER_IN_SCALING | eq.EXCLUDED_FOR_SCALING)) == 0
    if np.any(flags & eq.SCALED):
        keep &= (flags & eq.SCALED) != 0
    isf = np.asarray(c["inverse_scale_factor"], float).ravel()
    value = np.asarray(c["intensity.scale.value"], float).ravel()
    var = np.asarray(c["intensity.scale.variance"], float).ravel()
    keep &= (isf > 0) & (var > 0) & np.isfinite(value)
    ids = np.asarray(c["id"]).astype(np.int64).ravel()
    hkl = np.asarray(c["miller_index"]).reshape(-1, 3).astype(np.int64)

    notes = []
    halls = set()
    metrics = []
    data_sets = []
    for i in np.unique(ids[keep]):
        i = int(i)
        if i < 0 or i >= len(e):
            notes.append(f"rows with id {i}, which names no experiment, left out")
            continue
        crystal = e[i].crystal
        if crystal is None or not crystal.hall:
            notes.append(f"experiment {i} has no crystal with a space group: left out")
            continue
        halls.add(crystal.hall.strip())
        a = crystal.setting
        metrics.append(a.T @ a)
        rows = keep & (ids == i)
        data_sets.append(
            DataSet(
                i,
                names[i] if i < len(names) else "",
                hkl[rows],
                value[rows] / isf[rows],
                var[rows] / isf[rows] ** 2,
            )
        )
    if len(data_sets) < 2:
        raise ValueError(
            f"{refl_path} has {len(data_sets)} data set with scaled observations: "
            "pairwise R needs at least two scaled together"
        )
    if len(halls) > 1:
        raise ValueError(
            "the data sets are in different space groups ("
            + ", ".join(sorted(halls))
            + "): scaled together, they should share one"
        )
    return Loaded(halls.pop(), data_sets, np.mean(metrics, axis=0), notes)


def _decode(keys: np.ndarray) -> np.ndarray:
    """The Miller index equivalents.asu_keys encoded, back from its key."""
    mask = (1 << 11) - 1
    return (
        np.column_stack(((keys >> 22) & mask, (keys >> 11) & mask, keys & mask)) - 1024
    )


@dataclass
class Merged:
    keys: np.ndarray  # (U,) the unique reflections any data set has, sorted
    intensity: np.ndarray  # (U, N), NaN where a data set has none
    variance: np.ndarray  # (U, N), of the mean
    inverse_d2: np.ndarray  # (U,)


def merge(loaded: Loaded, anomalous: bool = False) -> Merged:
    """Each data set merged on its own, into one matrix over the unique
    reflections any of them has."""
    n_sets = len(loaded.data_sets)
    keys = [eq.asu_keys(s.hkl, loaded.hall, anomalous) for s in loaded.data_sets]
    union = np.unique(np.concatenate(keys))
    intensity = np.full((len(union), n_sets), np.nan)
    variance = np.full((len(union), n_sets), np.nan)
    for j, (k, s) in enumerate(zip(keys, loaded.data_sets)):
        unique, inverse = np.unique(k, return_inverse=True)
        w = 1.0 / s.variance
        sw = np.bincount(inverse, weights=w)
        rows = np.searchsorted(union, unique)
        intensity[rows, j] = np.bincount(inverse, weights=w * s.intensity) / sw
        variance[rows, j] = 1.0 / sw
    h = _decode(union).astype(float)
    inverse_d2 = np.einsum("ni,ij,nj->n", h, loaded.metric, h)
    return Merged(union, intensity, variance, inverse_d2)


def shell_edges(inverse_d2: np.ndarray, n: int) -> np.ndarray:
    """Edges in 1/d^2 of n shells of equal counts, low resolution first."""
    edges = np.quantile(inverse_d2, np.linspace(0.0, 1.0, n + 1))
    edges[0], edges[-1] = inverse_d2.min(), inverse_d2.max()
    return edges


@dataclass
class Result:
    labels: list[str]  # each data set's experiment number
    names: list[str]
    #: (S,) shells' d limits, low resolution first
    d_max: np.ndarray
    d_min: np.ndarray
    #: (S + 1, N, N): every shell, then all of them pooled. NaN on the diagonal
    #: and where a pair has fewer than min_common reflections in common.
    r: np.ndarray
    expected: np.ndarray
    common: np.ndarray  # reflections in common, int
    unique: np.ndarray  # (S + 1, N): each data set's unique reflections
    min_common: int
    anomalous: bool
    space_group: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def relative(self) -> np.ndarray:
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.r / self.expected


def pairwise(merged: Merged, n_shells: int = 10) -> tuple[np.ndarray, ...]:
    """The sums each pair's R is made of, shell by shell: the |differences|,
    the half sums of magnitudes, the differences sigmas predict, and the counts.
    Each (S, N, N), symmetric, zero on the diagonal."""
    present = np.isfinite(merged.intensity)
    i_all = np.where(present, merged.intensity, 0.0)
    v_all = np.where(present, merged.variance, 0.0)
    edges = shell_edges(merged.inverse_d2, n_shells)
    shell = np.clip(
        np.searchsorted(edges, merged.inverse_d2, side="right") - 1, 0, n_shells - 1
    )
    n_sets = merged.intensity.shape[1]
    num = np.zeros((n_shells, n_sets, n_sets))
    den = np.zeros_like(num)
    noise = np.zeros_like(num)
    count = np.zeros((n_shells, n_sets, n_sets), dtype=np.int64)
    for s in range(n_shells):
        rows = shell == s
        p, x, v = present[rows], i_all[rows], v_all[rows]
        ax = np.abs(x)
        for i in range(n_sets - 1):
            both = p[:, i : i + 1] & p[:, i + 1 :]
            d = np.where(both, np.abs(x[:, i : i + 1] - x[:, i + 1 :]), 0.0).sum(0)
            m = np.where(both, 0.5 * (ax[:, i : i + 1] + ax[:, i + 1 :]), 0.0).sum(0)
            e = np.where(
                both, ROOT_2_OVER_PI * np.sqrt(v[:, i : i + 1] + v[:, i + 1 :]), 0.0
            ).sum(0)
            n = both.sum(0)
            for out, value in ((num, d), (den, m), (noise, e), (count, n)):
                out[s, i, i + 1 :] = value
                out[s, i + 1 :, i] = value
    return edges, shell, num, den, noise, count


def analyse(
    loaded: Loaded, n_shells: int = 10, min_common: int = 20, anomalous: bool = False
) -> Result:
    merged = merge(loaded, anomalous)
    edges, shell, num, den, noise, count = pairwise(merged, n_shells)
    # All shells pooled: the sums added, so that the whole is the ratio of the
    # totals and not a mean of ratios.
    num = np.concatenate([num, num.sum(0, keepdims=True)])
    den = np.concatenate([den, den.sum(0, keepdims=True)])
    noise = np.concatenate([noise, noise.sum(0, keepdims=True)])
    count = np.concatenate([count, count.sum(0, keepdims=True)])
    ok = (count >= max(min_common, 1)) & (den > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(ok, num / den, np.nan)
        expected = np.where(ok, noise / den, np.nan)
    present = np.isfinite(merged.intensity)
    unique = np.array(
        [present[shell == s].sum(0) for s in range(n_shells)] + [present.sum(0)]
    )
    with np.errstate(divide="ignore"):
        d = 1.0 / np.sqrt(edges)
    return Result(
        labels=[str(s.index) for s in loaded.data_sets],
        names=[s.name for s in loaded.data_sets],
        d_max=d[:-1],
        d_min=d[1:],
        r=r,
        expected=expected,
        common=count,
        unique=unique,
        min_common=min_common,
        anomalous=anomalous,
        space_group=space_group_name(loaded.hall),
        notes=list(loaded.notes),
    )


def cluster_order(result: Result) -> np.ndarray:
    """The data sets in the order of an average-linkage tree on the pooled R,
    so that groups that agree sit together in every matrix. A pair with too
    little in common counts as the worst pair there is."""
    from scipy.cluster.hierarchy import leaves_list, linkage
    from scipy.spatial.distance import squareform

    r = result.r[-1].copy()
    n = len(r)
    if n < 3:
        return np.arange(n)
    finite = r[np.isfinite(r)]
    worst = float(finite.max()) if finite.size else 1.0
    r = np.where(np.isfinite(r), r, worst)
    np.fill_diagonal(r, 0.0)
    r = 0.5 * (r + r.T)
    return leaves_list(linkage(squareform(r, checks=False), method="average"))


def _shell_label(result: Result, s: int) -> str:
    if s == len(result.d_max):
        return f"all, {result.d_max[0]:.2f}-{result.d_min[-1]:.2f} A"
    return f"{result.d_max[s]:.2f}-{result.d_min[s]:.2f} A"


def _median(x) -> float:
    x = np.asarray(x)[np.isfinite(x)]
    return float(np.median(x)) if x.size else float("nan")


def _pct(x: float, width: int = 6) -> str:
    return f"{100.0 * x:{width}.1f}" if np.isfinite(x) else " " * (width - 1) + "-"


def report(result: Result, order=None, matrices: bool = True) -> str:
    n = len(result.labels)
    order = np.arange(n) if order is None else np.asarray(order)
    iu = np.triu_indices(n, 1)
    out = [
        f"{n} data sets scaled together, {n * (n - 1) // 2} pairs, "
        f"{len(result.d_max)} shells of equal counts"
        + (", Friedel mates apart" if result.anomalous else ""),
        "R_ij = sum |I_i - I_j| / sum (|I_i| + |I_j|)/2 over the unique "
        "reflections both have; no scale fitted",
        "R expected: from the sigmas alone, were the two the same crystal "
        "measured twice; pure noise reads 141 per cent",
    ]
    out += [f"note: {note}" for note in result.notes]
    out += ["", "Data sets"]
    out.append(f"  {'#':>4} {'unique':>8} {'R to the rest':>14}  images")
    for i in range(n):
        others = np.delete(result.r[-1, i], i)
        out.append(
            f"  {result.labels[i]:>4} {result.unique[-1, i]:8d} "
            f"{_pct(_median(others), 14)}  {result.names[i]}"
        )
    out.append("  (R to the rest: the median, in per cent, over all resolution)")

    out += ["", "By shell, per cent: medians over the pairs, the range of R"]
    out.append(
        f"  {'shell':>22} {'pairs':>6} {'common':>7} {'R':>6} {'min':>6} "
        f"{'max':>6} {'R exp':>6} {'R/Rexp':>7}"
    )
    for s in range(len(result.d_max) + 1):
        r = result.r[s][iu]
        ok = np.isfinite(r)
        ratio = _median(result.relative[s][iu])
        out.append(
            f"  {_shell_label(result, s):>22} {int(ok.sum()):6d} "
            f"{int(np.median(result.common[s][iu])):7d} {_pct(_median(r))} "
            f"{_pct(np.min(r[ok]) if ok.any() else np.nan)} "
            f"{_pct(np.max(r[ok]) if ok.any() else np.nan)} "
            f"{_pct(_median(result.expected[s][iu]))} "
            + (f"{ratio:7.2f}" if np.isfinite(ratio) else "      -")
        )
    if not matrices:
        return "\n".join(out)

    out += [
        "",
        "R, per cent, each shell (- on the diagonal, or fewer than "
        f"{result.min_common} reflections in common)",
    ]
    head = "  " + " " * 5 + "".join(f"{result.labels[j]:>6}" for j in order)
    for s in range(len(result.d_max) + 1):
        out += ["", f"  {_shell_label(result, s)}", head]
        for i in order:
            out.append(
                f"  {result.labels[i]:>5}"
                + "".join(_pct(result.r[s, i, j]) for j in order)
            )
    return "\n".join(out)


def write_csv(result: Result, path: str) -> None:
    n = len(result.labels)
    with open(path, "w") as f:
        f.write("shell,d_max,d_min,i,j,common,r,r_expected\n")
        for s in range(len(result.d_max) + 1):
            if s < len(result.d_max):
                label, hi, lo = str(s + 1), result.d_max[s], result.d_min[s]
            else:
                label, hi, lo = "all", result.d_max[0], result.d_min[-1]
            for i in range(n):
                for j in range(i + 1, n):
                    f.write(
                        f"{label},{hi:.4f},{lo:.4f},{result.labels[i]},"
                        f"{result.labels[j]},{result.common[s, i, j]},"
                        f"{result.r[s, i, j]:.6g},{result.expected[s, i, j]:.6g}\n"
                    )


#: As mxeq's other pages, and mxi correlation's: one version of plotly, from
#: its CDN unless --plotly names another source.
PLOTLY_CDN = "https://cdn.plot.ly/plotly-2.27.0.min.js"

#: mxi correlation's page: its style, and Viridis for its matrices.
STYLE = (
    "body{font-family:sans-serif;margin:2em;max-width:1100px}"
    "table{border-collapse:collapse}td,th{padding:2px 10px;text-align:right}"
    "th{border-bottom:1px solid #888}.plot{margin:1em 0}"
)
MISSING = "#d9d9d9"  # too little in common: a grey Viridis does not reach


def space_group_name(hall: str) -> str:
    try:
        import gemmi

        sg = gemmi.find_spacegroup_by_ops(gemmi.symops_from_hall(hall))
        return sg.xhm() if sg else hall.strip()
    except Exception:
        return hall.strip()


def _round(x: float, digits: int = 4):
    """A number for JSON: None for NaN, which JSON has no word for."""
    if not np.isfinite(x):
        return None
    return float(f"{x:.{digits}g}")


def _nice_ceiling(x: float) -> float:
    if not np.isfinite(x) or x <= 0:
        return 1.0
    step = 10 ** math.floor(math.log10(x))
    for m in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if m * step >= x:
            return m * step
    return 10 * step


def _html_shell(result: Result, s: int) -> str:
    return _shell_label(result, s).replace(" A", " \u00c5")


def _matrices(
    result: Result,
    values: np.ndarray,
    order: np.ndarray,
    limits: tuple[float, float],
    bar_title: str,
    value_name: str,
    value_format: str,
) -> tuple[list, dict]:
    """A heat map a shell, all resolution first, every one bound to one
    coloraxis: one colour bar, one scale, by construction. The data sets on
    category axes in the order given, as mxi correlation's matrices are."""
    n = len(order)
    labels = [result.labels[i] for i in order]
    panels = [len(result.d_max)] + list(range(len(result.d_max)))
    cols = min(3, len(panels))
    rows = math.ceil(len(panels) / cols)
    right = 0.9  # the colour bar to the right of the grid
    # Square cells without scaleanchor, which would shrink a panel inside its
    # domain and leave its title adrift: each panel as tall as it is wide on
    # the page's 1100 pixels, less the margins.
    margin = {"t": 40, "l": 50, "r": 20, "b": 30}
    panel_px = (right / cols - 0.05) * (1100 - margin["l"] - margin["r"])
    title_px, gap_px = 28, 40
    height = int(rows * (panel_px + title_px + gap_px) + margin["t"] + margin["b"])
    traces, annotations, layout = [], [], {}
    step = max(1, math.ceil(n / 16))
    ticks = labels[::step]
    for k, s in enumerate(panels):
        r, c = divmod(k, cols)
        suffix = "" if k == 0 else str(k + 1)
        x0 = c * right / cols + 0.02
        x1 = (c + 1) * right / cols - 0.03
        top = 1.0 - r / rows - title_px / height
        bottom = 1.0 - (r + 1) / rows + gap_px / height
        v = values[s][np.ix_(order, order)]
        common = result.common[s][np.ix_(order, order)]
        r_pct = 100.0 * result.r[s][np.ix_(order, order)]
        e_pct = 100.0 * result.expected[s][np.ix_(order, order)]
        off = ~np.eye(n, dtype=bool)
        z = [
            [_round(v[a, b]) if off[a, b] else None for b in range(n)] for a in range(n)
        ]
        custom = [
            [
                [int(common[a, b]), _round(r_pct[a, b], 3), _round(e_pct[a, b], 3)]
                for b in range(n)
            ]
            for a in range(n)
        ]
        missing = [
            [1 if off[a, b] and not np.isfinite(v[a, b]) else None for b in range(n)]
            for a in range(n)
        ]
        traces.append(
            {
                "type": "heatmap",
                "x": labels,
                "y": labels,
                "z": z,
                "customdata": custom,
                "coloraxis": "coloraxis",
                "xaxis": "x" + suffix,
                "yaxis": "y" + suffix,
                "xgap": 1 if n <= 40 else 0,
                "ygap": 1 if n <= 40 else 0,
                "hovertemplate": "data sets %{y} and %{x}<br>"
                + value_name
                + " %{z:"
                + value_format
                + "}"
                + (" per cent" if value_name == "R" else "")
                + (
                    "<br>R expected %{customdata[2]} per cent"
                    if value_name == "R"
                    else "<br>R %{customdata[1]}, expected %{customdata[2]} per cent"
                )
                + "<br>%{customdata[0]} unique in common"
                "<extra>" + _html_shell(result, s) + "</extra>",
            }
        )
        if any(m is not None for row in missing for m in row):
            traces.append(
                {
                    "type": "heatmap",
                    "x": labels,
                    "y": labels,
                    "z": missing,
                    "colorscale": [[0, MISSING], [1, MISSING]],
                    "showscale": False,
                    "xaxis": "x" + suffix,
                    "yaxis": "y" + suffix,
                    "xgap": 1 if n <= 40 else 0,
                    "ygap": 1 if n <= 40 else 0,
                    "customdata": [[int(x) for x in row] for row in common],
                    "hovertemplate": "data sets %{y} and %{x}<br>%{customdata} "
                    f"unique in common, fewer than {result.min_common}<extra></extra>",
                }
            )
        axis = {
            "type": "category",
            "tickfont": {"size": 9},
            "tickvals": ticks,
            "ticktext": ticks,
            "showgrid": False,
            "zeroline": False,
        }
        layout["xaxis" + suffix] = {
            **axis,
            "domain": [x0, x1],
            "anchor": "y" + suffix,
        }
        layout["yaxis" + suffix] = {
            **axis,
            "domain": [bottom, top],
            "anchor": "x" + suffix,
            "autorange": "reversed",
        }
        annotations.append(
            {
                "text": _html_shell(result, s),
                "xref": "paper",
                "yref": "paper",
                "x": 0.5 * (x0 + x1),
                "y": top,
                "xanchor": "center",
                "yanchor": "bottom",
                "showarrow": False,
                "font": {"size": 13},
            }
        )
    layout.update(
        {
            "height": height,
            "margin": margin,
            "showlegend": False,
            "annotations": annotations,
            "coloraxis": {
                "colorscale": "Viridis",
                # Agreement yellow, as in mxi correlation's matrices, where
                # high correlation is yellow: low R is agreement here.
                "reversescale": True,
                "cmin": limits[0],
                "cmax": limits[1],
                "colorbar": {
                    "title": {"text": bar_title, "side": "right"},
                    "len": min(0.7, 700.0 / height),
                    "y": 1.0 - 0.5 * min(0.7, 700.0 / height),
                    "x": 0.93,
                },
            },
        }
    )
    return traces, layout


def _limits(values: np.ndarray, given) -> tuple[float, float]:
    if given is not None:
        return float(given[0]), float(given[1])
    finite = values[np.isfinite(values)]
    return 0.0, _nice_ceiling(float(finite.max()) if finite.size else 1.0)


def write_html(
    result: Result,
    path: str,
    source: str,
    order=None,
    limits=None,
    relative_limits=None,
    plotly_src: str = PLOTLY_CDN,
) -> tuple[tuple[float, float], tuple[float, float]]:
    """The page: the tables, then R a shell and R over its prediction a
    shell, each set of matrices on one colour scale -- by default from zero to
    the largest value any of them holds. Returns the two scales."""
    n = len(result.labels)
    order = np.arange(n) if order is None else np.asarray(order)
    iu = np.triu_indices(n, 1)
    r_pct = 100.0 * result.r
    relative = result.relative
    r_limits = _limits(r_pct, limits)
    rel_limits = _limits(relative, relative_limits)
    e = html.escape
    ordering = (
        "in the file's order"
        if np.array_equal(order, np.arange(n))
        else "in the order of an average-linkage tree on R over all resolution"
    )

    out = [
        '<!DOCTYPE html><html><head><meta charset="utf-8"><title>'
        f"mxeq pairwise-r: {e(source)}</title>"
        f'<script src="{e(plotly_src, quote=True)}"></script>'
        f"<style>{STYLE}</style></head><body>",
        "<h1>mxeq pairwise-r</h1>",
        f"<p>{n} data sets of {e(source)}, scaled together"
        + (f", in {e(result.space_group)}" if result.space_group else "")
        + f": {n * (n - 1) // 2} pairs, {len(result.d_max)} resolution shells of "
        "equal counts"
        + (", Friedel mates apart" if result.anomalous else "")
        + ". Each data set merged on its own; for each pair, over the unique "
        "reflections both have, R = &Sigma;|I<sub>i</sub> &minus; I<sub>j</sub>| / "
        "&Sigma;(|I<sub>i</sub>| + |I<sub>j</sub>|)/2, no scale fitted. R expected "
        "is what the two data sets' sigmas alone predict, were they one crystal "
        "measured twice: R at it is counting noise, R above it a difference "
        "between the crystals. Two data sets of pure noise read 141 per cent.</p>",
    ]
    for note in result.notes:
        out.append(f"<p>Note: {e(note)}</p>")

    out.append(
        "<h2>Data sets</h2><table><tr><th>data set</th><th>unique</th>"
        "<th>median R to the rest, per cent</th>"
        '<th style="text-align:left">images</th></tr>'
    )
    for i in range(n):
        others = np.delete(result.r[-1, i], i)
        out.append(
            f"<tr><td>{e(result.labels[i])}</td><td>{result.unique[-1, i]}</td>"
            f"<td>{_pct(_median(others)).strip()}</td>"
            f'<td style="text-align:left">{e(result.names[i])}</td></tr>'
        )
    out.append("</table>")

    out.append(
        "<h2>By shell</h2><p>Per cent, the medians over the pairs; the range "
        "of R.</p><table><tr><th>resolution</th><th>pairs</th><th>in common"
        "</th><th>R</th><th>min</th><th>max</th><th>R expected</th>"
        "<th>R / R expected</th></tr>"
    )
    for s in range(len(result.d_max) + 1):
        r = result.r[s][iu]
        ok = np.isfinite(r)
        ratio = _median(relative[s][iu])
        cells = [
            _html_shell(result, s),
            str(int(ok.sum())),
            str(int(np.median(result.common[s][iu]))),
            _pct(_median(r)).strip(),
            _pct(np.min(r[ok]) if ok.any() else np.nan).strip(),
            _pct(np.max(r[ok]) if ok.any() else np.nan).strip(),
            _pct(_median(result.expected[s][iu])).strip(),
            f"{ratio:.2f}" if np.isfinite(ratio) else "-",
        ]
        out.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")
    out.append("</table>")

    grey = f" Grey: fewer than {result.min_common} unique reflections in common."
    figures = [
        (
            "Pairwise R, by resolution",
            r_pct,
            r_limits,
            "R, per cent",
            "R",
            ".1f",
            f"Every matrix on one colour scale, {r_limits[0]:g} to "
            f"{r_limits[1]:g} per cent, yellow where data sets agree; the data "
            f"sets {ordering}." + grey,
        ),
        (
            "R over the R the sigmas predict, by resolution",
            relative,
            rel_limits,
            "R / R expected",
            "R / R expected",
            ".2f",
            f"Every matrix on one colour scale, {rel_limits[0]:g} to "
            f"{rel_limits[1]:g}: 1 is counting noise, more a difference between "
            "the crystals." + grey,
        ),
    ]
    for k, (heading, values, lim, bar, name, fmt, caption) in enumerate(figures, 1):
        traces, layout = _matrices(result, values, order, lim, bar, name, fmt)
        out.append(f"<h2>{heading}</h2>\n<p>{caption}</p>")
        out.append(
            f'<div class="plot" id="plot{k}"></div><script>'
            f"Plotly.newPlot('plot{k}', {json.dumps(traces)}, "
            f"{json.dumps(layout)}, {{responsive: true}});</script>"
        )
    out.append("</body></html>\n")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(out))
    return r_limits, rel_limits
