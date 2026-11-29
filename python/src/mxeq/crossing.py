"""mxeq crossing: is the error model's fractional term the same for every
reflection, or smaller for those that take longer to cross the sphere?

Graeme's hypothesis (28 November): the incident beam is not uniform in time
but has pseudo-random structure, which the error model's b I term absorbs.
A reflection integrates the beam over its crossing time T, so if the beam's
fluctuation has a correlation time tau much shorter than T, its share of the
integrated intensity falls as sqrt(tau / T): b is then not one number but
smaller for reflections that cross slowly -- at low resolution and near the
rotation axis, where the Lorentz factor is large -- and larger for those that
cross quickly. One fitted b would then overestimate the first's sigmas and
underestimate the second's: as mxi's strongest reflections showed, their
scatter over sigma 0.89 in Aimless's table.

The test. Each observation's deviation from the mean of its equivalents,
leaving itself out, over the sigma that difference should have:

    delta = (x - mean_others) / sqrt(sigma^2 + sigma(mean_others)^2)

with x = I / g and sigma = sigma(I) / g, the scaled intensity and its sigma
as scaling wrote them. Where the sigmas are right, delta's spread (SdF, as
Aimless calls it) is 1; above 1 they are too small, below too large. SdF in
resolution shells, and within each shell in bins of the crossing time's
proxy 1/|zeta| -- so that crossing time is separated from resolution, with
which it is correlated -- for all observations and for the strong, where the
b term dominates the variance. Within each shell the bins are quantiles of
1/|zeta|: low resolution and high each have their own slow and fast.

The prediction, as one number: the slope of log SdF against log(1/|zeta|)
for strong observations, the shells' own levels taken out. Beam noise that
averages out over the crossing predicts it negative -- towards -1/2 where
the b term is the whole of the variance; a b that is the same for every
reflection, zero. The frames each spot spans (bbox), a more direct measure
of its crossing, are reported beside it.

Other things could give a negative slope too -- errors in modelling the
rocking curve, or profiles in z coarser for spots on few images, both larger
for fast crossings -- so a negative slope supports the hypothesis without
proving it. The decisive test is the incident flux measured during the
collection, and the images normalised by it: beam noise would then shrink b,
the others would not.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import expt, refl
from .equivalents import asu_keys

#: The scaling flags: an outlier, excluded, or excluded by the user.
_BAD_FOR_SCALING = (1 << 23) | (1 << 24) | (1 << 25)


@dataclass
class Cell:
    shell: int
    zbin: int
    n: int
    n_strong: int
    sdf: float  #: the spread of delta, all observations
    sdf_strong: float  #: the spread of delta, I / sigma above the threshold
    t_median: float  #: median 1 / |zeta|
    frames_median: float  #: median frames spanned, nan without bbox
    #: median fractional deviation of the strong from their equivalents
    bias_strong: float = float("nan")


@dataclass
class Result:
    shells: list = field(default_factory=list)  #: (d_max, d_min) per shell
    cells: list = field(default_factory=list)  #: Cell, shell by shell
    slope_strong: float = float("nan")  #: d log SdF / d log(1/|zeta|), strong
    slope_all: float = float("nan")
    observations: int = 0
    strong_threshold: float = 10.0


def deviations(keys: np.ndarray, x: np.ndarray, s: np.ndarray) -> np.ndarray:
    """Each observation's deviation from the inverse-variance mean of its
    equivalents, itself left out, over the sigma that difference should
    have. NaN where it has no equivalent."""
    _, inverse = np.unique(keys, return_inverse=True)
    w = 1.0 / (s * s)
    W = np.bincount(inverse, weights=w)
    S = np.bincount(inverse, weights=w * x)
    n = np.bincount(inverse)
    W_others = W[inverse] - w
    # Where one observation outweighs the rest so far that their weight
    # cancels to nothing in floating point, its deviation is undefined.
    usable = W_others > 1e-12 * W[inverse]
    safe = np.where(usable, W_others, 1.0)
    mean_others = (S[inverse] - w * x) / safe
    delta = (x - mean_others) / np.sqrt(s * s + 1.0 / safe)
    delta[~usable] = np.nan
    delta[n[inverse] < 2] = np.nan
    return delta


def fractional_deviations(keys: np.ndarray, x: np.ndarray, s: np.ndarray) -> np.ndarray:
    """Each observation's deviation from the inverse-variance mean of its
    equivalents, itself left out, as a fraction of that mean: a bias where
    the excess near the axis is a correction's error (the Lorentz factor,
    absorption), scatter about zero where it is noise. NaN where it has no
    equivalent or their mean is not positive."""
    _, inverse = np.unique(keys, return_inverse=True)
    w = 1.0 / (s * s)
    W = np.bincount(inverse, weights=w)
    S = np.bincount(inverse, weights=w * x)
    n = np.bincount(inverse)
    W_others = W[inverse] - w
    usable = (W_others > 1e-12 * W[inverse]) & (n[inverse] >= 2)
    safe = np.where(usable, W_others, 1.0)
    mean_others = (S[inverse] - w * x) / safe
    out = np.full(len(x), np.nan)
    good = usable & (mean_others > 0)
    out[good] = (x[good] - mean_others[good]) / mean_others[good]
    return out


def _spread(v: np.ndarray) -> float:
    v = v[np.isfinite(v)]
    return float(np.sqrt(np.mean(v * v))) if v.size >= 10 else float("nan")


def _slope(cells: list, attribute: str) -> float:
    """log SdF on log(1/|zeta|), each shell's own means taken out first, so
    that only the trend within shells is fitted."""
    xs, ys = [], []
    for shell in sorted({c.shell for c in cells}):
        own = [
            c
            for c in cells
            if c.shell == shell
            and np.isfinite(getattr(c, attribute))
            and getattr(c, attribute) > 0
            and c.t_median > 0
        ]
        if len(own) < 2:
            continue
        lx = np.log([c.t_median for c in own])
        ly = np.log([getattr(c, attribute) for c in own])
        xs.extend(lx - lx.mean())
        ys.extend(ly - ly.mean())
    xs, ys = np.asarray(xs), np.asarray(ys)
    if xs.size < 3 or np.sum(xs * xs) == 0:
        return float("nan")
    return float(np.sum(xs * ys) / np.sum(xs * xs))


def analyse_arrays(
    keys: np.ndarray,
    x: np.ndarray,
    s: np.ndarray,
    d: np.ndarray,
    t: np.ndarray,
    frames: np.ndarray | None = None,
    shells: int = 4,
    bins: int = 4,
    strong: float = 10.0,
) -> Result:
    """The analysis on arrays: equivalence keys, scaled intensities and
    sigmas, resolution, the crossing time's proxy (1/|zeta|), and the frames
    each spot spans if known."""
    delta = deviations(keys, x, s)
    fraction = fractional_deviations(keys, x, s)
    ok = np.isfinite(delta) & np.isfinite(d) & np.isfinite(t) & (t > 0)
    if frames is None:
        frames = np.full(len(x), np.nan)
    out = Result(observations=int(ok.sum()), strong_threshold=strong)
    idx = np.nonzero(ok)[0]
    order = idx[np.argsort(-d[idx])]  # low resolution first
    for k in range(shells):
        part = order[len(order) * k // shells : len(order) * (k + 1) // shells]
        if part.size == 0:
            continue
        out.shells.append((float(d[part].max()), float(d[part].min())))
        edges = np.quantile(t[part], np.linspace(0, 1, bins + 1))
        for b in range(bins):
            lo, hi = edges[b], edges[b + 1]
            sel = part[
                (t[part] >= lo) & ((t[part] < hi) if b < bins - 1 else (t[part] <= hi))
            ]
            strong_sel = sel[x[sel] / s[sel] > strong]
            out.cells.append(
                Cell(
                    shell=k,
                    zbin=b,
                    n=int(sel.size),
                    n_strong=int(strong_sel.size),
                    sdf=_spread(delta[sel]),
                    sdf_strong=_spread(delta[strong_sel]),
                    t_median=float(np.median(t[sel])) if sel.size else float("nan"),
                    bias_strong=(
                        float(np.nanmedian(fraction[strong_sel]))
                        if strong_sel.size >= 10
                        and np.any(np.isfinite(fraction[strong_sel]))
                        else float("nan")
                    ),
                    frames_median=(
                        float(np.nanmedian(frames[sel]))
                        if sel.size and np.any(np.isfinite(frames[sel]))
                        else float("nan")
                    ),
                )
            )
    out.slope_strong = _slope(out.cells, "sdf_strong")
    out.slope_all = _slope(out.cells, "sdf")
    return out


#: The intensities that can be judged, and the corrections scaling applies to
#: each (mxi scale, as dials.scale's combine_intensities): lp / qe for the
#: profile-fitted, which estimate the whole reflection; lp / (qe partiality)
#: for the summed, which count only the part recorded. "scale" is what scaling
#: wrote, the two combined, its error model applied; sum and prf carry
#: integration's own variances, so their SdF levels differ -- their trends
#: with crossing time are what to compare (Graeme, 29 November: whether the
#: excess at slow crossings is the profile model's). For sum and prf, only
#: reflections of partiality 0.95 or more, the same set for both.
INTENSITIES = ("scale", "sum", "prf")


def gather(
    table, experiments, anomalous=False, intensity="scale", fully_measured=False
):
    """The arrays analyse_arrays wants, from a scaled table: observations
    scaling used, with a scale factor, a variance and zeta; the intensity
    scaled, or the summed or profile-fitted one corrected as scaling does."""
    if intensity not in INTENSITIES:
        raise ValueError(f"intensity {intensity}: one of {', '.join(INTENSITIES)}")
    c = table.columns
    value_col = (
        "intensity.scale.value"
        if intensity == "scale"
        else f"intensity.{intensity}.value"
    )
    variance_col = value_col.replace(".value", ".variance")
    needs = [
        "miller_index",
        value_col,
        variance_col,
        "inverse_scale_factor",
        "d",
        "zeta",
    ]
    if intensity != "scale":
        needs += ["lp", "qe"] + (["partiality"] if intensity == "sum" else [])
    for need in needs:
        if need not in c:
            raise ValueError(
                f"needs the {need} column: a scaled file from mxi or DIALS"
            )
    halls = {e.crystal.hall for e in experiments.experiments if e.crystal is not None}
    if len(halls) != 1 or not next(iter(halls)):
        raise ValueError("needs one space group over every experiment")
    hall = next(iter(halls))
    hkl = np.asarray(table["miller_index"]).reshape(-1, 3)
    g = np.asarray(table["inverse_scale_factor"], dtype=float)
    i = np.asarray(table[value_col], dtype=float)
    v = np.asarray(table[variance_col], dtype=float)
    if intensity != "scale":
        factor = np.asarray(table["lp"], dtype=float) / np.asarray(
            table["qe"], dtype=float
        )
        if intensity == "sum":
            factor = factor / np.asarray(table["partiality"], dtype=float)
        i = i * factor
        v = v * factor * factor
    d = np.asarray(table["d"], dtype=float)
    zeta = np.asarray(table["zeta"], dtype=float)
    flags = (
        np.asarray(table["flags"]).astype(np.int64)
        if "flags" in c
        else np.zeros(len(g), np.int64)
    )
    frames = None
    if "bbox" in c:
        bbox = np.asarray(table["bbox"]).reshape(-1, 6)
        frames = (bbox[:, 5] - bbox[:, 4]).astype(float)
    good = (
        ((flags & _BAD_FOR_SCALING) == 0)
        & (g > 0)
        & (v > 0)
        & np.isfinite(i)
        & np.isfinite(v)
        & np.isfinite(d)
        & np.isfinite(zeta)
        & (np.abs(zeta) > 1e-6)
        & np.any(hkl != 0, axis=1)
    )
    if intensity != "scale" and "partiality" in c:
        # Summed and profile-fitted compared on the same reflections, those
        # recorded essentially whole: a partial's summed intensity is divided
        # by its partiality, which amplifies its errors whatever its crossing.
        good &= np.asarray(table["partiality"], dtype=float) >= 0.95
    if fully_measured:
        # Only reflections whose whole profile fell on valid pixels (Graeme's
        # case 3, 29 November: near-axis spots land along one line of the
        # detector -- if gaps or masks run along it, the excess there could be
        # spots partly lost).
        if "profile.measured" not in c:
            raise ValueError("--fully-measured needs the profile.measured column")
        good &= np.asarray(table["profile.measured"], dtype=float) >= 0.999
    sel = np.nonzero(good)[0]
    keys = asu_keys(hkl[sel], hall, anomalous)
    x = i[sel] / g[sel]
    s = np.sqrt(v[sel]) / g[sel]
    t = 1.0 / np.abs(zeta[sel])
    return keys, x, s, d[sel], t, (frames[sel] if frames is not None else None)


def report(r: Result, bins: int = 4, relative: bool = False) -> str:
    lines = [
        "The error model's calibration by resolution and crossing time",
        f"{r.observations} observations with an equivalent; SdF, the spread of each "
        "one's deviation from its equivalents' mean over its sigma: 1 where the "
        "sigmas are right, under 1 too large, over 1 too small.",
        f"Within each shell, bins of the crossing time's proxy 1/|zeta|, fast to "
        f"slow; strong: I/sigma above {r.strong_threshold:g}.",
        "",
    ]
    head = f"  {'d range (A)':>14s} {'':6s}" + "".join(
        f" {'bin ' + str(b + 1):>9s}" for b in range(bins)
    )
    for k, (hi, lo) in enumerate(r.shells):
        own = [c for c in r.cells if c.shell == k]
        if k == 0:
            lines.append(head)
        rng = f"{hi:6.2f}-{lo:5.2f}"
        lines.append(
            f"  {rng:>14s} {'1/|z|':6s}" + "".join(f" {c.t_median:9.2f}" for c in own)
        )
        if any(np.isfinite(c.frames_median) for c in own):
            lines.append(
                f"  {'':14s} {'frames':6s}"
                + "".join(f" {c.frames_median:9.1f}" for c in own)
            )
        # Integration's own variances, without the error model, give SdF levels
        # of no meaning for strong reflections; the trend within a shell, over
        # its fastest bin, is what sum and prf can show.
        base = own[0].sdf if relative and own and np.isfinite(own[0].sdf) else 1.0
        base_s = (
            next((c.sdf_strong for c in own if np.isfinite(c.sdf_strong)), float("nan"))
            if relative
            else 1.0
        )
        label = "SdF/1st" if relative else "SdF"
        lines.append(
            f"  {'':14s} {label:6s}" + "".join(f" {c.sdf / base:9.3f}" for c in own)
        )
        lines.append(
            f"  {'':14s} {'strong':6s}"
            + "".join(
                (
                    f" {c.sdf_strong / base_s:9.3f}"
                    if np.isfinite(c.sdf_strong) and np.isfinite(base_s)
                    else f" {'-':>9s}"
                )
                for c in own
            )
        )
        lines.append(
            f"  {'':14s} {'bias %':6s}"
            + "".join(
                (
                    f" {100.0 * c.bias_strong:+9.2f}"
                    if np.isfinite(c.bias_strong)
                    else f" {'-':>9s}"
                )
                for c in own
            )
        )
        lines.append(f"  {'':14s} {'n':6s}" + "".join(f" {c.n:9d}" for c in own))
    lines += [
        "",
        f"Slope of log SdF on log(1/|zeta|), within shells: strong {r.slope_strong:+.3f}, "
        f"all {r.slope_all:+.3f}",
        "  Beam noise averaging out over the crossing predicts the strong slope "
        "negative, towards -1/2 where b dominates; one b for every reflection, "
        "zero. A negative slope supports the hypothesis without proving it: "
        "rocking-curve or profile errors larger for fast crossings would give "
        "one too. The slowest bin holds the reflections nearest the rotation "
        "axis, which are measured worst for reasons of their own; and strong "
        "by I/sigma favours slow crossings, whose raw counts are higher.",
    ]
    return "\n".join(lines)


def run(
    path,
    shells=4,
    bins=4,
    strong=10.0,
    anomalous=False,
    intensity="scale",
    fully_measured=False,
):
    keys, x, s, d, t, frames = gather(
        refl.load(path), expt.load(path), anomalous, intensity, fully_measured
    )
    text = report(
        analyse_arrays(keys, x, s, d, t, frames, shells, bins, strong),
        bins,
        relative=intensity != "scale",
    )
    if intensity != "scale":
        kind = "summed" if intensity == "sum" else "profile-fitted"
        text = text.replace(
            "The error model's calibration by resolution and crossing time",
            "The error model's calibration by resolution and crossing time -- the "
            f"{kind} intensities, with integration's variances, so each shell's "
            "SdF over its fastest bin's: the trend, not the level",
            1,
        )
    if fully_measured:
        text = text.replace(
            "The error model's calibration by resolution and crossing time",
            "The error model's calibration by resolution and crossing time -- only "
            "reflections whose whole profile was measured",
            1,
        )
    return text
