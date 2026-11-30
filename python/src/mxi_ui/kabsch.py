"""mxi-kabsch: spots in Kabsch space (Graeme, 29 November).

The indexed spots' pixels in their reflections' Kabsch frames, as mxi grid
--points writes them: eps1 and eps2 on the detector, eps3 = zeta (phi - phi_c)
in rotation, each pixel's counts less background. Summed over the spots
chosen -- by resolution, crossing time 1/|zeta| and strength -- into three
orthogonal views and a profile along each axis, with the model's curves over
them: raw, in degrees, or scaled by sigma_D and sigma_M, where every spot
should look the same if the model is right; eps3 or the rotation angle itself;
about the prediction or each spot's own centroid; one spot at a time or all.

The computation (load, choose, binned, model) takes and gives arrays and is
tested without a display; Viewer is its window.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

AXES = ("e1", "e2", "e3")


@dataclass
class KabschData:
    points: dict
    spots: dict
    attrs: dict = field(default_factory=dict)

    @property
    def n_spots(self) -> int:
        return len(self.spots["row"])


def load(path: str) -> KabschData:
    """A points file from mxi grid --points."""
    import mxi_tools

    h5py = mxi_tools.h5py_with_filters()
    with h5py.File(path, "r") as f:
        if "points" not in f or "spots" not in f:
            raise ValueError(f"{path}: not a points file from mxi grid --points")
        points = {k: f["points"][k][()] for k in f["points"]}
        spots = {k: f["spots"][k][()] for k in f["spots"]}
        attrs = {}
        for k, v in f.attrs.items():
            attrs[k] = (
                v.decode()
                if isinstance(v, bytes)
                else (v if isinstance(v, str) else float(np.asarray(v).ravel()[0]))
            )
    return KabschData(points, spots, attrs)


def choose(data: KabschData, d=None, t=None, strength=None) -> np.ndarray:
    """The spots within each (low, high) range given: resolution in A, 1/|zeta|,
    and strength (foreground counts less background); a boolean per spot."""
    s = data.spots
    keep = np.ones(data.n_spots, bool)
    for values, limits in (
        (s["d"], d),
        (1.0 / np.abs(s["zeta"]), t),
        (s["strength"], strength),
    ):
        if limits is not None:
            keep &= (values >= limits[0]) & (values <= limits[1])
    return keep


@dataclass
class Options:
    scaled: bool = False  #: in sigma_D and sigma_M, else degrees
    rotation: bool = False  #: the third axis the rotation angle, not eps3
    centroid: bool = False  #: about each spot's centroid, else its prediction
    normalise: bool = True  #: each spot to unit total
    foreground: bool = True  #: only pixels marked foreground
    half: float = 5.0  #: the views' half-width, in sigmas
    n: int = 41  #: bins a side


def extents(data: KabschData, chosen: np.ndarray, options: Options):
    """Each axis's half-width: `half` sigmas, scaled or in degrees; the
    rotation angle's by the chosen spots' median 1/|zeta|."""
    sd, sm = data.attrs.get("sigma_d", 0.03), data.attrs.get("sigma_m", 0.1)
    if options.scaled:
        return (options.half,) * 3
    third = options.half * sm
    if options.rotation and np.any(chosen):
        third *= float(np.median(1.0 / np.abs(data.spots["zeta"][chosen])))
    return options.half * sd, options.half * sd, third


def coordinates(data: KabschData, chosen: np.ndarray, options: Options):
    """The chosen spots' points: e1, e2, the third axis's low and high ends,
    and each point's weight -- in the options' units, centre and scale."""
    p, s = data.points, data.spots
    spot = p["spot"].astype(np.int64)
    keep = chosen[spot]
    if options.foreground:
        keep &= (p["mask"] & 4) != 0
    spot = spot[keep]
    e1 = p["e1"][keep].astype(np.float64)
    e2 = p["e2"][keep].astype(np.float64)
    e3 = p["e3"][keep].astype(np.float64)
    w3 = p["e3_width"][keep].astype(np.float64)
    weight = p["counts"][keep].astype(np.float64)
    if options.centroid:
        e1 -= s["centroid_e1"][spot]
        e2 -= s["centroid_e2"][spot]
        e3 -= s["centroid_e3"][spot]
    lo, hi = e3 - 0.5 * w3, e3 + 0.5 * w3
    if options.rotation:
        # eps3 = zeta (phi - phi_c): the rotation angle is eps3 / zeta, its
        # ends sorted where zeta is negative.
        zeta = s["zeta"][spot]
        lo, hi = lo / zeta, hi / zeta
        lo, hi = np.minimum(lo, hi), np.maximum(lo, hi)
    if options.scaled:
        sd, sm = data.attrs.get("sigma_d", 0.03), data.attrs.get("sigma_m", 0.1)
        e1, e2, lo, hi = e1 / sd, e2 / sd, lo / sm, hi / sm
    if options.normalise:
        total = np.bincount(spot, weights=weight, minlength=data.n_spots)
        weight = weight / np.maximum(total[spot], 1e-9)
    return e1, e2, lo, hi, weight


def binned(data: KabschData, chosen: np.ndarray, options: Options):
    """The chosen spots summed into an n-cube: e1 and e2 at each point's
    centre, the third axis spread over its image's range by overlap, as
    integration's reference profiles are built. Returns the cube (e1, e2,
    third) and each axis's bin edges."""
    n = options.n
    h1, h2, h3 = extents(data, chosen, options)
    edges = [np.linspace(-h, h, n + 1) for h in (h1, h2, h3)]
    cube = np.zeros(n * n * n)
    if not np.any(chosen):
        return cube.reshape(n, n, n), edges
    e1, e2, lo, hi, weight = coordinates(data, chosen, options)
    i1 = np.floor((e1 + h1) / (2 * h1 / n)).astype(np.int64)
    i2 = np.floor((e2 + h2) / (2 * h2 / n)).astype(np.int64)
    inside = (i1 >= 0) & (i1 < n) & (i2 >= 0) & (i2 < n)
    i1, i2, lo, hi, weight = (
        i1[inside],
        i2[inside],
        lo[inside],
        hi[inside],
        weight[inside],
    )
    step3 = 2 * h3 / n
    j_lo = np.floor((lo + h3) / step3).astype(np.int64)
    j_hi = np.floor((hi + h3) / step3).astype(np.int64)
    width = np.maximum(hi - lo, 1e-12)
    span = int(min(np.max(j_hi - j_lo) + 1 if len(j_lo) else 1, n + 1))
    base = (i1 * n + i2) * n
    for k in range(span):
        j = j_lo + k
        low = -h3 + j * step3
        overlap = np.minimum(hi, low + step3) - np.maximum(lo, low)
        use = (j >= 0) & (j < n) & (overlap > 0) & (j <= j_hi)
        cube += np.bincount(
            base[use] + j[use],
            weights=weight[use] * overlap[use] / width[use],
            minlength=n * n * n,
        )
    return cube.reshape(n, n, n), edges


def _cdf(x):
    return 0.5 * (1.0 + np.vectorize(math.erf)(x / math.sqrt(2.0)))


def model(data: KabschData, chosen: np.ndarray, options: Options, edges):
    """The single Gaussian's profile along each axis, as the data are built:
    on each axis's bins, each chosen spot's Gaussian -- sigma_D on the
    detector, sigma_M in eps3, sigma_M / |zeta| in the rotation angle -- its
    third axis spread over its image's range as the points are, weighted as
    the spots are and summed; each curve a density over its bins, to be scaled
    to the data's total."""
    s = data.spots
    sd, sm = data.attrs.get("sigma_d", 0.03), data.attrs.get("sigma_m", 0.1)
    osc = data.attrs.get("osc_width", 0.1)
    out = []
    zeta = np.abs(s["zeta"][chosen])
    weight = np.ones(len(zeta)) if options.normalise else s["strength"][chosen]
    if len(zeta) == 0:
        return [np.zeros(len(e) - 1) for e in edges]
    # A sample of the spots is enough for a smooth curve.
    take = np.linspace(0, len(zeta) - 1, min(len(zeta), 400)).astype(int)
    zeta, weight = zeta[take], weight[take]
    for axis, e in enumerate(edges):
        if axis < 2:
            sigma = np.full(len(zeta), 1.0 if options.scaled else sd)
            box = np.zeros(len(zeta))
        else:
            if options.rotation:
                sigma, box = sm / zeta, np.full(len(zeta), osc)
            else:
                sigma, box = np.full(len(zeta), sm), zeta * osc
            if options.scaled:
                sigma, box = sigma / sm, box / sm
        curve = np.zeros(len(e) - 1)
        for g, b, w in zip(sigma, box, weight):
            if b > 0:
                # The Gaussian spread over a box b wide: its mean over the box
                # at each bin's ends, differenced.
                def spread(x, g=g, b=b):
                    def f(u):
                        return u * _cdf(u / g) + g * g * np.exp(-0.5 * (u / g) ** 2) / (
                            g * math.sqrt(2 * math.pi)
                        )

                    return (f(x + b / 2) - f(x - b / 2)) / b

                mass = spread(e[1:]) - spread(e[:-1])
            else:
                mass = _cdf(e[1:] / g) - _cdf(e[:-1] / g)
            curve += w * mass
        out.append(curve / max(curve.sum(), 1e-300))
    return out


def views(cube, slice_=False):
    """The three orthogonal views (e1-e2, e1-third, e2-third): sums along the
    axis left out, or the central plane's."""
    n = cube.shape[0]
    c = n // 2
    if slice_:
        return cube[:, :, c], cube[:, c, :], cube[c, :, :]
    return cube.sum(axis=2), cube.sum(axis=1), cube.sum(axis=0)


def profiles(cube):
    """Along each axis, the rest summed."""
    return cube.sum(axis=(1, 2)), cube.sum(axis=(0, 2)), cube.sum(axis=(0, 1))


# --- the window -------------------------------------------------------------


class Viewer:
    """The window: options and choices along the top, three views and their
    profiles below."""

    SIZE = 246  # each view's side, pixels
    PLOT = (246, 150)

    def __init__(self, parent, path: str):
        import tkinter as tk
        from tkinter import ttk

        self.tk, self.ttk = tk, ttk
        self.data = load(path)
        self.top = tk.Toplevel(parent) if parent is not None else tk.Tk()
        self.top.title(f"mxi-kabsch -- {path}")
        s = self.data.spots
        self._values = {
            "d": np.sort(s["d"]),
            "t": np.sort(1.0 / np.abs(s["zeta"])),
            "strength": np.sort(s["strength"]),
        }
        self.scaled = tk.BooleanVar(value=False)
        self.rotation = tk.BooleanVar(value=False)
        self.centroid = tk.BooleanVar(value=False)
        self.normalise = tk.BooleanVar(value=True)
        self.foreground = tk.BooleanVar(value=True)
        self.log = tk.BooleanVar(value=False)
        self.slice = tk.BooleanVar(value=False)
        self.one = tk.BooleanVar(value=False)
        self.spot = tk.IntVar(value=0)
        self.ranges = {}
        self.photos = []
        self._build()
        self.redraw()

    # --- layout ---------------------------------------------------------------

    def _build(self):
        tk, ttk = self.tk, self.ttk
        bar = ttk.Frame(self.top, padding=4)
        bar.pack(side=tk.TOP, fill=tk.X)
        for text, var in (
            ("Scaled (sigma)", self.scaled),
            ("Rotation angle", self.rotation),
            ("About centroids", self.centroid),
            ("Each spot to 1", self.normalise),
            ("Foreground only", self.foreground),
            ("Log", self.log),
            ("Central slice", self.slice),
        ):
            ttk.Checkbutton(bar, text=text, variable=var, command=self.redraw).pack(
                side=tk.LEFT, padx=(0, 10)
            )
        choose_bar = ttk.Frame(self.top, padding=4)
        choose_bar.pack(side=tk.TOP, fill=tk.X)
        for key, label in (
            ("d", "d (A)"),
            ("t", "1/|zeta|"),
            ("strength", "strength"),
        ):
            frame = ttk.Frame(choose_bar)
            frame.pack(side=tk.LEFT, padx=(0, 14))
            ttk.Label(frame, text=label).grid(row=0, column=0, columnspan=2)
            lo = tk.DoubleVar(value=0.0)
            hi = tk.DoubleVar(value=100.0)
            for col, var in ((0, lo), (1, hi)):
                ttk.Scale(
                    frame,
                    from_=0,
                    to=100,
                    variable=var,
                    length=110,
                    command=lambda _v: self.redraw(),
                ).grid(row=1, column=col)
            shown = ttk.Label(frame, text="")
            shown.grid(row=2, column=0, columnspan=2)
            self.ranges[key] = (lo, hi, shown)
        one = ttk.Frame(choose_bar)
        one.pack(side=tk.LEFT)
        ttk.Checkbutton(
            one, text="One spot", variable=self.one, command=self.redraw
        ).grid(row=0, column=0)
        self.spot_scale = ttk.Scale(
            one, from_=0, to=1, length=140, command=lambda _v: self._spot_moved()
        )
        self.spot_scale.grid(row=1, column=0)
        self.count = ttk.Label(one, text="")
        self.count.grid(row=2, column=0)
        body = ttk.Frame(self.top, padding=4)
        body.pack(side=tk.TOP)
        self.canvases, self.plots = [], []
        for col in range(3):
            c = tk.Canvas(
                body,
                width=self.SIZE,
                height=self.SIZE,
                bg="white",
                highlightthickness=0,
            )
            c.grid(row=0, column=col, padx=4, pady=4)
            self.canvases.append(c)
            p = tk.Canvas(
                body,
                width=self.PLOT[0],
                height=self.PLOT[1],
                bg="white",
                highlightthickness=0,
            )
            p.grid(row=1, column=col, padx=4, pady=4)
            self.plots.append(p)

    # --- state ----------------------------------------------------------------

    def _limits(self, key):
        lo, hi, shown = self.ranges[key]
        values = self._values[key]
        a, b = sorted((lo.get(), hi.get()))
        low = values[min(len(values) - 1, int(a / 100 * (len(values) - 1)))]
        high = values[min(len(values) - 1, int(math.ceil(b / 100 * (len(values) - 1))))]
        shown.configure(text=f"{low:.3g} to {high:.3g}")
        return low, high

    def chosen(self):
        keep = choose(
            self.data,
            d=self._limits("d"),
            t=self._limits("t"),
            strength=self._limits("strength"),
        )
        if self.one.get():
            which = np.nonzero(keep)[0]
            if len(which):
                self.spot_scale.configure(to=max(1, len(which) - 1))
                k = min(
                    len(which) - 1, max(0, int(round(float(self.spot_scale.get()))))
                )
                keep = np.zeros_like(keep)
                keep[which[k]] = True
        return keep

    def _spot_moved(self):
        if self.one.get():
            self.redraw()

    def options(self) -> Options:
        return Options(
            scaled=self.scaled.get(),
            rotation=self.rotation.get(),
            centroid=self.centroid.get(),
            normalise=self.normalise.get(),
            foreground=self.foreground.get(),
        )

    # --- drawing --------------------------------------------------------------

    def redraw(self):
        from mxi_ui import render

        chosen = self.chosen()
        options = self.options()
        cube, edges = binned(self.data, chosen, options)
        n_chosen = int(np.count_nonzero(chosen))
        if self.one.get() and n_chosen == 1:
            k = int(np.nonzero(chosen)[0][0])
            s = self.data.spots
            self.count.configure(
                text=f"spot {k}: d {s['d'][k]:.2f} A, 1/|zeta| "
                f"{1 / abs(s['zeta'][k]):.2f}, {s['strength'][k]:.0f} counts"
            )
        else:
            self.count.configure(text=f"{n_chosen} of {self.data.n_spots} spots")
        third = "phi" if options.rotation else "e3"
        names = (("e1", "e2"), ("e1", third), ("e2", third))
        self.photos = []
        for canvas, plane, (a, b) in zip(
            self.canvases, views(cube, self.slice.get()), names
        ):
            values = (
                np.log10(np.maximum(plane, 0) + 1e-6 * max(plane.max(), 1e-12))
                if self.log.get()
                else np.maximum(plane, 0)
            )
            if self.log.get():
                values = values - values.min()
            top = max(float(values.max()), 1e-12)
            rgb = render.colour(values.T[::-1], top, "heat")
            scale = max(1, self.SIZE // rgb.shape[0])
            rgb = np.repeat(np.repeat(rgb, scale, axis=0), scale, axis=1)
            photo = self.tk.PhotoImage(data=render.ppm(rgb), format="PPM")
            self.photos.append(photo)
            canvas.delete("all")
            canvas.create_image(0, 0, image=photo, anchor=self.tk.NW)
            canvas.create_text(
                6, self.SIZE - 6, text=f"{a} \u2192", anchor="sw", fill="white"
            )
            canvas.create_text(6, 6, text=f"\u2191 {b}", anchor="nw", fill="white")
        curves = model(self.data, chosen, options, edges)
        unit = "sigma" if options.scaled else "deg"
        for plot, data_curve, model_curve, e, name in zip(
            self.plots, profiles(cube), curves, edges, ("e1", "e2", third)
        ):
            self._plot(
                plot, e, data_curve, model_curve * data_curve.sum(), f"{name} ({unit})"
            )

    def _plot(self, canvas, edges, observed, expected, title):
        w, h = self.PLOT
        canvas.delete("all")
        centres = 0.5 * (edges[1:] + edges[:-1])
        log = self.log.get()
        ys = [np.asarray(observed, float), np.asarray(expected, float)]
        if log:
            floor = max(float(np.max(ys[0])) * 1e-4, 1e-12)
            ys = [np.log10(np.maximum(y, floor)) for y in ys]
            lo = min(float(np.min(y)) for y in ys)
        else:
            lo = 0.0
        hi = max(max(float(np.max(y)) for y in ys), lo + 1e-12)
        x0, x1 = edges[0], edges[-1]

        def xy(x, y):
            return 8 + (x - x0) / (x1 - x0) * (w - 16), h - 18 - (y - lo) / (
                hi - lo
            ) * (h - 30)

        for y, colour, dash in ((ys[1], "#d62728", (4, 3)), (ys[0], "#1f4e9e", None)):
            points = [c for x, v in zip(centres, y) for c in xy(x, v)]
            if len(points) >= 4:
                canvas.create_line(*points, fill=colour, width=2, dash=dash)
        canvas.create_line(*xy(0, lo), *xy(0, hi), fill="#bbbbbb")
        canvas.create_text(w / 2, h - 4, text=title, anchor="s")
        # The axis's extent at its ends: the views share it, e1 and e2 across,
        # the third axis up the second and third.
        canvas.create_text(4, h - 4, text=f"{x0:.3g}", anchor="sw", fill="#666666")
        canvas.create_text(w - 4, h - 4, text=f"{x1:+.3g}", anchor="se", fill="#666666")
        canvas.create_text(w - 6, 4, text="data", anchor="ne", fill="#1f4e9e")
        canvas.create_text(w - 6, 16, text="one Gaussian", anchor="ne", fill="#d62728")
