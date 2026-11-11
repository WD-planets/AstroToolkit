from __future__ import annotations

import copy
import warnings
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from astropy.stats import sigma_clip
from astropy.units import Quantity
from bokeh.models import ColumnDataSource, HoverTool
from bokeh.plotting import figure
from scipy.ndimage import gaussian_filter1d, generic_filter, median_filter
from scipy.optimize import OptimizeWarning, curve_fit
from scipy.signal import find_peaks

from ....plotting.formatting import format_plot

if TYPE_CHECKING:
    from ....structures.Spectrum import Spectrum

warnings.simplefilter("ignore", category=OptimizeWarning)

C_KMS = 299792.458
GAUSS_PARAMS = ("h", "a", "mu", "sigma")

MIN_SEP = 10  # minimum separation below which peaks are discarded
MIN_WIDTH = 10  # minimum width of a peak in pixels

PROM_WEIGHT = 2.0  # weighting on prominence in scoring peaks
SEP_WEIGHT = 1.0  # weighting on separation in scoring peaks

INIT_LOCAL_WIN_WIDTH = 200  # width of initial local window in wavelength
FINAL_LOCAL_WIN_WIDTH = 5  # width of final local window in sigma

CORE_SIGMA_WIDTH = 3  # width of 'core' of peak in sigma, used to determine edge pixels
MIN_EDGE_POINTS = 4  # minimum number of points to use in continuum estimation

FINAL_PLOTTING_WIDTH = 4  # width of final plotted Gaussian in sigma

MIN_FIT_POINTS = 5  # minimum number of pixels in a window before a Gaussian fit is attempted
FALSE_FEATURE_SIGMA = 2.5  # peak must exceed this many sigma above the local running median to survive

# the ways curve_fit can fail: no convergence / empty or non-finite data / fewer points than parameters
FIT_ERRORS = (RuntimeError, ValueError, TypeError)


def empty_filtering() -> dict:
    """
    Placeholder filtering info for a failed fit, with the same keys as a completed fit
    """

    return {
        "peak_width": [np.nan],
        "peak_amp": np.nan,
        "peak_snr": np.nan,
        "peak_pix": np.nan,
        "local_noise": np.nan,
        "local_std": np.nan,
        "continuum_h": np.nan,
    }


def gaussian(x: np.ndarray, h: float, a: float, mu: float, sigma: float, sign: int = -1):
    return h + sign * a * np.exp(-0.5 * ((x - mu) / sigma) ** 2)


def make_gaussian(fixed):
    """
    Models a Gaussian with or without fixed parameters (h/a/mu/sigma)
    """

    def model(x, *free):
        params = {}
        i = 0
        for name in GAUSS_PARAMS:
            if name in fixed:
                params[name] = fixed[name]
            else:
                params[name] = free[i]
                i += 1
        return gaussian(x, **params)

    return model


def estimate_continuum(plot: figure, x: np.ndarray, y: np.ndarray, mu: float, sigma: float):
    """
    Estimates the local continuum by masking out a feature
    """

    wing_mask = np.abs(x - mu) > CORE_SIGMA_WIDTH * sigma

    x_w = x[wing_mask]
    y_w = y[wing_mask]

    if wing_mask.sum() < MIN_EDGE_POINTS:
        return np.median(y), x_w, y_w

    clipped = sigma_clip(y_w, sigma=3.0)

    if clipped.count() < MIN_EDGE_POINTS:
        return np.median(y_w), x_w[~clipped.mask], y_w[~clipped.mask]

    return np.median(clipped.data[~clipped.mask]), x_w[~clipped.mask], y_w[~clipped.mask]


def fit_gaussian(plot: figure, spectrum: Spectrum, p0: dict, snr_limit: float):
    """
    Fits Gaussians to spectral features in two stages
    """

    # get width of one sample (pixel)
    d_pix = np.mean(np.diff(spectrum.wavelength))

    # define initial local window
    init_pad = INIT_LOCAL_WIN_WIDTH * d_pix
    local_mask = (spectrum.wavelength >= p0["mu"] - init_pad) & (spectrum.wavelength <= p0["mu"] + init_pad)
    local_x, local_y = spectrum.wavelength[local_mask], spectrum.flux[local_mask]

    if len(local_x) < MIN_FIT_POINTS:
        return None, f"initial window too small ({len(local_x)} px)", empty_filtering()

    # set up priors
    p0["sigma"] = 3 * d_pix
    p0["h"] = np.median(local_y)

    amp = np.abs(p0["h"] - local_y.min()) if p0["sign"] == -1 else np.abs(local_y.max() - p0["h"])
    p0["a"] = -p0["sign"] * amp  # model is h - a*exp(...), so emission needs a < 0

    # set up basic Gaussian model
    model = make_gaussian({})
    free_p0 = [p0[k] for k in GAUSS_PARAMS]

    # get initial fit parameters
    try:
        popt, pcov = curve_fit(model, local_x, local_y, p0=free_p0, maxfev=20000)
    except FIT_ERRORS as err:
        return None, f"initial fit failed ({type(err).__name__})", empty_filtering()

    h, a, mu, sigma = popt

    # an unbounded fit can wander off. Reject it if it left the spectrum, which would also give an empty second window
    if not np.all(np.isfinite(popt)) or not (spectrum.wavelength.min() <= mu <= spectrum.wavelength.max()):
        return None, "initial fit diverged", empty_filtering()

    # get peak width
    sigma = abs(sigma)
    if not np.isfinite(sigma) or sigma < d_pix:
        sigma = FINAL_LOCAL_WIN_WIDTH * d_pix

    # set up secondary window as multiple of peak width
    final_pad = FINAL_LOCAL_WIN_WIDTH * sigma
    local_mask = (spectrum.wavelength >= mu - final_pad) & (spectrum.wavelength <= mu + final_pad)
    local_x, local_y = spectrum.wavelength[local_mask], spectrum.flux[local_mask]

    if len(local_x) < MIN_FIT_POINTS:
        return None, f"final window too small ({len(local_x)} px)", empty_filtering()

    # create model from fit parameters and subtract from local flux
    model_free = make_gaussian({})
    y_model = model_free(local_x, h, a, mu, sigma)
    y_resid = local_y - (y_model - h)

    # estimate continuum and get a new model with fixed height
    continuum_h, wing_x, wing_y = estimate_continuum(plot, local_x, y_resid, mu, sigma)
    model = make_gaussian(fixed={"h": continuum_h})

    # set up other priors
    a0 = a
    mu0 = mu
    sigma0 = max(sigma, d_pix)

    # get final fit
    try:
        popt, pcov = curve_fit(model, local_x, local_y, p0=[a0, mu0, sigma0], maxfev=100000)
    except FIT_ERRORS as err:
        return None, f"final fit failed ({type(err).__name__})", empty_filtering()

    if not np.all(np.isfinite(popt)):
        return None, "final fit diverged", empty_filtering()

    # set up params dict
    a_fit, mu_fit, sigma_fit = popt
    sigma_fit = abs(sigma_fit)
    params = {"h": continuum_h, "a": a_fit, "mu": mu_fit, "sigma": sigma_fit}

    # clip final x for plotting around the refined fit, not the first-stage one
    x_mask = (spectrum.wavelength >= mu_fit - FINAL_PLOTTING_WIDTH * sigma_fit) & (spectrum.wavelength <= mu_fit + FINAL_PLOTTING_WIDTH * sigma_fit)
    final_x = spectrum.wavelength[x_mask]

    if len(final_x) < MIN_FIT_POINTS:
        return None, f"final model window too small ({len(final_x)} px)", empty_filtering()

    final_y = model(final_x, *popt)

    # smooth local y and subtract, use MAD to estimate local noise
    local_y_smooth = gaussian_filter1d(local_y, sigma=5)
    resid = local_y - local_y_smooth
    noise = 1.4826 * np.median(np.abs(resid - np.median(resid)))

    # get filtering parameters
    peak_amp = final_y.max() - final_y.min()
    peak_width = final_x.max() - final_x.min()
    peak_pix = len(final_x)
    peak_snr = peak_amp / noise

    # used for HoverTool when DEBUG is True
    filtering = {
        "peak_width": [peak_width],
        "peak_amp": peak_amp,
        "peak_snr": peak_snr,
        "peak_pix": peak_pix,
        "local_noise": noise,
        "local_std": np.std(final_y),
        "continuum_h": continuum_h,
    }

    # discard peaks that cover far too much of the spectrum
    if peak_width > 100:
        return None, f"width too wide ({peak_width:.2f})", filtering

    if DEBUG:
        plot.line(local_x, [continuum_h] * len(local_x), line_color="red", legend_label="Continuum Level")
        plot.scatter(wing_x, wing_y, size=4, alpha=0.6, color="orange", legend_label="Continuum Points")

    # discard really thin peaks
    if peak_width < 10:
        return None, f"width too narrow ({peak_pix} px)", filtering

    # discard peaks with poor snr
    if peak_snr < snr_limit:
        return None, f"snr too low ({peak_snr:.2f})", filtering

    final_model = {
        "mu": params["mu"],
        "sigma": params["sigma"],
        "a": params["a"],
        "h": params["h"],
        "sign": p0["sign"],
        "model_x": final_x,
        "model_y": final_y,
        "snr": peak_snr,
    }

    return final_model, "accepted", filtering


def detect_features(plot: figure, spectrum: Spectrum, min_prominence: float, smoothing: int):
    """
    Identifies emission and absorption features in a spectrum.
    """

    # Ensure NumPy arrays
    flux = np.asarray(spectrum.flux, dtype=float)
    wavelength = np.asarray(spectrum.wavelength, dtype=float)

    if flux.ndim != 1 or wavelength.shape != flux.shape:
        raise ValueError("Flux and wavelength must be matching 1-D arrays")

    if not np.isfinite(flux).all():
        raise ValueError("Flux contains NaN or infinite values")

    # Smooth flux
    flux_smooth = gaussian_filter1d(flux, sigma=smoothing) if smoothing > 0 else flux

    # Emission peaks
    em_peaks, em_props = find_peaks(flux_smooth, prominence=min_prominence, width=MIN_WIDTH)

    # Absorption peaks
    abs_peaks, abs_props = find_peaks(-flux_smooth, prominence=min_prominence, width=MIN_WIDTH)

    # Combine results
    peaks = np.concatenate([em_peaks, abs_peaks])

    columns = ["idx", "sign", "prominence", "width", "score", "vel", "flux"]

    # Handle no detected peaks
    if len(peaks) == 0:
        return pd.DataFrame(columns=columns)

    data = pd.DataFrame(
        {
            "idx": peaks,
            "sign": np.concatenate([np.ones(len(em_peaks), dtype=int), -np.ones(len(abs_peaks), dtype=int)]),
            "prominence": np.concatenate([em_props["prominences"], abs_props["prominences"]]),
            "width": np.concatenate([em_props["widths"], abs_props["widths"]]),
        }
    )

    # Score peaks
    data["score"] = PROM_WEIGHT * data["prominence"] + SEP_WEIGHT * data["width"]

    data = data.sort_values("idx")

    # Keep highest-scoring peaks within MIN_SEP
    keep = []

    for row in data.to_dict("records"):
        if keep and row["idx"] - keep[-1]["idx"] < MIN_SEP:
            if row["score"] > keep[-1]["score"]:
                keep[-1] = row
        else:
            keep.append(row)

    data = pd.DataFrame(keep)

    # Index using NumPy arrays
    idx = data["idx"].to_numpy(dtype=int)

    data["vel"] = wavelength[idx]
    data["flux"] = flux[idx]

    return data[columns].reset_index(drop=True)


def subtract_peak(wavelength: np.ndarray, flux: np.ndarray, model_x: np.ndarray, model_y: np.ndarray, h: float):
    """
    Subtracts a peak from a spectrum given its height
    """

    mask = (wavelength >= model_x.min()) & (wavelength <= model_x.max())
    flux_new = flux.copy()
    flux_new[mask] -= model_y - h

    return flux_new


def mad_sigma(x):
    return 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))


def remove_false_features(plot, spectrum, fits):
    """
    Removes false features created by the intersection of two close real features
    """

    # subtract features from spectrum
    resid_flux = spectrum.flux.copy()
    for fit in fits:
        resid_flux = subtract_peak(spectrum.wavelength, resid_flux, fit["model_x"], fit["model_y"], fit["h"])

    # sigma clip
    resid_flux = sigma_clip(resid_flux, sigma=3)
    resid_flux = resid_flux.filled(np.nan)
    resid_flux = np.asarray(resid_flux, dtype=float)

    # running median window
    window = 200
    continuum = pd.Series(resid_flux).rolling(window, center=True, min_periods=1).median().to_numpy()

    # running Median Absolute Deviation window to get width of continuum
    sigma = generic_filter(resid_flux, mad_sigma, size=window)

    keep = []
    for fit in fits:
        idx = np.abs(spectrum.wavelength - fit["mu"]).argmin()

        # get value at peak of feature
        peak_val = fit["model_y"].max() if fit["sign"] == 1 else fit["model_y"].min()
        cont, sig = continuum[idx], sigma[idx]

        if DEBUG:
            print(f"mu={fit['mu']:.3f}  peak={peak_val:.3f}  continuum={cont:.3f}  sigma={sig:.3f}  |peak-cont|/sigma={abs(peak_val - cont) / sig:.2f}")

        # if the continuum or noise can't be estimated, keep the fit rather than silently dropping it
        if not (np.isfinite(cont) and np.isfinite(sig)) or np.abs(peak_val - cont) > FALSE_FEATURE_SIGMA * sig:
            keep.append(fit)

    if DEBUG:
        plot.line(spectrum.wavelength, resid_flux, line_color="blue", legend_label="Residual Flux")
        plot.line(spectrum.wavelength, continuum, line_color="red", legend_label="Running Median Flux")

    return keep


def do_fitting(plot: figure, spectrum: Spectrum, prom: float = 2, smooth: int = 3, snr: float = 3, **kwargs) -> figure | None:
    """
    Identifies and fits any number of spectral absorption and emission features
    """

    # set debugging mode
    global DEBUG
    DEBUG = kwargs.get("debug", False)

    # convert quantity arrays to basic arrays
    spectrum_copy = copy.deepcopy(spectrum)
    wavelength_unit = spectrum_copy.wavelength.unit
    spectrum_copy.wavelength = spectrum.wavelength.copy().value
    spectrum_copy.flux = spectrum.flux.copy().value

    if plot is None:
        plot = figure(width=1000, height=500, x_axis_label=f"Wavelength / {wavelength_unit.to_string('unicode')}", y_axis_label="Flux")

    # get features
    peak_data = detect_features(plot, spectrum_copy, prom, smooth)

    flux_smooth = gaussian_filter1d(spectrum_copy.flux, sigma=smooth)

    # loop through returned peaks
    fits, responses, filtering = [], [], []
    for index, row in peak_data.iterrows():
        # assemble priors
        p0 = {}
        p0["mu"] = row["vel"]
        p0["sign"] = row["sign"]

        # fit gaussians to features
        fit, response, filter = fit_gaussian(plot, spectrum_copy, p0, snr_limit=snr)

        if fit:
            fit["row"] = index  # remember which candidate this fit came from
            fits.append(fit)

        responses.append(response)
        filtering.append(filter)

    # remove fake features that result from two close real features
    candidates = fits
    fits = remove_false_features(plot, spectrum_copy, candidates)

    # use id() because fit not in fits raises ambiguity error with arrays
    kept = {id(fit) for fit in fits}
    for fit in candidates:
        if id(fit) not in kept:
            responses[fit["row"]] = "removed as false feature"

    """
    final_mus = np.asarray([fit["mu"] for fit in fits])
    final_signs = np.asarray([fit["sign"] for fit in fits])
    fits = []
    for mu, sign in zip(final_mus, final_signs):
        p0 = {}
        p0["mu"] = mu
        p0["sign"] = sign

        fit, response, filter = fit_gaussian(plot, spectrum_copy, p0, snr_limit=snr)
        print(fit)
        fits.append(fit)
    """

    # plot peaks
    features, peaks, renderers = [], [], []
    for fit in fits:
        source = ColumnDataSource({"x": fit["model_x"], "y": fit["model_y"], "wav": [fit["mu"]] * len(fit["model_x"])})
        line = plot.line(x="x", y="y", source=source, line_color="limegreen", line_width=2, legend_label="Detected Peaks")

        features.append(fit["mu"])
        peak_val = fit["model_y"].max() if fit["sign"] == 1 else fit["model_y"].min()
        peaks.append(peak_val)
        renderers.append(line)

    if renderers:
        plot.add_tools(HoverTool(renderers=renderers, tooltips=[("Peak λ", "@wav{0.000} Å")]))

    # plot smoothed flux
    plot.line(spectrum_copy.wavelength, flux_smooth, line_alpha=0.3, line_width=3, line_color="red", legend_label="Smoothed Flux")

    # not user-facing: RV code only needs the numbers, and (None, None) means "nothing accepted"
    if kwargs.get("get_features"):
        if not features:
            return None, None
        return np.asarray(features), peaks

    # no candidates at all: return the plot with just the smoothed flux
    if peak_data.empty:
        return format_plot("spectrum", plot)

    # peak filtering overlay
    filtering_df = pd.concat(pd.DataFrame(dct) for dct in filtering).reset_index(drop=True)

    if DEBUG:
        df = pd.DataFrame(
            {
                "x": spectrum_copy.wavelength[peak_data["idx"].to_numpy(dtype=int)],
                "y": flux_smooth[peak_data["idx"].to_numpy(dtype=int)],
                "response": responses,
            }
        )
        df = pd.concat([df, filtering_df], axis=1)
        source = ColumnDataSource(df)
        scatter = plot.scatter("x", "y", source=source, marker="x", size=10, color="red", legend_label="Detected Peaks")
        hvr = HoverTool(tooltips=[(name, f"@{name}") for name in df.columns.values.tolist()])
        hvr.renderers = [scatter]
        plot.add_tools(hvr)

    plot = format_plot("spectrum", plot)

    return plot
