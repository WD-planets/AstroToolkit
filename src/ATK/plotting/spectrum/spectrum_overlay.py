import astropy.units as u
import numpy as np
from bokeh.models import ColumnDataSource, CustomJS, Label, Span
from bokeh.plotting import figure

from ...configuration.base_config import BASE_CONFIG
from ...structures.methods.spectrum.radial_velocities import get_velocities
from ...structures.Spectrum import Spectrum
from ..colours import get_palette

# wavelengths in Angstroms
OVERLAY_LINES = [
    # Paschen series (n=18 -> 10 -> 3)
    *[{"label": "Hydrogen", "wavelength": w} for w in [8437.959, 8467.257, 8502.486, 8545.386, 8598.395, 8665.022, 8750.476, 8862.786, 9014.913]],
    # Balmer series
    {"label": "Hydrogen", "wavelength": 6562.797, "line_label": r"\[\text{H}\alpha\]"},
    {"label": "Hydrogen", "wavelength": 4861.329, "line_label": r"\[\text{H}\beta\]"},
    {"label": "Hydrogen", "wavelength": 4340.462, "line_label": r"\[\text{H}\gamma\]"},
    {"label": "Hydrogen", "wavelength": 4101.734, "line_label": r"\[\text{H}\delta\]"},
    {"label": "Hydrogen", "wavelength": 3970.071, "line_label": r"\[\text{H}\epsilon\]"},
    {"label": "Hydrogen", "wavelength": 3889.048, "line_label": r"\[\text{H}8\]"},
    {"label": "Hydrogen", "wavelength": 3835.384, "line_label": r"\[\text{H}9\]"},
    {"label": "Hydrogen", "wavelength": 3797.897, "line_label": r"\[\text{H}10\]"},
    # He I, plus He II 4685.684 and 5411.52
    *[{"label": "Helium", "wavelength": w} for w in [3888.643, 4026.206, 4387.929, 4471.501, 4685.684, 4713.174, 4921.931, 5015.678, 5411.52, 5875.671, 6678.152, 7065.249, 7281.351]],
    *[{"label": "Sodium", "wavelength": w} for w in [5889.950, 5895.924, 8183.256, 8194.821]],
    # Ca II H & K, Ca I 4226.727, Ca II infrared triplet
    *[{"label": "Calcium", "wavelength": w} for w in [3933.661, 3968.467, 4226.727, 8498.018, 8542.089, 8662.140]],
    # Mg II 4481 blend, Mg I b triplet
    *[{"label": "Magnesium", "wavelength": w} for w in [4481.222, 5167.322, 5172.684, 5183.604]],
    # unchanged from the previous list - not atomic Ca II
    # *[{"label": "Calcium II", "wavelength": w} for w in [3608, 3854, 4109, 4383, 4737, 5165, 5636, 6191]],
]


def plot_overlay(plot: figure, spectrum: Spectrum):
    flux = spectrum._get_attr_value("flux")
    x = spectrum._get_attr_value(spectrum._x_type)

    overlay_lines = OVERLAY_LINES

    if spectrum._x_type == "velocity":
        for line in overlay_lines:
            line["velocity"] = get_velocities(line["wavelength"], spectrum.wav_ref.to(u.angstrom).value).value

    elements = list(set([line["label"] for line in overlay_lines]))
    colours = get_palette(len(elements))

    label_counters = {}
    element_renderers = {element: {"spans": [], "labels": []} for element in elements}

    text_size = str(BASE_CONFIG._get("plot_settings", "font_size"))
    if not text_size.endswith("pt"):
        text_size += "pt"
    text_font = str(BASE_CONFIG._get("plot_settings", "font"))

    y_min = float(np.min(flux))
    y_max = float(np.max(flux))

    for line in overlay_lines:
        xpos = line[spectrum._x_type]

        if not (np.min(x) < xpos < np.max(x)):
            continue

        label_name = line["label"]
        colour = colours[elements.index(label_name)]

        span = Span(location=xpos, dimension="height", line_color=colour, line_width=1)
        span.visible = False
        plot.add_layout(span)
        element_renderers[label_name]["spans"].append(span)

        if "line_label" in line:
            n_labels = label_counters.get(label_name, 0)
            total_labels = sum(1 for ln in overlay_lines if ln.get("label") == label_name and "line_label" in ln)
            y_pos = y_max + (n_labels / max(1, total_labels)) * 0.3 * y_max

            # fix y range so labels aren't outside
            y_range_span = y_max - y_min
            if y_range_span == 0:
                y_range_span = abs(y_max) if y_max != 0 else 1
            max_label_offset = 0.3 * y_range_span
            plot.y_range.end = y_max + max_label_offset

            lbl = Label(x=xpos, y=y_pos, x_offset=2, text=line["line_label"], text_font_size=text_size, text_font=text_font)
            lbl.visible = False
            plot.add_layout(lbl)
            element_renderers[label_name]["labels"].append(lbl)
            label_counters[label_name] = n_labels + 1

    for idx, element in enumerate(elements):
        colour = colours[idx]

        y_min = float(np.min(flux))
        y_max = float(np.max(flux))

        if y_max == y_min:
            y_inside = y_min
        else:
            y_inside = y_min + 0.01 * (y_max - y_min)

        x_min = float(np.min(x))
        x_span = (float(np.max(x)) - x_min) * 1e-6  # extremely small

        source = ColumnDataSource(dict(x=[x_min, x_min + x_span], y=[y_inside, y_inside]))

        dummy_renderer = plot.line("x", "y", source=source, line_color=colour, line_width=1, legend_label=element)
        dummy_renderer.visible = False

        # CustomJS to toggle spans + labels
        callback = CustomJS(
            args=dict(spans=element_renderers[element]["spans"], labels=element_renderers[element]["labels"]),
            code="""
                const visible = cb_obj.visible;
                for (let i = 0; i < spans.length; i++) {
                    spans[i].visible = visible;
                }
                for (let j = 0; j < labels.length; j++) {
                    labels[j].visible = visible;
                }
            """,
        )
        dummy_renderer.js_on_change("visible", callback)

    return plot
