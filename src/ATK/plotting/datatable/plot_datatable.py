from bokeh.models import ColumnDataSource
from bokeh.models import DataTable as bokeh_DataTable
from bokeh.models import TableColumn
from ...configuration.base_config import BASE_CONFIG
from ...structures.DataTable import DataTable
from ...utilities.defaults import PLOT_DIMENSIONS

from bokeh.models import InlineStyleSheet

# never shrink text past this, no matter how narrow the table gets
MIN_FONT_PT = 6.0


def autosize_table(table, source, font_size_pt, max_height=None):
    # convert pt -> pixels
    font_px = int(float(font_size_pt.replace("pt", "")) * 1.333)
    # scale row + header height
    row_height = max(int(font_px * 1.6), 25)
    header_height = max(int(font_px * 1.8), 30)
    table.row_height = row_height
    # number of rows
    n_rows = len(source.data.get(next(iter(source.data)), []))
    height = header_height + n_rows * row_height
    if max_height:
        height = min(height, max_height)
    table.height = height

    return table


def _get_max_len(col, values):
    if values is None:
        return len(col)
    return max([len(str(v)) for v in values] + [len(col)])


def _get_col_width(max_len, char_px):
    return int(max_len * char_px) + 16


def _char_px_for_font(font_pt):
    """
    (Rough) Pixels-per-character for a given point size.
    """

    return (font_pt * 1.333) * 0.55


def fit_table_font(table, target_width, base_font_pt, text_font):
    fields = [col.field for col in table.columns]
    max_lens = [_get_max_len(f, table.source.data.get(f)) for f in fields]
    total_chars = sum(max_lens) or 1
    overhead = 16 * len(fields)
    natural_char_px = _char_px_for_font(base_font_pt)
    max_char_px = (target_width - overhead) / total_chars
    char_px = min(natural_char_px, max(max_char_px, 0))
    font_pt = max(char_px / (1.333 * 0.55), MIN_FONT_PT)

    for col, max_len in zip(table.columns, max_lens):
        col.width = _get_col_width(max_len, char_px)

    header_pt = round(font_pt, 1)
    row_pt = round(max(font_pt - round(0.2 * font_pt, 1), MIN_FONT_PT), 0)
    # stop letters like (g,y,p) from clipping through bottom of header
    header_px = max(int(font_pt * 1.333 * 1.8), 30)

    css = (
        f".slick-header-columns {{background-color: #e0e0e0 !important;"
        f"font-family: {text_font.lower()};font-size: {header_pt}pt; font-weight: normal;"
        f"height: {header_px}px !important;}}"
        f".slick-header-column {{height: {header_px}px !important;"
        f"box-sizing: border-box !important;"
        f"padding-top: 0px !important;"
        f"line-height: {header_px}px !important;}}"
        f".slick-row {{font-size: {row_pt}pt; font-weight: normal}}"
    )

    table.stylesheets = [InlineStyleSheet(css=css)]

    return font_pt


def plot(dt: DataTable, **kwargs):
    source = ColumnDataSource(dt.table.to_pandas())

    text_size = str(BASE_CONFIG._get("plot_settings", "font_size"))
    if not text_size.endswith("pt"):
        text_size += "pt"
    text_font = str(BASE_CONFIG._get("plot_settings", "font"))
    base_font_pt = float(text_size[:-2])

    dimensions = PLOT_DIMENSIONS["datatable"]
    target_width = int(BASE_CONFIG._get("plot_settings", "size")) * dimensions[0]

    cols = [TableColumn(field=c, title=c) for c in dt.table.colnames]

    table = bokeh_DataTable(
        source=source,
        columns=cols,
        height=400,
        autosize_mode="force_fit",
        sizing_mode="stretch_width",
        min_width=target_width,
    )

    # Sets column widths + stylesheet font-size in place, returns the font
    # size actually applied (<= base_font_pt) so it fits target_width.
    font_pt = fit_table_font(table, target_width, base_font_pt, text_font)

    height = int(BASE_CONFIG._get("plot_settings", "size")) * dimensions[1]
    table = autosize_table(table, source, f"{font_pt}pt", height)

    dt._plot_id = table.id
    return table

