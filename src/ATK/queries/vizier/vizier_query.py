import warnings

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astroquery.exceptions import NoResultsWarning
from astroquery.vizier import Vizier

from ...configuration.survey_config import SURVEY_CONFIG
from ...configuration.base_config import BASE_CONFIG
from ...structures.Record import Record
from ...structures.Target import Target
from ...utilities.defaults import CONNECTION_ERRORS, RETURNS

warnings.simplefilter("ignore", category=NoResultsWarning)

# ensure all rows are returned
ROW_LIMIT = -1
Vizier.ROW_LIMIT = -1
TIMEOUT = 120


def get_vizier(**kwargs):
    mirror = BASE_CONFIG._get("global_settings", "vizier_mirror")

    if not mirror or "://" in mirror or "/" in mirror:
        raise ValueError(f"Invalid VizieR mirror hostname: {mirror!r}")

    return Vizier(
        columns=kwargs.get("columns") or ["**"],
        column_filters=kwargs.get("column_filters") or {},
        row_limit=ROW_LIMIT,
        timeout=TIMEOUT,
        vizier_server=mirror,
    )


"""
def check_catalogue_exists(catalogue: str) -> bool:
    v = Vizier(vizier_server=BASE_CONFIG._get("global_settings", "vizier_mirror"))
    result = v.find_catalogs(catalogue)

    if not result:
        raise ValueError(f"Failed to find Vizier catalogue '{catalogue}'.")

    return bool(result)
"""


def query_by_position(position: SkyCoord, radius: float, catalogue: str) -> pd.DataFrame | None | int:
    """
    Returns a DataFrame of Vizier catalogue data within a given radius of a given position, sorted by distance to the target
    """

    cache = BASE_CONFIG._get("global_settings", "vizier_caching", True)

    try:
        # check_catalogue_exists(catalogue)
        v = get_vizier()
        data = v.query_region(position, width=radius, catalog=catalogue, cache=cache)
    except CONNECTION_ERRORS:
        return RETURNS.EXCEPTION

    if not data:
        return RETURNS.NULL

    data[0].sort("_r")

    tbl = data[0]

    return tbl


def gaia_query_by_source(source: int, kind="data") -> pd.DataFrame | RETURNS:
    """
    Perform a vizier query to Gaia DR3 by source_id
    """

    if kind == "data":
        catalogue = "I/355/gaiadr3"
    elif kind == "lightcurve":
        catalogue = "I/355/epphot"
    else:
        raise ValueError(f"Unexpected Gaia query by source kind '{kind}'.")

    cache = BASE_CONFIG._get("global_settings", "vizier_caching", True)

    try:
        v = get_vizier(columns=["**"], column_filters={"Source": f"=={source}"})
        data = v.query_constraints(catalog=catalogue, Source=source, cache=cache)
    except CONNECTION_ERRORS:
        return RETURNS.EXCEPTION

    if not data:
        return RETURNS.NULL

    tbl = data[0]

    return tbl


def query(target: Target, **kwargs) -> pd.DataFrame | RETURNS:
    """
    Perform a Vizier query by source or position (source will be present in kwargs) in the latter case
    """

    aliases = SURVEY_CONFIG._get_aliases()

    survey = kwargs.get("survey")

    # try to get catalogue from alias file
    if survey and survey not in aliases:
        catalogue = survey
    elif survey:
        catalogue = aliases[survey]

    # perform source query if a source was provided
    if target.identifier and catalogue == "I/355/gaiadr3":
        tbl = gaia_query_by_source(target.identifier)
    else:
        # otherwise perform query by position
        tbl = query_by_position(target.coords, kwargs["radius"], catalogue)

    if tbl is RETURNS.NULL or tbl is RETURNS.EXCEPTION:
        return tbl

    ctnr = Record(survey=survey, catalogue=catalogue, search_pos=target.coords, table=tbl, correction=target.correction)

    return [ctnr]
