import time

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.time import Time
from astroquery.gaia import Gaia
from astroquery import log as astroquery_log
import re
import warnings

from ...structures.Target import Target
from ...utilities.defaults import RETURNS
from ...utilities.misc import suppress_stdout
from ...utilities.defaults import CONNECTION_ERRORS, RETURNS
from .lightcurve_core import get_lightcurves

DEBUG = False

# DR4 tables used to find sources and to map Gaia DR3 source IDs to DR4
SOURCE_TABLE = "gaiadr4.all_source_astrometry"
NEIGHBOURHOOD_TABLE = "gaiadr4.dr3_neighbourhood"
DATA_RELEASE = "Gaia DR4"

# maximum number of sources per DataLink request for anonymous and authenticated users
CHUNK_SIZE_ANONYMOUS = 50
CHUNK_SIZE_AUTHENTICATED = 5000

# retry behaviour when the archive is busy (delay in seconds, doubled after each attempt)
RETRY_CODES = ("429", "500", "502", "503", "504")
MAX_ATTEMPTS = 4
RETRY_DELAY = 5

# Gaia epoch times are BJD (TCB) - 2455197.5
TIME_OFFSET = 2455197.5

# minimum signal-to-noise ratio of an epoch when filtering
MIN_SNR = 3

# (time, mag, flux, flux error) columns of each band in the epoch photometry tables
BAND_COLUMNS = {
    "g": ("g_obs_time", "g_mag", "g_flux", "g_flux_error"),
    "bp": ("bp_obs_time", "bp_mag", "bp_flux", "bp_flux_error"),
    "rp": ("rp_obs_time", "rp_mag", "rp_flux", "rp_flux_error"),
}

# source ID at the end of each DataLink file name (e.g. "EPOCH_PHOTOMETRY_Gaia_DR4_<source_id>.xml")
SOURCE_ID_PATTERN = re.compile(r"(\d+)(?:\.\w+)*$")

ARCHIVE_CHECK_QUERY = f"SELECT TOP 1 source_id FROM {SOURCE_TABLE}"

# Gaia archive username of the current login session (None when anonymous)
_logged_in_user = None


class InvalidCredentialsError(Exception):
    pass


def report_exception(e: Exception) -> RETURNS:
    # report archive problems in the same way as send_request, then return the standard exception marker
    warnings.warn("Note: experiencing issues with gaia_dr4. Details:")
    print(e)

    return RETURNS.EXCEPTION


def login(username: str, password: str) -> None:
    global _logged_in_user

    # the astroquery Gaia session persists, so only log in again for a different user
    if username == _logged_in_user:
        return

    # astroquery logs failed logins as errors instead of raising, so capture its log messages
    with astroquery_log.log_to_list() as messages:
        with_retries(Gaia.login, user=username, password=password)

    errors = [record.getMessage() for record in messages if record.levelname == "ERROR"]

    if errors:
        # the data server is only contacted after the TAP server accepts the credentials, so this is an archive problem
        if any("data server" in error for error in errors):
            raise ConnectionError(f"Gaia archive login failed: {'; '.join(errors)}")

        # a rejected TAP login is either bad credentials or a busy archive, so check the archive is responding
        # (if this query fails too, its exception propagates as an archive error)
        with_retries(Gaia.launch_job, ARCHIVE_CHECK_QUERY)

        raise InvalidCredentialsError("Gaia archive login failed. Please check your credentials and try again.")

    _logged_in_user = username


def with_retries(function, *args, **kwargs):
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            if DEBUG:
                return function(*args, **kwargs)
            else:
                with suppress_stdout():
                    return function(*args, **kwargs)

        except Exception as e:
            # retry when the archive reports it is busy or the connection fails, and give up after the final attempt
            connection_error = isinstance(e, CONNECTION_ERRORS) or isinstance(e, (ConnectionError, TimeoutError))
            busy = connection_error or any(code in str(e) for code in RETRY_CODES)
            if not busy or attempt == MAX_ATTEMPTS:
                raise

            time.sleep(RETRY_DELAY * 2 ** (attempt - 1))


def to_float(column: pd.Series) -> np.ndarray:
    return pd.to_numeric(column, errors="coerce").to_numpy(dtype=float, na_value=np.nan)


def match_dr3_source(dr3_source_id: int) -> pd.DataFrame:
    # DR3 and DR4 source IDs are not necessarily interchangeable, so take the closest DR4 counterpart
    adql = f"SELECT TOP 1 n.source_id, a.ra, a.dec FROM {NEIGHBOURHOOD_TABLE} AS n JOIN {SOURCE_TABLE} AS a ON a.source_id = n.source_id WHERE n.dr3_source_id = {dr3_source_id} ORDER BY n.angular_distance ASC"
    job = with_retries(Gaia.launch_job, adql)

    return job.get_results().to_pandas()


def cone_search(target: Target, radius: float) -> pd.DataFrame:
    # synchronous query, so no asynchronous job is queued on the archive
    adql = f"SELECT source_id, ra, dec FROM {SOURCE_TABLE} WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({target.coords.ra.deg}, {target.coords.dec.deg}, {radius}))"
    job = with_retries(Gaia.launch_job, adql)

    return job.get_results().to_pandas()


def reshape_epoch_photometry(lc: pd.DataFrame, source_id: int, apply_filter: bool) -> pd.DataFrame:
    bands = []

    # each row is one transit with every band in its own columns, so split into one row per band epoch
    for band, (time_col, mag_col, flux_col, flux_err_col) in BAND_COLUMNS.items():
        if time_col not in lc:
            continue

        flux = to_float(lc[flux_col])
        flux_err = to_float(lc[flux_err_col])

        # calculate magnitude errors from fluxes and errors
        valid = (flux > 0) & (flux_err > 0)
        mag_err = np.full(len(flux), np.nan)
        mag_err[valid] = (2.5 / np.log(10)) * (flux_err[valid] / flux[valid])

        band_data = pd.DataFrame(
            {
                "band": band,
                "time": to_float(lc[time_col]),
                "mag": to_float(lc[mag_col]),
                "mag_err": mag_err,
                "id": source_id,
            }
        )

        # optionally remove epochs that were rejected or have a low signal-to-noise ratio
        if apply_filter:
            with np.errstate(divide="ignore", invalid="ignore"):
                snr = flux / flux_err
            keep = valid & (snr > MIN_SNR)
            band_data = band_data[keep]

        bands.append(band_data)

    if not bands:
        return pd.DataFrame()

    return pd.concat(bands, ignore_index=True)


def load_epoch_photometry(source_ids: list, chunk_size: int, apply_filter: bool) -> pd.DataFrame:
    lcs = []

    # DataLink limits how many sources can be requested at once, so request in chunks
    for i in range(0, len(source_ids), chunk_size):
        chunk = source_ids[i : i + chunk_size]

        datalink = with_retries(
            Gaia.load_data,
            ids=chunk,
            data_release=DATA_RELEASE,
            retrieval_type="EPOCH_PHOTOMETRY",
            data_structure="DATAMODEL_STANDARD",
            format="votable",
        )

        # astroquery >= 0.4.12 may also return the path of the downloaded archive
        if isinstance(datalink, tuple):
            datalink = datalink[0]

        # one file per source, named "EPOCH_PHOTOMETRY_Gaia_DR4_<source_id>.xml", so the ID comes from the name
        for file_name, products in datalink.items():
            # an unexpected naming scheme is raised rather than skipped, so it isn't reported as "no data"
            match = SOURCE_ID_PATTERN.search(file_name)
            if match is None:
                raise ValueError(f"Could not read a source ID from DataLink file name '{file_name}'.")
            source_id = int(match.group(1))

            for product in products:
                table = product.to_table(use_names_over_ids=True) if hasattr(product, "to_table") else product

                lc = reshape_epoch_photometry(table.to_pandas(), source_id, apply_filter)
                if not lc.empty:
                    lcs.append(lc)

    if not lcs:
        return pd.DataFrame()

    return pd.concat(lcs, ignore_index=True)


def query(target: Target, **kwargs: dict):
    """
    Performs a Gaia DR4 light curve query using astroquery.gaia
    """

    apply_filter = bool(kwargs.get("filter"))

    username = kwargs.get("username")
    password = kwargs.get("password")

    # credentials are optional, but both are needed if either is provided
    if bool(username) != bool(password):
        raise ValueError("Both 'username=...' and 'password=...' are required to log in to the Gaia archive (https://www.cosmos.esa.int/web/gaia-users/register).")

    # logged-in users get larger DataLink limits and their own job queue
    if username:
        try:
            login(username, password)
        except InvalidCredentialsError:
            raise
        except Exception as e:
            return report_exception(e)

    chunk_size = CHUNK_SIZE_AUTHENTICATED if _logged_in_user else CHUNK_SIZE_ANONYMOUS

    try:
        # targets created from a Gaia DR3 source ID are matched to their DR4 counterpart
        sources = pd.DataFrame()
        if target.identifier and target.survey == "gaia":
            sources = match_dr3_source(target.identifier)

        # otherwise (or if there is no DR4 counterpart) search around the target position
        if sources.empty:
            sources = cone_search(target, kwargs["radius"].to(u.deg).value)
    except Exception as e:
        return report_exception(e)

    if sources.empty:
        return RETURNS.NULL

    # download the epoch photometry for every source found
    source_ids = [int(source_id) for source_id in sources["source_id"]]
    try:
        lc_data = load_epoch_photometry(source_ids, chunk_size, apply_filter)
    except Exception as e:
        return report_exception(e)

    if lc_data.empty:
        return RETURNS.NULL

    # epoch photometry has no per-epoch positions, so attach the catalogue position of each source
    lc_data = lc_data.merge(sources.rename(columns={"source_id": "id"}), on="id", how="inner")

    # remove epochs with no time or magnitude, then convert time to MJD
    lc_data = lc_data.dropna(subset=["time", "mag"])
    if lc_data.empty:
        return RETURNS.NULL

    lc_data["mjd"] = Time(lc_data["time"] + TIME_OFFSET, format="jd").mjd

    lcs = get_lightcurves("gaia_dr4", target, kwargs["radius"], lc_data, kwargs.get("split", False))

    return lcs

