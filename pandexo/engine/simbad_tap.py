"""Query SIMBAD stellar magnitudes, failing over between TAP services."""

import logging

import numpy as np
import requests
from astropy.table import Table

logger = logging.getLogger(__name__)

# SIMBAD TAP services in order of preference. The US (Harvard) mirror is tried
# first, then the South African (IDIA) mirror, then the original CDS service
# in Strasbourg. See https://simbad.u-strasbg.fr/ for the list of mirrors.
SIMBAD_TAP_URLS = (
    ("Harvard", "https://simbad.cfa.harvard.edu/simbad/sim-tap"),
    ("IDIA", "https://simbad.idia.ac.za/simbad/sim-tap"),
    ("CDS", "https://simbad.cds.unistra.fr/simbad/sim-tap"),
)


class SimbadTAPError(RuntimeError):
    """The target could not be queried at any of the SIMBAD TAP services."""


def _adql_string(value):
    """Escape a value for use inside a single-quoted ADQL string."""
    return str(value).replace("'", "''")


def _float_or_none(value):
    if np.ma.is_masked(value):
        return None
    if hasattr(value, "value"):
        value = value.value
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(value):
        return None
    return value


def _query_magnitudes(url, star_name, timeout):
    """Query a single SIMBAD TAP service for a star's J and H magnitudes.

    Returns
    -------
    dict
        ``{"Jmag": float or None, "Hmag": float or None}``. Both values are
        ``None`` if the service does not know the star or its magnitudes.
    """

    query = (
        "SELECT flux.filter, flux.flux FROM flux "
        "JOIN ident ON flux.oidref = ident.oidref "
        f"WHERE ident.id = '{_adql_string(star_name)}' "
        "AND flux.filter IN ('J','H')")
    response = requests.post(
        f"{url}/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
              "QUERY": query},
        timeout=timeout)
    response.raise_for_status()

    # A service that is up but unhealthy can answer with an HTML or VOTable
    # error document, which must trigger a failover instead of a failed parse
    try:
        table = Table.read(response.text, format="ascii.csv")
    except Exception as exc:
        raise SimbadTAPError(f"malformed TAP result: {exc}") from exc
    if not {"filter", "flux"}.issubset(table.colnames):
        raise SimbadTAPError(
            f"unexpected TAP result columns: {table.colnames}")

    magnitudes = {"Jmag": None, "Hmag": None}
    for row in table:
        key = f"{str(row['filter']).strip()}mag"
        if key in magnitudes and magnitudes[key] is None:
            magnitudes[key] = _float_or_none(row["flux"])
    return magnitudes


def get_simbad_magnitudes(star_name, servers=None, timeout=10):
    """Get a star's J and H magnitudes from SIMBAD.

    The SIMBAD TAP services are tried in order, moving on to the next one if a
    service is unreachable, times out, or returns an error. A service that
    answers without any rows for the star is final.

    Parameters
    ----------
    star_name : str
        Star identifier accepted by SIMBAD's identifier query.
    servers : str or sequence of str, optional
        Base URL(s) of the SIMBAD TAP services to try, in order. Defaults to
        the Harvard (US), IDIA (South Africa), and CDS (Strasbourg) services.
    timeout : float, default 10
        Seconds to wait for each service to connect and respond.

    Returns
    -------
    dict
        ``{"Jmag": float or None, "Hmag": float or None}``; magnitudes that
        SIMBAD does not have are ``None``.

    Raises
    ------
    SimbadTAPError
        If none of the SIMBAD services could be queried.
    """

    if servers is None:
        servers = SIMBAD_TAP_URLS
    elif isinstance(servers, str):
        servers = (servers,)
    servers = [(url, url) if isinstance(url, str) else url for url in servers]

    errors = []
    last_error = None
    for name, url in servers:
        logger.info("[SIMBAD TAP] Attempting %s (%s)", name, url)
        try:
            magnitudes = _query_magnitudes(url, star_name, timeout)
        except (requests.RequestException, SimbadTAPError) as exc:
            last_error = exc
            reason = " ".join(str(exc).split()) or type(exc).__name__
            errors.append(f"{name}: {reason}")
            logger.warning("[SIMBAD TAP] %s failed: %s", name, reason)
            continue

        logger.info("[SIMBAD TAP] %s answered for %s", name, star_name)
        return magnitudes

    raise SimbadTAPError(
        f"All SIMBAD TAP services failed: {'; '.join(errors)}") from last_error
