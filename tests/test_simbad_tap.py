import pytest
import requests

from pandexo.engine import simbad_tap
from pandexo.engine.simbad_tap import SIMBAD_TAP_URLS, SimbadTAPError

pytestmark = [
    pytest.mark.filterwarnings(
        "ignore:pkg_resources is deprecated as an API:UserWarning:pandexo\\.engine\\.utils"
    ),
    pytest.mark.filterwarnings(
        "ignore:Deprecated call to `pkg_resources\\.declare_namespace.*:DeprecationWarning"
    ),
]

GOOD_CSV = 'filter,flux\n"H",8.231\n"J",8.409\n'
EMPTY_CSV = "filter,flux\n"
HTML = "<html><body><h1>404 Not Found</h1></body></html>"


class FakeResponse:
    def __init__(self, text="", status_code=200):
        self.text = text
        self.status_code = status_code

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} Error")


def mock_post(monkeypatch, behaviors):
    """Mock ``requests.post``; ``behaviors`` maps a service URL to a text,
    status code, or exception to raise. Returns the list of URLs queried."""
    calls = []

    def fake_post(url, data=None, timeout=None):
        calls.append(url)
        assert timeout is not None
        assert data["LANG"] == "ADQL"
        behavior = behaviors[url.removesuffix("/sync")]
        if isinstance(behavior, Exception):
            raise behavior
        return FakeResponse(*behavior)

    monkeypatch.setattr(simbad_tap.requests, "post", fake_post)
    return calls


def tap_url(name):
    return dict(SIMBAD_TAP_URLS)[name]


def test_magnitudes_are_parsed(monkeypatch):
    calls = mock_post(monkeypatch, {tap_url("Harvard"): (GOOD_CSV,)})

    magnitudes = simbad_tap.get_simbad_magnitudes("WASP-18")

    assert magnitudes == {"Jmag": 8.409, "Hmag": 8.231}
    assert calls == [f"{tap_url('Harvard')}/sync"]


@pytest.mark.parametrize(
    "csv, expected",
    [
        ('filter,flux\n"H",8.231\n', {"Jmag": None, "Hmag": 8.231}),
        ('filter,flux\n"J",8.409\n', {"Jmag": 8.409, "Hmag": None}),
        ('filter,flux\n"J",\n"H",8.231\n', {"Jmag": None, "Hmag": 8.231}),
        ('filter,flux\n"J",NaN\n"H",8.231\n', {"Jmag": None, "Hmag": 8.231}),
    ],
)
def test_missing_magnitudes_are_none(monkeypatch, csv, expected):
    mock_post(monkeypatch, {tap_url("Harvard"): (csv,)})

    assert simbad_tap.get_simbad_magnitudes("WASP-18") == expected


def test_fails_over_from_timeout_to_next_service(monkeypatch):
    calls = mock_post(monkeypatch, {
        tap_url("Harvard"): requests.Timeout("timed out"),
        tap_url("IDIA"): (GOOD_CSV,),
    })

    magnitudes = simbad_tap.get_simbad_magnitudes("WASP-18")

    assert magnitudes == {"Jmag": 8.409, "Hmag": 8.231}
    assert calls == [f"{tap_url('Harvard')}/sync", f"{tap_url('IDIA')}/sync"]


def test_fails_over_from_html_and_http_errors(monkeypatch):
    calls = mock_post(monkeypatch, {
        tap_url("Harvard"): (HTML,),
        tap_url("IDIA"): (HTML, 404),
        tap_url("CDS"): (GOOD_CSV,),
    })

    magnitudes = simbad_tap.get_simbad_magnitudes("WASP-18")

    assert magnitudes == {"Jmag": 8.409, "Hmag": 8.231}
    assert len(calls) == 3


def test_service_without_rows_is_final(monkeypatch):
    calls = mock_post(monkeypatch, {
        tap_url("Harvard"): (EMPTY_CSV,),
        tap_url("IDIA"): (GOOD_CSV,),
    })

    magnitudes = simbad_tap.get_simbad_magnitudes("Not A Star")

    assert magnitudes == {"Jmag": None, "Hmag": None}
    assert calls == [f"{tap_url('Harvard')}/sync"]


def test_all_services_failing_raises_with_every_service_named(monkeypatch):
    mock_post(monkeypatch, {
        tap_url("Harvard"): requests.Timeout("timed out"),
        tap_url("IDIA"): requests.ConnectionError("refused"),
        tap_url("CDS"): (HTML, 404),
    })

    with pytest.raises(SimbadTAPError) as excinfo:
        simbad_tap.get_simbad_magnitudes("WASP-18")

    message = str(excinfo.value)
    for name, _ in SIMBAD_TAP_URLS:
        assert f"{name}:" in message


def test_star_name_quotes_are_escaped(monkeypatch):
    queries = []

    def fake_post(url, data=None, timeout=None):
        queries.append(data["QUERY"])
        return FakeResponse(GOOD_CSV)

    monkeypatch.setattr(simbad_tap.requests, "post", fake_post)

    simbad_tap.get_simbad_magnitudes("Barnard's Star")

    assert "ident.id = 'Barnard''s Star'" in queries[0]


def test_run_online_uses_tap_helper(monkeypatch):
    from pandexo.engine import run_online

    mock_post(monkeypatch, {tap_url("Harvard"): (GOOD_CSV,)})

    assert run_online.get_simbad_magnitudes("WASP-18") == {
        "Jmag": 8.409,
        "Hmag": 8.231,
    }


def _fake_planet_data():
    return {
        "Teff": 6400, "Fe/H": 0.1, "stellar_gravity": 4.3,
        "Rs": 1.2, "Rs_unit": "Rsun", "Rp": 1.2, "Rp_unit": "Rjup",
        "Mp": 10.0, "Mp_unit": "Mjup", "transit_duration": 0.1,
        "transit_duration_unit": "day", "orbital_period": 1.0,
        "orbital_period_unit": "day", "inclination": 85.0, "a/Rs": 3.5,
        "omega": 90.0, "eccentricity": 0.0,
    }


def test_load_exo_dict_uses_simbad_when_exomast_lacks_magnitudes(monkeypatch):
    from pandexo.engine import justdoit

    monkeypatch.setattr(justdoit, "get_target_data",
                        lambda name: [_fake_planet_data()])
    monkeypatch.setattr(justdoit, "get_simbad_magnitudes",
                        lambda name: {"Jmag": 8.409, "Hmag": None})

    exo_dict = justdoit.load_exo_dict("WASP-18 b", pl_kwargs={"Hmag": 8.0})

    assert exo_dict["star"]["jmag"] == 8.409
    assert exo_dict["star"]["hmag"] == 8.0


def test_load_exo_dict_requires_magnitude_when_simbad_is_down(monkeypatch):
    from pandexo.engine import justdoit

    def down(name):
        raise SimbadTAPError("All SIMBAD TAP services failed")

    monkeypatch.setattr(justdoit, "get_target_data",
                        lambda name: [_fake_planet_data()])
    monkeypatch.setattr(justdoit, "get_simbad_magnitudes", down)

    with pytest.raises(Exception, match="Please enter it with pl_kwargs"):
        justdoit.load_exo_dict("WASP-18 b")
