import astropy.units as u
import numpy as np

from pandexo.engine.create_input import bothTrans, hst_spec


WAVE_UM = np.array([1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0])
DEPTH = np.array([0.010, 0.011, 0.012, 0.013, 0.014, 0.015, 0.016])
WAVE_HZ = (WAVE_UM * u.um).to_value(u.Hz, equivalencies=u.spectral())


def _out_trans():
    return {
        "wave": np.linspace(0.5, 10.0, 200),
        "flux_out_trans": np.linspace(2e6, 1e6, 200),
    }


def _user_planet(exopath, w_unit):
    return {
        "type": "user",
        "exopath": exopath,
        "w_unit": w_unit,
        "f_unit": "rp^2/r*^2",
    }


def test_bothtrans_hz_input_matches_micron_input():
    expected = bothTrans(_out_trans(), _user_planet({"w": WAVE_UM, "f": DEPTH}, "um"))
    result = bothTrans(_out_trans(), _user_planet({"w": WAVE_HZ, "f": DEPTH}, "Hz"))

    assert len(expected["wave"]) > 0
    for key in ("wave", "model_wave", "model_spec", "frac",
                "flux_in_trans", "flux_out_trans"):
        np.testing.assert_allclose(result[key], expected[key], rtol=1e-12)


def test_hst_spec_converts_hz_planet_wavelengths_to_microns(tmp_path):
    path = tmp_path / "planet_hz.txt"
    np.savetxt(path, np.column_stack([WAVE_HZ, DEPTH]))

    wave, flux = hst_spec(_user_planet(str(path), "Hz"), star=None)

    np.testing.assert_allclose(wave, WAVE_UM, rtol=1e-12)
    np.testing.assert_allclose(flux, DEPTH)
