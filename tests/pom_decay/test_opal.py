"""Exercise pom_decay in PyFABM. POM_TEST_LIB can select a local 0-D or 1-D build.

Set POM_BASE_LIB to a pre-change build of the same shape for the byte comparison.
"""

import os

import numpy as np
import pytest
import yaml

pyfabm = pytest.importorskip("pyfabm")
DAY = 86400
POOLS = "RPc RPn RPp RPs RPf R1c R2c R3c R1n R1p O2o O3c N4n N1p N5s N7f".split()


def setup_model(tmp_path, parameters, omit=(), lib=None):
    coupling = {name: f"{name}/c" for name in POOLS if name not in omit}
    coupling["alkalinity_expressed_as_mole_equivalent"] = "TA/c"
    pools = {name: {"model": "tracer"} for name in [*POOLS, "TA"]}
    pools["decay"] = {"model": "ersem/pom_decay", "coupling": coupling}
    if parameters:
        pools["decay"]["parameters"] = parameters
    path = tmp_path / "fabm.yaml"
    path.write_text(yaml.safe_dump({"instances": pools}), encoding="ascii")
    lib = lib or os.getenv("POM_TEST_LIB", "fabm_0d")
    shape = (30,) if pyfabm.get_lib(lib).ndim_int == 1 else ()
    model = pyfabm.Model(str(path), libname=lib, shape=shape)
    model.findDependency("temperature").value = 20.0
    for diag in model.diagnostic_variables:
        if diag.name.startswith("decay/rate"):
            diag.save = True
    model.cell_thickness = 1.0
    assert model.start(), pyfabm.getError()
    return model


def si_sources(model):
    sources, _, _ = model.get_sources()
    names = model.interior_state_variables
    return sources[names.index("RPs/c")], sources[names.index("N5s/c")]


@pytest.mark.parametrize("switch", [{}, {"si_separate": False}])
def test_legacy_law(tmp_path, switch):
    model = setup_model(tmp_path, switch)
    assert "decay/rate_si" not in model.diagnostic_variables
    model.findStateVariable("O2o/c").value = 5.0
    model.findStateVariable("RPs/c").value = 8.0
    donor, receiver = si_sources(model)
    # T=20: et = 1 - 2**(-4); O2=K_O2: fO2 = 1/2.
    np.testing.assert_allclose(receiver * DAY, 0.6, rtol=1e-14)
    np.testing.assert_array_equal(donor, -receiver)


@pytest.mark.parametrize("temperature,n5s,sat,stock,per_day,expected", [
    (15, 9, 0, 8, True, 1),       # Tref, no inhibition, zero oxygen
    (15, 9, -1, 8, False, DAY),   # legacy seconds, diagnostic still per day
    (45, 3, 4, 8, True, 2),       # pure Q10 above the organic heat cutoff
    (15, 4, 4, 8, True, 0),       # saturated
    (15, 5, 4, 8, True, 0),       # supersaturated
    (15, 0, 4, -1, True, 0),      # no dissolution from negative stock
])
def test_opal_flux(tmp_path, temperature, n5s, sat, stock, per_day, expected):
    model = setup_model(tmp_path, {"si_separate": True, "k_dis_si": 0.125,
                                   "q10_si": 2, "Tref_si": 15, "si_sat": sat,
                                   "rates_per_day": per_day})
    model.findDependency("temperature").value = temperature
    model.findStateVariable("O2o/c").value = 0
    model.findStateVariable("RPs/c").value = stock
    model.findStateVariable("N5s/c").value = n5s
    donor, receiver = si_sources(model)
    np.testing.assert_array_equal(donor, -receiver)
    np.testing.assert_allclose(receiver * DAY, expected, rtol=1e-14, atol=0)
    np.testing.assert_array_equal(model.findDiagnosticVariable("decay/rate_si").value, expected)


def test_optional_couplings(tmp_path):
    model = setup_model(tmp_path, {}, omit=("N5s",))
    donor, receiver = si_sources(model)
    assert np.all(donor < 0)
    np.testing.assert_array_equal(receiver, 0)
    model = setup_model(tmp_path, {"si_separate": True}, omit=("RPs", "N5s"))
    donor, receiver = si_sources(model)
    np.testing.assert_array_equal(donor, 0)
    np.testing.assert_array_equal(receiver, 0)
    np.testing.assert_array_equal(model.findDiagnosticVariable("decay/rate_si").value, 0)
    with pytest.raises(pyfabm.FABMException, match="si_separate requires N5s when RPs is coupled"):
        setup_model(tmp_path, {"si_separate": True}, omit=("N5s",))
    model.fabm.reset_error_state()


def test_nonnegative_coefficient(tmp_path):
    with pytest.raises(pyfabm.FABMException, match="k_dis_si"):
        setup_model(tmp_path, {"si_separate": True, "k_dis_si": -0.125})
    pyfabm.get_lib(os.getenv("POM_TEST_LIB", "fabm_0d")).reset_error_state()


@pytest.mark.skipif("POM_BASE_LIB" not in os.environ, reason="needs a pre-change PyFABM build")
def test_legacy_bytes(tmp_path):
    def result(lib, parameters):
        model = setup_model(tmp_path, parameters, lib=lib)
        for i, var in enumerate(model.interior_state_variables):
            var.value = (1.75 + np.arange(var.value.size).reshape(var.value.shape)) / (i + 1)
        model.findDependency("temperature").value = 13.7 + model.findStateVariable("RPs/c").value
        sources, _, _ = model.get_sources()
        data = {v.name: s.tobytes() for v, s in zip(model.interior_state_variables, sources)}
        data.update({d.name: d.value.tobytes() for d in model.diagnostic_variables
                     if d.name.startswith("decay/rate")})
        return data

    baseline = result(os.environ["POM_BASE_LIB"], {})
    assert result(None, {}) == baseline
    assert result(None, {"si_separate": False}) == baseline
    separate = result(None, {"si_separate": True, "k_dis_si": 0.125})
    for name, value in baseline.items():
        if name not in ("RPs/c", "N5s/c"):
            assert separate[name] == value, name
