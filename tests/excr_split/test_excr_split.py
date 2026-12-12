"""Sealed PyFABM cell with a single producer, particulate matter and passive tracers."""

from pathlib import Path

import numpy as np
import pytest
import yaml

pyfabm = pytest.importorskip("pyfabm")
BUILD = Path(__file__).resolve().parent / "build"
SPLIT = str(BUILD / "split")
BASELINE = str(BUILD / "baseline")
TRACERS = "R1c R1n R1p R2c N1p N3n N4n O2o O3c".split()


def snapshot(tmp_path, lib=SPLIT, docdyn=True, **overrides):
    parameters = dict(
        docdyn=docdyn, sum=2.5, q10=2.0, srs=0.0373, pu_ea=0.14, pu_ra=0.3,
        qnlc=0.0042, qplc=0.00015, xqcp=1.0, xqcn=1.0, xqn=1.075, xqp=2.0,
        qun3=0.01, qun4=0.01, qurp=0.00037, sdo=0.05, alpha=6.33, beta=0.08,
        phim=0.0218, Limnut=1, uB1c_O2=0.0833, urB1_O2=0.0833, esni=0.7,
        ndeposition=0,
    )
    if not docdyn:
        parameters["R1R2"] = 0.3
    parameters.update(overrides)
    instances = {name: dict(model="tracer") for name in TRACERS + ["TA"]}
    instances["R6"] = dict(model="ersem/pelagic_base", parameters=dict(composition="cnp"))
    coupling = {name: name + "/c" for name in TRACERS}
    coupling.update(RP="R6", alkalinity_expressed_as_mole_equivalent="TA/c")
    instances["P1"] = dict(model="ersem/primary_producer", parameters=parameters,
                           coupling=coupling)
    path = tmp_path / "fabm.yaml"
    path.write_text(yaml.safe_dump(dict(instances=instances)))
    model = pyfabm.Model(str(path), libname=lib)
    model.findDependency("temperature").value = 20
    model.findDependency("downwelling_photosynthetic_radiative_flux").value = 50
    model.cell_thickness = 1.0
    diagnostics = [v for v in model.diagnostic_variables if v.name.startswith("P1/")]
    for v in diagnostics:
        v.save = True
    assert model.start(), pyfabm.getError()
    model.interior_state[:] = 0
    # Intermediate quotas give both stress and activity excretion, plus dissolved lysis.
    for name, value in {"P1/c": 100, "P1/n": 0.9, "P1/p": 0.06, "P1/Chl": 2,
                        "N1p/c": 1, "N3n/c": 3, "N4n/c": 2, "O2o/c": 200,
                        "O3c/c": 2000, "TA/c": 2300}.items():
        model.findStateVariable(name).value = value
    sources = model.get_sources()[0]
    values = {v.name: s for v, s in zip(model.interior_state_variables, sources)}
    values.update({v.name: float(v.value) for v in diagnostics})
    assert np.isfinite(list(values.values())).all()
    return values


@pytest.mark.parametrize("docdyn", [True, False])
def test_legacy_bytes(tmp_path, docdyn):
    def raw(lib, **params):
        values = snapshot(tmp_path, lib, docdyn, **params)
        return {name: np.float64(value).tobytes() for name, value in values.items()}

    head = raw(BASELINE)
    assert raw(SPLIT) == head
    assert raw(SPLIT, exc_R1=0.0) == head


@pytest.mark.parametrize("fraction", [0.25, 0.5, 1.0])
def test_carbon_split(tmp_path, fraction):
    base = snapshot(tmp_path, BASELINE)
    result = snapshot(tmp_path, exc_R1=fraction)
    # Legacy R2 receives all excretion. Labile lysis and its N/P remain in R1.
    excretion = base["P1/fPIR2c"]
    assert excretion > 0 and base["P1/fPIR1c"] > 0
    assert base["R1n/c"] > 0 and base["R1p/c"] > 0
    assert result["P1/fPIR2c"] == (1 - fraction) * excretion
    assert result["P1/fPIR1c"] == base["P1/fPIR1c"] + fraction * excretion
    changed = set()
    for pool in ("R1c", "R2c"):
        changed.update((pool + "/c", "P1/fPI" + pool, "P1/" + pool + "_sms"))
        assert result["P1/" + pool + "_sms"] == result[pool + "/c"]
        assert result[pool + "/c"] * 86400 == pytest.approx(
            result["P1/fPI" + pool], rel=1e-14, abs=1e-14)
    for key in base.keys() - changed:
        assert result[key] == base[key], key
    carbon = sum(result[k] for k in ("P1/c", "R6/c", "R1c/c", "R2c/c"))
    assert abs((carbon + 12.011 * result["O3c/c"]) * 86400) < 1e-12


@pytest.mark.parametrize("docdyn, fraction", [(True, -0.1), (True, 1.1), (True, "NaN"),
                                               (False, 0.5)])
def test_refusals(tmp_path, docdyn, fraction):
    try:
        with pytest.raises(pyfabm.FABMException, match="exc_R1" if docdyn else "docdyn"):
            snapshot(tmp_path, docdyn=docdyn, exc_R1=fraction)
    finally:
        pyfabm.get_lib(SPLIT).reset_error_state()
