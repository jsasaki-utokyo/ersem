"""Sealed 0-D B1 tests using FABM's actual source terms and diagnostics."""

import os

import numpy as np
import pytest
import yaml

pyfabm = pytest.importorskip("pyfabm")
LIB = os.environ.get("B1_TEST_LIB", "fabm_0d")
POOLS = "R1c R1n R1p R2c R3c N4n N1p O2o O3c".split()
DAY = 86400
CMASS = 12.011
UR = 0.09
TEMP = 25.0
O2 = 6.0
Q10 = 2.03933
K_L = 0.3
PU = 0.6
PUO = 0.2
B = 0.08
QN = 0.016
QP = 0.002


def setup_cell(tmp_path, mask, lib=LIB, mode=1, **overrides):
    parameters = dict(
        iswBlim=2, q10=2.0, chdo=0.3, chn=0.5, chp=0.1, sd=0.0, sum=2.2,
        pu=PU, puo=PUO, srs=0.0, qpc=QP, qnc=QN, ur_O2=UR, sR1N1=0.0,
        sR1N4=0.0, fsink=0.0, c0=0.0, rR2=0.4, rR3=0.3, frR3=B,
        o2law_mask=mask, isw_ledger=1,
    )
    if mode is not None:
        parameters["isw_dom_proc"] = mode
    if mode == 1:
        # A zero legacy cap would trap if used as a denominator.
        parameters.update(k_L=K_L, sR1=0.0)
    parameters.update(overrides)
    coupling = {name: name + "/c" for name in POOLS}
    coupling["alkalinity_expressed_as_mole_equivalent"] = "TA/c"
    instances = {name: {"model": "tracer"} for name in POOLS + ["TA"]}
    if parameters.get("nRP"):
        instances["R4"] = dict(model="ersem/pelagic_base", parameters=dict(composition="cnp"))
        coupling["RP1"] = "R4"
    instances["B1"] = dict(model="ersem/bacteria_docdyn", parameters=parameters,
                           coupling=coupling)
    path = tmp_path / "fabm.yaml"
    path.write_text(yaml.safe_dump(dict(instances=instances)))
    model = pyfabm.Model(str(path), libname=lib)
    model.findDependency("temperature").value = TEMP
    model.findDependency("fractional_saturation_of_oxygen").value = 0.15
    for diag in model.diagnostic_variables:
        if diag.name.startswith("B1/"):
            diag.save = True
    model.cell_thickness = 1.0
    assert model.start(), pyfabm.getError()
    model.interior_state[:] = 0
    for name, value in dict(R1c=100, R1n=1.8, R1p=0.16, N4n=2, N1p=1, O2o=O2).items():
        model.findStateVariable(name + "/c").value = value
    return model


def evaluate(model):
    sources = model.get_sources()[0] * DAY
    rates = {v.name: s for v, s in zip(model.interior_state_variables, sources)}
    diagnostics = {d.name[3:]: float(d.value) for d in model.diagnostic_variables
                   if d.name.startswith("B1/")}
    assert np.isfinite(sources).all()
    assert np.isfinite(list(diagnostics.values())).all()
    return rates, diagnostics


@pytest.mark.parametrize("mask", [0, 15])
def test_empty(tmp_path, mask):
    model = setup_cell(tmp_path, mask, nRP=1, sRP1R1=0.0)
    model.findStateVariable("R1c/c").value = 0
    model.findStateVariable("R4/c").value = 10
    rates, diag = evaluate(model)
    assert diag["dom_proc_U"] == diag["fR1B1n"] == diag["fR1B1p"] == 0
    assert all(value == 0 for value in rates.values())


@pytest.mark.parametrize("mask", [0, 15])
def test_sealed_cell(tmp_path, mask):
    """RK4 over four days. Prescribe O2 but integrate its demand separately."""
    model = setup_cell(tmp_path, mask, alpha_SL=0.25)
    idx = model.interior_state_variables.index
    diag = model.findDiagnosticVariable
    theta = Q10 ** ((TEMP - 20) / 10)
    facc = O2 / (3 + O2)
    k = K_L * theta * facc
    dt = 0.01
    steps = 400
    initial = model.interior_state.copy()

    def budgets(x):
        return np.array([
            x[idx("R1c/c")] + x[idx("R2c/c")] + x[idx("R3c/c")] + x[idx("B1/c")]
            + CMASS * x[idx("O3c/c")],
            x[idx("R1n/c")] + x[idx("B1/n")] + x[idx("N4n/c")],
            x[idx("R1p/c")] + x[idx("B1/p")] + x[idx("N1p/c")],
        ])

    def rhs(x):
        model.interior_state = x
        model.interior_state[idx("O2o/c")] = O2
        rates = model.get_sources()[0] * DAY
        assert np.isfinite(rates).all()
        resp = float(diag("B1/fB1O3c").value)
        assert abs(rates[idx("O2o/c")] + UR * resp) < 1e-14
        assert abs(rates[idx("O3c/c")] * CMASS - resp) < 1e-13
        return rates

    curves = []
    for stock in (0, 50):
        x = initial.copy()
        x[idx("B1/c")] = stock
        x[idx("B1/n")] = QN * stock
        x[idx("B1/p")] = QP * stock
        totals = budgets(x)
        curve = []
        for step in range(1, steps + 1):
            a = rhs(x)
            b = rhs(x + dt * a / 2)
            c = rhs(x + dt * b / 2)
            d = rhs(x + dt * c)
            x += dt / 6 * (a + 2*b + 2*c + d)
            curve.append(x[idx("R1c/c")])
            assert np.max(abs(budgets(x) / totals - 1)) < 5e-15
        curves.append(curve)
        expected = 100 * np.exp(-k * dt * np.arange(1, steps + 1))
        np.testing.assert_allclose(curve, expected, rtol=2e-12)
        assert x[idx("R1n/c")] == pytest.approx(1.8 * expected[-1] / 100, rel=2e-12)
        assert x[idx("R1p/c")] == pytest.approx(0.16 * expected[-1] / 100, rel=2e-12)
        assert x[idx("N4n/c")] > initial[idx("N4n/c")]
        assert x[idx("N1p/c")] > initial[idx("N1p/c")]
        assert O2 - x[idx("O2o/c")] == pytest.approx(UR * CMASS * x[idx("O3c/c")], rel=1e-13)
    np.testing.assert_array_equal(*curves)


def test_nutrient_routing_n_deficit(tmp_path):
    """N-deficient, P-rich B1 takes up ammonium and releases phosphate during R1 uptake."""
    model = setup_cell(tmp_path, 15)
    model.findStateVariable("B1/c").value = 10
    model.findStateVariable("B1/n").value = 5 * QN
    model.findStateVariable("B1/p").value = 15 * QP
    rates, diag = evaluate(model)

    # No mortality or independent mineralization. Only the N deficit is supply limited.
    k = K_L * Q10 ** ((TEMP - 20) / 10) * O2 / (3 + O2)
    nh4_uptake = 5 * QN * 2 / (2 + 0.5)
    po4_release = 5 * QP
    assert diag["fR1B1c"] == pytest.approx(100 * k)
    assert rates["B1/n"] == pytest.approx(1.8 * k + nh4_uptake)
    assert rates["B1/p"] == pytest.approx(0.16 * k - po4_release)
    assert rates["N4n/c"] == pytest.approx(-nh4_uptake)
    assert rates["N1p/c"] == pytest.approx(po4_release)
    assert rates["TA/c"] == pytest.approx(-nh4_uptake - po4_release)


def test_r2_r3_without_r1(tmp_path):
    # Leave residual DON and DOP in place. Disable product return to isolate the debits.
    model = setup_cell(tmp_path, 15, k_SL=0.05, k_R=0.025, frR3=0.0)
    model.findStateVariable("R1c/c").value = 0
    model.findStateVariable("R2c/c").value = 40
    model.findStateVariable("R3c/c").value = 20
    rates, diag = evaluate(model)
    factor = Q10 ** ((TEMP - 20) / 10) * O2 / (3 + O2)
    u_sl = 40 * 0.05 * factor
    u_r = 20 * 0.025 * factor
    assert diag["fR1B1c"] == diag["fR1B1n"] == diag["fR1B1p"] == 0
    assert rates["R1c/c"] == rates["R1n/c"] == rates["R1p/c"] == 0
    assert diag["fR2B1c"] == pytest.approx(u_sl)
    assert diag["fR3B1c"] == pytest.approx(u_r)
    assert diag["dom_proc_U"] == pytest.approx(u_sl + u_r)
    assert rates["R2c/c"] == pytest.approx(-u_sl)
    assert rates["R3c/c"] == pytest.approx(-u_r)


@pytest.mark.parametrize("mask,params", [
    pytest.param(mask, {}, id=str(mask)) for mask in (0, 1, 2, 4, 8, 15)
] + [
    pytest.param(15, dict(frR3=0.16, pu=0.45, puo=0.1, Tref=15.0, iswBlim=1),
                 id="15-alternate"),
])
def test_partition_and_physiology(tmp_path, mask, params):
    # Distinguish F_acc=0.75, F_B=0.2 and fractional saturation=0.15.
    model = setup_cell(tmp_path, mask, k_SL=0.05, k_R=0.025, alpha_SL=0.25,
                       q10_dom=4.0, K_O2_dom=2.0, srs=0.1, sd=0.05, isw_sR1_temp=1,
                       **(dict(o2law_K=12, o2law_n=2) if mask else {}), **params)
    for name, value in {"R2c/c": 40, "R3c/c": 20, "B1/c": 10, "B1/n": 10*QN,
                        "B1/p": 10*QP}.items():
        model.findStateVariable(name).value = value
    rates, diag = evaluate(model)
    factor = 2 * 0.75
    u_l = 100 * K_L * factor
    u_sl = 40 * 0.05 * factor
    u_r = 20 * 0.025 * factor
    u = u_l + u_sl + u_r
    assert diag["dom_proc_theta"] == 2
    assert diag["dom_proc_Facc"] == 0.75
    assert diag["dom_proc_U"] == pytest.approx(u)
    assert diag["fR1B1c"] == pytest.approx(u_l)
    assert diag["fR2B1c"] == pytest.approx(u_sl)
    assert diag["fR3B1c"] == pytest.approx(u_r)
    assert diag["fR1B1n"] == pytest.approx(K_L * factor * 1.8)
    assert diag["fR1B1p"] == pytest.approx(K_L * factor * 0.16)
    pu, puo = params.get("pu", PU), params.get("puo", PUO)
    b = params.get("frR3", B)
    y = pu * 0.2 + puo * 0.8 if mask & 4 else pu
    activity = (1 - y) * u / (1 + b)
    et = 2 ** ((TEMP - params.get("Tref", 20)) / 10)
    if not mask & 1:
        et -= 2 ** ((TEMP - 32) / 3)
    rest = et * (0.2 if mask & 8 else 1)
    withheld = et - rest
    mortality = 0.5*et + withheld
    if mask:
        assert diag["o2law_F"] == pytest.approx(0.2)
        assert diag["o2law_withheld"] == pytest.approx(withheld)
    assert rates["B1/c"] == pytest.approx(y*u - rest - mortality)
    # Initial quotas are at target, so only R1 uptake and mortality change B1 N and P.
    assert rates["B1/n"] == pytest.approx(K_L * factor * 1.8 - mortality * QN)
    assert rates["B1/p"] == pytest.approx(K_L * factor * 0.16 - mortality * QP)
    assert rates["N4n/c"] == rates["N1p/c"] == rates["TA/c"] == 0
    assert rates["R1c/c"] == pytest.approx(mortality - u_l)
    assert rates["R2c/c"] == pytest.approx(0.25 * b * activity - u_sl)
    assert rates["R3c/c"] == pytest.approx(0.75 * b * activity - u_r)
    assert rates["O2o/c"] == pytest.approx(-UR * (activity + rest))
    assert diag["ledger_resp_O2o"] == pytest.approx(rates["O2o/c"])
    assert diag["ledger_resp_O3c"] == pytest.approx(rates["O3c/c"])


@pytest.mark.parametrize("mask", [0, 15])
def test_anoxia_and_defaults(tmp_path, mask):
    model = setup_cell(tmp_path, mask)
    _, diag = evaluate(model)
    assert diag["fB1R2c"] == 0
    assert diag["fB1R3c"] == pytest.approx(B * diag["fB1O3c"])
    model.findStateVariable("O2o/c").value = 0
    rates, diag = evaluate(model)
    assert diag["dom_proc_U"] == diag["dom_proc_Facc"] == 0
    assert all(value == 0 for value in rates.values())


@pytest.mark.parametrize("params, message", [
    (dict(mode=2), "isw_dom_proc"),
    (dict(denit=1), "isw_dom_proc=1.*denit=0"),
    (dict(nRP=1, sRP1R1=0.01), "isw_dom_proc=1.*sRP"),
    (dict(k_L=-1), "k_L"),
    (dict(k_SL=-1), "k_SL"),
    (dict(k_R=-1), "k_R"),
    (dict(k_L="NaN"), "k_L"),
    (dict(k_SL="Inf"), "k_SL"),
    (dict(q10_dom=0), "q10_dom"),
    (dict(K_O2_dom=0), "K_O2_dom"),
    (dict(alpha_SL=-0.1), "alpha_SL"),
    (dict(alpha_SL=1.1), "alpha_SL"),
    (dict(frR3=-1), "frR3"),
])
def test_refusals(tmp_path, params, message):
    try:
        with pytest.raises(pyfabm.FABMException, match=message):
            setup_cell(tmp_path, 15, **params)
    finally:
        pyfabm.get_lib(LIB).reset_error_state()


@pytest.mark.parametrize("mask", [0, 15])
@pytest.mark.parametrize("limitation", [1, 2])
def test_unchanged_physiology(tmp_path, mask, limitation):
    """Switch off DOC uptake in both modes and compare all other processes."""
    def snapshot(mode):
        model = setup_cell(tmp_path, mask, mode=mode, iswBlim=limitation, sd=0.05,
                           c0=0.01, srs=0.1, sR1N1=0.02, sR1N4=0.03,
                           **(dict(k_L=0) if mode else dict(sum=0)))
        # N surplus, P deficit. Exercise both exchange signs and R2 excretion.
        for name, value in {"B1/c": 10, "B1/n": 20*QN, "B1/p": 5*QP}.items():
            model.findStateVariable(name).value = value
        rates, diag = evaluate(model)
        assert diag["fB1NIn"] > 0 > diag["fB1N1p"]
        assert diag["fB1R2c"] > 0
        return {**rates, **{k: v for k, v in diag.items() if not k.startswith("dom_proc_")}}

    assert snapshot(1) == pytest.approx(snapshot(0), rel=1e-14, abs=1e-15)


@pytest.mark.skipif("B1_BASE_LIB" not in os.environ, reason="set B1_BASE_REF in run.sh")
@pytest.mark.parametrize("mask", [0, 15])
def test_legacy_bytes(tmp_path, mask):
    def snapshot(lib, mode):
        model = setup_cell(tmp_path, mask, lib=lib, mode=mode, sd=0.05, srs=0.1,
                           c0=0.01, nRP=1, sRP1R1=0.01)
        for i, v in enumerate(model.interior_state_variables):
            v.value = 12.5 / (i + 1)
        rates, diag = evaluate(model)
        assert "dom_proc_U" not in diag
        return {k: np.float64(v).tobytes() for k, v in {**rates, **diag}.items()}

    baseline = snapshot(os.environ["B1_BASE_LIB"], None)
    assert snapshot(LIB, None) == baseline
    assert snapshot(LIB, 0) == baseline
