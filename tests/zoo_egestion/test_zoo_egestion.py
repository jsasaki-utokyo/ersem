"""Zooplankton in a closed PyFABM cell with passive B1, P2 and recipients."""
from pathlib import Path

import numpy as np
import pyfabm
import pytest
import yaml

BUILD = Path(__file__).resolve().parent / "build"
BASE = str(BUILD / "baseline")
LIB = str(BUILD / "zoo")
DAY = 86400.
QUOTA = dict(n=0.0126, p=0.000786)
POOR = (10., 0.02993, 0.001)
RICH = (10., 0.2, 0.015)


def passive_pools(dom):
    instances = {key: dict(model="tracer") for key in ("TA", "O2o", "O3c", "N1p", "N4n")}
    for pool in ("R1", "R2", "R6", "B1", "P2"):
        comp = "cnps" if pool == "R6" else "cnp"
        if pool == "R2" and not dom:
            comp = "c"
        instances[pool] = dict(model="ersem/pelagic_base", parameters=dict(composition=comp))
    return instances


def add_predator(instances, zoo, switch, mixed=False, dom=1, swap=None, **params):
    links = {key: key+"/c" for key in ("O2o", "O3c", "N1p", "N4n")}
    links.update(alkalinity_expressed_as_mole_equivalent="TA/c", RP="R6", prey1="B1")
    for pool in ("R1", "R2"):
        for x in instances[pool]["parameters"]["composition"]:
            links[pool+x] = pool+"/"+x
    if swap:
        a, b = "R1"+swap, "R2"+swap
        links[a], links[b] = links[b], links[a]
    par = dict(q10=2., minfood=12., chuc=32., sum=0.4, pu=0.4, pu_ea=0.5,
               pe_R1=0.37, srs=0.02, sd=0.05, sdo=0., chro=7.81, R1R2=0.25,
               qnc=QUOTA["n"], qpc=QUOTA["p"], urB1_O2=0.0833, gutdiss=0.5,
               c0=0.0033, xR1n=0.8, xR1p=1.2, nprey=1, suprey1=1.,
               isw_dom_cnp=dom, isw_o2lim=0, isw_ledger=1)
    if zoo in ("Z5", "Z6"):
        kind = "microzooplankton"
        par.update(stempn=0.5, stempp=0.5)
    else:
        kind = "mesozooplankton"
        par.update(pu_eaR=0.9, Minprey=0., repw=0.0025, mort=0.0025)
    if mixed:
        par.update(nprey=3, suprey2=0.25, suprey3=0.5)
        links.update(prey2="P2", prey3=zoo)
    if switch is not None:
        par.update(isw_egest_quota=switch)
    par.update(params)
    instances[zoo] = dict(model="ersem/"+kind, parameters=par, coupling=links)


def start_cell(path, lib, instances, stocks, shape=()):
    yaml_path = path / "fabm.yaml"
    yaml_path.write_text(yaml.safe_dump(dict(instances=instances)))
    model = pyfabm.Model(str(yaml_path), libname=lib, shape=shape)
    if model.fabm.variable_bottom_index:
        model.bottom_index = 1
    forcing = dict(temperature=20., fractional_saturation_of_oxygen=1., cell_thickness=1.)
    for dep in model.dependencies:
        if dep.name in forcing:
            dep.value = forcing[dep.name]
    for d in model.diagnostic_variables:
        if d.name.startswith(("Z4/", "Z5/", "Z6/")):
            d.save = True
    model.cell_thickness = 1.
    assert model.start(), pyfabm.getError()
    initial = {"O2o/c": 198.25, "TA/c": 2300., "O3c/c": 2000.}
    for pool, values in stocks.items():
        initial.update({pool+"/"+x: v for x, v in zip("cnp", values)})
    for v in model.interior_state_variables:
        v.value = initial.get(v.name, 0.)
    return model


def cell(path, zoo, switch=1, lib=LIB, stock=(0., 0., 0.), food=POOR,
         mixed=False, dom=1, swap=None, **params):
    instances = passive_pools(dom)
    add_predator(instances, zoo, switch, mixed, dom, swap, **params)
    return start_cell(path, lib, instances, {zoo: stock, "B1": food, "P2": RICH})


def rates(model, zoo):
    src = model.get_sources()[0]
    flux = {v.name: r for v, r in zip(model.interior_state_variables, src)}
    diag = {v.name.split("/", 1)[1]: float(v.value) for v in model.diagnostic_variables
            if v.name.startswith(zoo+"/")}
    assert np.isfinite(src).all() and np.isfinite(list(diag.values())).all()
    return flux, diag


BOTH = pytest.mark.parametrize("zoo", ["Z6", "Z4"])
EMPTY = (0., 0., 0.)
TINY = (1.e-6, 5.533e-12, 1.e-13)


def budget(f, zoo):
    # Include DIC (mmol to mg), inorganic nutrients and implicit Z4 N and P.
    pools = ("R1", "R2", "R6", "B1", "P2", zoo)
    for x, inorganic in zip("cnp", ("O3c/c", "N4n/c", "N1p/c")):
        terms = [f.get(pool+"/"+x, 0.) for pool in pools]
        terms.append(f[inorganic]*(12.011 if x == "c" else 1.))
        if zoo == "Z4" and x != "c":
            terms.append(f["Z4/c"]*QUOTA[x])
        assert abs(sum(terms)) <= 32*np.finfo(float).eps*sum(map(abs, terms)), (x, terms)


def check_routes(f, d, dom):
    for x, sink in zip("cnp", ("O3c/c", "N4n/c", "N1p/c")):
        dissolved = d["fZIRD"+x]
        fraction = 0.25 if x == "c" or dom else 1.
        inorganic = d["fZIO3c"]/12.011 if x == "c" else d["fZINI"+x]
        for key, expected in [("R1/"+x, dissolved*fraction),
                              ("R2/"+x, dissolved*(1.-fraction)),
                              ("R6/"+x, d["fZIRP"+x]), (sink, inorganic)]:
            assert f.get(key, 0.)*DAY == pytest.approx(expected, rel=2e-14, abs=0.), key


@BOTH
@pytest.mark.parametrize("stock,food,mixed,dom", [
    (EMPTY, POOR, False, 0), (TINY, POOR, False, 1), ((8., .13, .008), RICH, True, 1)])
def test_legacy_bytes(tmp_path, zoo, stock, food, mixed, dom):
    def snapshot(lib, switch):
        m = cell(tmp_path, zoo, switch, lib, stock, food, mixed, dom, isw_o2lim=1)
        f, d = rates(m, zoo)
        return [(k, np.float64(v).tobytes()) for k, v in (*f.items(), *d.items())]

    assert snapshot(LIB, 0) == snapshot(BASE, None)
    assert snapshot(LIB, 1) == snapshot(str(BUILD / "previous"), 1)


@pytest.mark.parametrize("reference,ref_switch,lib,switch,shape", [
    ("release_zoo", 1, "release_zoo", None, (1, 1)),
    ("release_baseline", None, "release_zoo", 0, (1, 1)),
    ("previous", 1, "zoo", 1, ()),
], ids=["release-default", "release-zero", "debug-one"])
def test_grazing_trajectory_bytes(tmp_path, reference, ref_switch, lib, switch, shape):
    # One box, one layer. Each predator grazes B1, P2 and itself.
    stocks = dict(B1=POOR, P2=RICH, Z4=(3.7,), Z5=(1.9, .023, .0017),
                  Z6=(.85, .014, .0006))

    def trajectory(name, mode):
        instances = passive_pools(dom=1)
        for zoo, preference in zip(("Z4", "Z5", "Z6"), (.85, .42, .13)):
            add_predator(instances, zoo, mode, mixed=True, suprey2=preference, isw_o2lim=1)
        model = start_cell(tmp_path, str(BUILD / name), instances, stocks, shape)
        names = [v.name for v in model.interior_state_variables]
        for step in range(24):
            src = model.get_sources(t=step*60.)[0]
            for zoo in ("Z4", "Z5", "Z6"):
                for prey in (1, 2):
                    assert model.diagnostic_variables[f"{zoo}/fprey{prey}c"].value.item() > 0.
            model.interior_state += 60.*src
            assert np.isfinite(src).all() and np.isfinite(model.interior_state).all()
            assert model.interior_state.min() >= 0.
            for field, array in [("tendency", src), ("state", model.interior_state)]:
                for key, value in zip(names, array):
                    yield step, field, key, value.tobytes()

    expected = list(trajectory(reference, ref_switch))
    assert list(trajectory(lib, switch)) == expected


@BOTH
@pytest.mark.parametrize("stock", [EMPTY, TINY])
def test_reproduce(tmp_path, zoo, stock):
    f, d = rates(cell(tmp_path, zoo, None, BASE, stock), zoo)
    budget(f, zoo)  # Conservation alone does not protect an empty predator.
    assert d["fprey1c"] > 0.
    for x in "np":
        assert d["fZIRD"+x] + d["fZIRP"+x] > d["fprey1"+x]
    if zoo == "Z6":
        for i, x in enumerate("np", 1):
            assert stock[i] + 10.*f[zoo+"/"+x] < 0.
    else:
        assert f["Z4/c"] < 0.


@BOTH
@pytest.mark.parametrize("dom", [0, 1])
@pytest.mark.parametrize("stock", [EMPTY, TINY, (1.e-12, 1.e-22, 1.e-22)])
@pytest.mark.parametrize("food", [POOR, (10., 0., 0.), (10., 0., .015), (10., .2, 0.)])
def test_boundary(tmp_path, zoo, stock, food, dom):
    model = cell(tmp_path, zoo, stock=stock, food=food, dom=dom)
    for _ in range(12):
        f, d = rates(model, zoo)
        budget(f, zoo)
        check_routes(f, d, dom)
        model.interior_state += 10.*np.array(list(f.values()))
        assert model.interior_state.min() >= 0.
        assert model.check_state(repair=False)


@BOTH
@pytest.mark.parametrize("switch", [None, 1], ids=["default", "explicit-one"])
@pytest.mark.parametrize("food,mixed,stock", [
    (POOR, False, EMPTY), (POOR, False, TINY), (POOR, True, (.001, 2.e-5, 1.e-6)),
    (RICH, True, (8., .13, .008)), ((0., 0., 0.), False, (8., .13, .008))])
def test_flux_law(tmp_path, zoo, food, mixed, stock, switch):
    f, d = rates(cell(tmp_path, zoo, switch=switch, food=food, mixed=mixed, stock=stock), zoo)
    budget(f, zoo)
    check_routes(f, d, 1)
    if mixed:
        assert d["fprey3c"] > 0.
    intake = {x: sum(d[f"fprey{i}{x}"] for i in range(1, 4 if mixed else 2)) for x in "cnp"}
    for i, x in enumerate("np", 1):
        q = QUOTA[x]
        tracked = stock[i] if zoo == "Z6" else stock[0]*q
        demand = (tracked + .0033*q)/(stock[0]+.0033)
        organic = min(.3*intake["c"]*demand, intake[x]) + .05*tracked
        dissolved = organic*.37*(.8 if x == "n" else 1.2)
        assert d["fZIRD"+x] == pytest.approx(dissolved, rel=2e-14, abs=0.)
        assert d["fZIRP"+x] == pytest.approx(organic-dissolved, rel=2e-14, abs=0.)
        if zoo == "Z6":
            excess = .5*max(0., tracked-stock[0]*q)
            assert d["fZINI"+x] == pytest.approx(excess, rel=2e-14, abs=0.)


@BOTH
def test_no_background_or_stock(tmp_path, zoo):
    f, _ = rates(cell(tmp_path, zoo, c0=0.), zoo)
    assert all(v == 0. for v in f.values())


@BOTH
def test_zero_assimilation(tmp_path, zoo):
    f, _ = rates(cell(tmp_path, zoo, pu=0., pe_R1=.22, pu_ea=.6), zoo)
    budget(f, zoo)
    assert f[zoo+"/c"] == 0.


@BOTH
def test_rich_diet(tmp_path, zoo):
    opts = dict(food=RICH, stock=(8., .13, .008), mixed=True, isw_o2lim=1)
    old = rates(cell(tmp_path, zoo, None, BASE, **opts), zoo)
    new = rates(cell(tmp_path, zoo, **opts), zoo)
    budget(new[0], zoo)
    for before, after in zip(old, new):
        assert after == pytest.approx(before, rel=3.e-14, abs=0.)


def test_meso_detritus(tmp_path):
    f, d = rates(cell(tmp_path, "Z4", food=RICH, prey1ispom=True), "Z4")
    budget(f, "Z4")
    check_routes(f, d, 1)
    for x in "np":
        expected = .6*.9*d["fprey1c"]*QUOTA[x]
        assert d["fZIRD"+x]+d["fZIRP"+x] == pytest.approx(expected, rel=2e-14, abs=0.)


def test_winter_unchanged(tmp_path):
    opts = dict(Minprey=1.e3, stock=(8.,), isw_o2lim=1)
    ref = rates(cell(tmp_path, "Z4", None, BASE, **opts), "Z4")
    assert ref[1]["fprey1c"] == 0.
    assert ref[1]["fZINIn"] > 0.
    for switch in (None, 0, 1):
        assert rates(cell(tmp_path, "Z4", switch, **opts), "Z4") == ref


@BOTH
@pytest.mark.parametrize("x", ["c", "n", "p"])
def test_wrong_recipient(tmp_path, zoo, x):
    f, d = rates(cell(tmp_path, zoo, swap=x), zoo)
    budget(f, zoo)
    with pytest.raises(AssertionError, match="R1/"+x):
        check_routes(f, d, 1)


def test_missing_excess_carbon(tmp_path):
    f, d = rates(cell(tmp_path, "Z4", stock=EMPTY, food=POOR), "Z4")
    check_routes(f, d, 1)
    # Inject the legacy diagnostic, which omits the quota adjustment credited to R6.
    _, legacy = rates(cell(tmp_path, "Z4", switch=0, stock=EMPTY, food=POOR), "Z4")
    d["fZIRPc"] = legacy["fZIRPc"]
    budget(f, "Z4")
    with pytest.raises(AssertionError, match="R6/c"):
        check_routes(f, d, 1)


@BOTH
@pytest.mark.parametrize("switch", [-1, 2])
def test_invalid_switch(tmp_path, zoo, switch):
    try:
        with pytest.raises(pyfabm.FABMException, match="isw_egest_quota"):
            cell(tmp_path, zoo, switch)
    finally:
        pyfabm.get_lib(LIB).reset_error_state()
