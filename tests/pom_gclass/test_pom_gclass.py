"""Exercise both production factories and the actual box configuration fragments."""
from pathlib import Path
import subprocess

import numpy as np
import pyfabm
import pytest
import yaml

import test_dom_cnp as dom

HERE = Path(__file__).resolve().parent
DOC = HERE.parents[1] / "doc"
BUILD = HERE / "build"
LIB = str(BUILD / "gclass")
BOX = BUILD / "box"
GROUPS = range(1, 5)
PHYTO = (0.65, 0.20, 0.10, 0.05)
LAND = (0.15, 0.35, 0.25, 0.25)
STP = (0.75, 0.20, 0.03, 0.02)
POM = {f"POM_G{g}/{x}": g*v for g in GROUPS
       for x, v in zip("cnps", (7.2, .12, .004, .05))}
DAY = 86400


def test_legacy_yaml_unchanged():
    root = DOC.parent
    names = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", "0873ebf"], cwd=root, text=True
    ).splitlines()
    for name in names:
        if name.endswith((".yaml", ".yml")):
            original = subprocess.check_output(["git", "show", "0873ebf:"+name], cwd=root)
            assert (root / name).read_bytes() == original, name


def config(b=0., cnp=1):
    cfg = yaml.safe_load((DOC / "pom_gclass.yaml").read_text())["instances"]
    for g in GROUPS:
        cfg[f"hydrolysis{g}"]["parameters"].update(b=b, isw_dom_cnp=cnp)
    if not cnp:
        cfg["R3"]["parameters"]["composition"] = "c"
    return cfg


def cell(tmp_path, cfg=None, stocks=POM, temp=20, stress=1.):
    path = DOC / "pom_gclass.yaml"
    if cfg is not None:
        path = tmp_path / "fabm.yaml"
        path.write_text(yaml.safe_dump(dict(instances=cfg)))
    m = pyfabm.Model(str(path), libname=LIB)
    forcing = dict(temperature=temp, density=1025., bottom_stress=stress,
                   fractional_saturation_of_oxygen=.15,
                   downwelling_photosynthetic_radiative_flux=50.)
    for d in m.dependencies:
        if d.name in forcing:
            d.value = forcing[d.name]
    m.cell_thickness = 2.
    assert m.start(), pyfabm.getError()
    for v in m.interior_state_variables:
        v.value = stocks.get(v.name, 0.)
    return m


def fluxes(m):
    water, _, bed = m.get_sources()
    assert np.isfinite(water).all() and np.isfinite(bed).all()
    return ({v.name: f*DAY for v, f in zip(m.interior_state_variables, water)},
            {v.name: f*DAY for v, f in zip(m.bottom_state_variables, bed)})


@pytest.mark.parametrize("cnp", [None, 0, 1])
@pytest.mark.parametrize("mode", [0, 1])
def test_legacy_bytes(tmp_path, cnp, mode):
    def snapshot(lib):
        m = dom.cell(tmp_path, dom.configuration(cnp=cnp, mode=mode), lib, legacy_egestion=True)
        f, d = dom.rates(m)
        return ([(k, np.float64(v).tobytes()) for k, v in (*f.items(), *d.items())],
                m.get_vertical_movement().tobytes())

    assert snapshot(LIB) == snapshot(str(BUILD / "baseline"))


@pytest.mark.parametrize("path", sorted((DOC.parent / "testcases").glob("fabm-*-noben-*.yaml")))
def test_existing_yaml_bytes(path):
    def snapshot(lib):
        m = pyfabm.Model(str(path), libname=lib)
        dom.set_legacy_egestion(m)
        forcing = dict(longitude=-4.15, latitude=50.25, number_of_days_since_start_of_the_year=0.,
                       temperature=10., wind_speed=1., surface_downwelling_shortwave_flux=50.,
                       practical_salinity=35., pressure=10., density=1035.,
                       mole_fraction_of_carbon_dioxide_in_air=280., absorption_of_silt=.07,
                       mass_concentration_of_silt=1., bottom_stress=0., cell_thickness=1.)
        for d in m.dependencies:
            d.value = forcing[d.name]
        m.cell_thickness = 1.
        assert m.start(), pyfabm.getError()
        arrays = (*m.get_sources(), m.get_vertical_movement(), m.get_conserved_quantities())
        assert all(np.isfinite(a).all() for a in arrays)
        return [a.tobytes() for a in arrays]

    assert snapshot(LIB) == snapshot(str(BUILD / "baseline"))


@pytest.mark.parametrize("temp", [0, 10, 20, 27, 35, 40])
@pytest.mark.parametrize("cnp,b", [(1, 0.), (1, .27), (1, 1.), (0, .2)])
def test_bed_kinetics(tmp_path, temp, cnp, b):
    cfg = config(b, cnp)
    # No oxygen, DIC, inorganic N/P or alkalinity dependencies in this fixture.
    f, bed = fluxes(cell(tmp_path, cfg, temp=temp))
    assert not any(bed.values())
    rates = np.loadtxt(BOX / "bed_rates.txt")[temp].reshape(3, 3)
    for i, x in enumerate("cnps"):
        total = 0.
        for g, (k, q) in enumerate(zip((.066, .0018, .000063, 0.), (2.6, 4., 3., 1.)), 1):
            name = f"POM_G{g}/{x}"
            loss = k*q**((temp-20)/10)*POM[name]
            np.testing.assert_allclose(-f[name], loss, rtol=2e-15)
            if g < 4 and i < 3:
                np.testing.assert_allclose(-f[name]/POM[name], rates[g-1, i], rtol=2e-15)
            total += loss
        if x == "s":
            np.testing.assert_allclose(f["N5/s"], total, rtol=2e-15)
            continue
        r = b if cnp or x == "c" else 0.
        np.testing.assert_allclose(f["R1/"+x], (1-r)*total, rtol=2e-15)
        np.testing.assert_allclose(f.get("R3/"+x, 0.), r*total, rtol=2e-15)
        assert f["R2/"+x] == 0.


@pytest.mark.parametrize("k", [.01, .035, .066])
def test_override_and_nutrient_only_stock(tmp_path, k):
    cfg = config(.1)
    cfg["hydrolysis1"]["parameters"].update(k20=k, q10=2.1)
    f, _ = fluxes(cell(tmp_path, cfg, {"POM_G1/n": .7}, temp=30))
    np.testing.assert_allclose([f["POM_G1/n"], f["R1/n"], f["R3/n"]],
                               k*2.1*.7*np.array([-1., .9, .1]), rtol=2e-15)
    assert f["R1/c"] == f["R3/c"] == 0.


def test_defaults_without_opal(tmp_path):
    cfg = config(cnp=0)
    cfg["hydrolysis1"]["parameters"] = dict(gclass=1)
    for key in ("RPs", "N5s"):
        del cfg["hydrolysis1"]["coupling"][key]
    f, _ = fluxes(cell(tmp_path, cfg, {"POM_G1/c": 1., "POM_G1/n": .2}))
    assert f["R3/c"] == 0.
    assert f["R1/c"] == -f["POM_G1/c"] == pytest.approx(.066)
    assert f["R1/n"] == -f["POM_G1/n"] == pytest.approx(.2*.066)


@pytest.mark.parametrize("si", [0., 3., 15.])
def test_independent_opal(tmp_path, si):
    cfg = config()
    cfg["hydrolysis4"]["parameters"].update(si_separate=True, k_dis_si=.2,
                                            q10_si=1.5, Tref_si=15., si_sat=10.)
    f, _ = fluxes(cell(tmp_path, cfg, {"N5/s": si, "POM_G4/s": 2., "POM_G4/c": 9.}, 25))
    assert f["POM_G4/c"] == 0.
    assert -f["POM_G4/s"] == f["N5/s"] == pytest.approx(.6*max(0., 1-si/10))


def ecosystem():
    cfg = dom.configuration(["P1", "Z4", "Z5", "B1"])
    cfg.update(config(.2))
    cfg["B1"]["parameters"].update(nRP=0, rR3=0.)
    del cfg["B1"]["parameters"]["sRP1R1"], cfg["B1"]["coupling"]["RP1"]
    for z in ("Z4", "Z5"):
        cfg[z]["coupling"]["prey1"] = "POM_G1"
    cfg["Z4"]["coupling"]["RP"] = "R8"
    cfg["Z5"]["coupling"].update(RP="R4", RPs="R6/s")
    return cfg


def inventory(m, values):
    # Include DIC and fixed-quota Z4 using the independent DOM test ledger.
    x = dict(zip((v.name for v in m.interior_state_variables), values))
    return dom.budget(m, values) + np.array([
        sum(x[f"POM_G{g}/{e}"] for g in GROUPS) for e in "cnp"])


def test_sealed_community(tmp_path):
    m = cell(tmp_path, ecosystem(), {**dom.STOCK, **POM, "POM_G1/c": 100.})
    x = m.interior_state.copy()
    initial = inventory(m, x)
    for _ in range(100):
        f, bed = fluxes(m)
        assert not any(bed.values())
        daily = np.array(list(f.values()))
        assert np.all(abs(inventory(m, daily)) <= 32*np.finfo(float).eps*inventory(m, abs(daily)))
        x += .001*daily
        assert x.min() >= 0.
        m.interior_state = x
    np.testing.assert_allclose(inventory(m, x), initial, rtol=4e-15)


def check_routing(tmp_path, cfg, shares):
    # Compare to the identical ecosystem writing into actual legacy pools.
    legacy = dom.configuration([])
    control = cfg.copy()
    for r in ("R4", "R6", "R8"):
        control[r] = legacy[r]
        control[r]["parameters"]["c0"] = 0.
    stocks = {**dom.STOCK, **POM, "POM_G1/c": 100.}
    unrouted, _ = fluxes(cell(tmp_path, control, stocks))
    routed, _ = fluxes(cell(tmp_path, cfg, stocks))
    for x in "cnps":
        incoming = sum(unrouted.get(r+"/"+x, 0.) for r in ("R4", "R6", "R8"))
        assert incoming > 0.
        keys = [f"POM_G{g}/{x}" for g in GROUPS]
        delta = [routed[k]-unrouted[k] for k in keys]
        # The source is recovered by differencing two net rates (including grazing).
        gross = sum(abs(routed[k])+abs(unrouted[k]) for k in keys)
        tol = 8*np.finfo(float).eps*gross
        np.testing.assert_allclose(delta, incoming*np.array(shares), rtol=0., atol=tol)
        np.testing.assert_allclose(sum(delta), incoming, rtol=0., atol=tol)
    assert not any(k.startswith(("R4/", "R6/", "R8/")) for k in routed)


@pytest.mark.parametrize("shares", [PHYTO, LAND, STP])
def test_router(tmp_path, shares):
    cfg = ecosystem()
    for r in ("R4", "R6", "R8"):
        for g, v in enumerate(shares, 1):
            cfg[r]["parameters"][f"f_G{g}"] = v
    check_routing(tmp_path, cfg, shares)


def test_multiple_writers_one_router(tmp_path):
    cfg = ecosystem()
    for z in ("Z4", "Z5"):
        cfg[z]["coupling"]["RP"] = "R6"
    del cfg["Z5"]["coupling"]["RPs"]
    cfg["R6"]["parameters"] = dict(composition="cnps")
    check_routing(tmp_path, cfg, PHYTO)


def test_box_example_and_deposition(tmp_path):
    m = cell(tmp_path, stress=0.)
    water, bed = fluxes(m)
    sealed, _ = fluxes(cell(tmp_path))
    w = dict(zip((v.name for v in m.interior_state_variables), m.get_vertical_movement()*DAY))
    for g, rm in enumerate([5., 2., 1., .5], 1):
        for x in "cnps":
            key = f"POM_G{g}/{x}"
            assert w[key] == pytest.approx(-rm)
            amount = bed[f"Q_G{g}/{x}"]
            assert amount == pytest.approx(rm*POM[key])
            assert amount == pytest.approx(2*(sealed[key]-water[key]))


def test_direct_phyto_deposition(tmp_path):
    cfg = dom.configuration(["P1"])
    cfg.update(config())
    for section, values in yaml.safe_load((DOC / "pom_gclass_phyto.yaml").read_text()).items():
        cfg["P1"][section].update(values)
    cfg["P1"]["parameters"].update(rm=3., use_Si=True, qsc=.0118, chs=1.)
    cfg["P1"]["coupling"]["N5s"] = "N5/s"
    stocks = {**dom.STOCK, "P1/s": .3, "N5/s": 5.}
    f, bed = fluxes(cell(tmp_path, cfg, stocks, stress=0.))
    sealed, _ = fluxes(cell(tmp_path, cfg, stocks))
    for x in "cnps":
        key = "P1/"+x
        deposited = [bed[f"Q_G{g}/{x}"] for g in GROUPS]
        np.testing.assert_allclose(deposited, 3*stocks[key]*np.array(PHYTO), rtol=2e-15)
        assert sum(deposited) == pytest.approx(2*(sealed[key]-f[key]))


@pytest.mark.parametrize("model,params,match", [
    ("hydrolysis1", dict(gclass=0), "gclass"),
    ("hydrolysis1", dict(k_oxidation=.001), "oxidation"),
    ("hydrolysis4", dict(k20=.001), "inert"),
    ("hydrolysis2", dict(k20=-.01), "k20"),
    ("hydrolysis2", dict(q10=0.), "q10"),
    ("hydrolysis1", dict(b=1.1), "b must"),
    ("hydrolysis1", dict(b="NaN"), "b must"),
    ("hydrolysis1", dict(si_separate=True, q10_si=0.), "opal"),
    ("R6", dict(f_G1=.6), "fractions"),
    ("R8", dict(f_G2=-.1, f_G1=.95), "fractions"),
    ("R4", dict(f_G1="NaN"), "fractions"),
])
def test_rejected_parameters(tmp_path, model, params, match):
    cfg = config()
    cfg[model]["parameters"].update(params)
    try:
        with pytest.raises(pyfabm.FABMException, match=match):
            cell(tmp_path, cfg)
    finally:
        pyfabm.get_lib(LIB).reset_error_state()


@pytest.mark.parametrize("fault", ["N5s", "R3p", "duplicate", "alias", "collector"])
def test_bad_receiver(tmp_path, fault):
    cfg = config()
    if fault == "N5s":
        del cfg["hydrolysis1"]["coupling"]["N5s"]
    elif fault == "R3p":
        cfg["R3"]["parameters"]["composition"] = "cn"
    elif fault == "alias":
        cfg["hydrolysis1"]["coupling"]["R3"] = "R1"
        fault = "duplicate"
    elif fault == "collector":
        cfg["hydrolysis1"]["coupling"]["RP"] = "R6"
        fault = "prognostic"
    else:
        cfg["R6"]["coupling"]["G2"] = "POM_G1"
    try:
        with pytest.raises(pyfabm.FABMException, match=fault):
            cell(tmp_path, cfg)
    finally:
        pyfabm.get_lib(LIB).reset_error_state()


def test_swapped_class_fault(tmp_path):
    cfg = ecosystem()
    cfg["R6"]["coupling"].update(G1="POM_G2", G2="POM_G1")
    with pytest.raises(AssertionError, match="Not equal"):
        check_routing(tmp_path, cfg, PHYTO)


def test_swapped_bed_fault(tmp_path):
    broken = tmp_path / "wrong.nml"
    broken.write_text((DOC / "pom_gclass.nml").read_text().replace("'OMm'", "'OMs'"))
    run = subprocess.run([BOX / "bed_reference", broken], capture_output=True, text=True)
    assert run.returncode and "one-to-one" in run.stdout + run.stderr
