"""Sealed water tests. Use real ERSEM CNP pools and passive inorganic tracers."""

from pathlib import Path

import numpy as np
import pyfabm
import pytest
import yaml

BUILD = Path(__file__).resolve().parent / "build"
BASE = str(BUILD / "baseline")
LIB = str(BUILD / "cnp")
DAY = 86400
M = 12.011
EXUD = dict(n=1/(21.6*M), p=1/(300*M))
PRODUCT = {"R2": dict(n=19/(209*M), p=1/(209*M)),
           "R3": dict(n=45/(759*M), p=1/(759*M))}
POOLS = {"R1": (50, 0.9, 0.09), "R2": (40, 0.21, 0.034), "R3": (20, 0.17, 0.006),
         "R4": (10, 0.15, 0.02), "R6": (12, 0.08, 0.014), "R8": (19, 0.16, 0.009),
         "P1": (100, 0.9, 0.06), "B1": (10, 0.12, 0.02),
         "Z4": (10,), "Z5": (8, 0.134, 0.008)}
STOCK = {f"{pool}/{x}": v for pool, values in POOLS.items() for x, v in zip("cnp", values)}
STOCK.update({"N4n/c": 2, "N3n/c": 3, "N1p/c": 1, "O2o/c": 6, "O3c/c": 2000,
              "TA/c": 2300, "P1/Chl": 2})
DECAY = ("R4_decay", "R6_decay", "R8_decay")
ALL = ("B1", "P1", "Z4", "Z5", *DECAY)
LAWS = pytest.mark.parametrize("mask,mode", [(0, 0), (15, 0), (0, 1), (15, 1)])


def configuration(active=ALL, cnp=1, mask=0, mode=0, docdyn=True, split=0.25,
                  denit=False, **overrides):
    instances = {name: dict(model="tracer") for name in "N1p N3n N4n O2o O3c TA N6".split()}
    for r in ("R1", "R2", "R3", "R4", "R6", "R8"):
        comp = "cnps" if r in ("R6", "R8") else "cnp"
        if not cnp and r in PRODUCT:
            comp = "c"
        instances[r] = dict(model="ersem/pelagic_base", parameters=dict(composition=comp, c0=0.0033))

    for name in active:
        links = {key: key+"/c" for key in ("N1p", "N4n", "O2o", "O3c")}
        links["alkalinity_expressed_as_mole_equivalent"] = "TA/c"
        for r in ("R1", "R2", "R3"):
            if r == "R3" and name not in ("B1", *DECAY):
                continue
            for x in instances[r]["parameters"]["composition"]:
                links[r+x] = r+"/"+x
        if name == "B1":
            kind = "bacteria_docdyn"
            params = dict(iswBlim=2, q10=2., chdo=0.3, chn=0.5, chp=0.1, sd=0.05,
                          sum=2.2, pu=0.6, puo=0.2, srs=0.1, qpc=0.002, qnc=0.016,
                          ur_O2=0.09, sR1N1=0., sR1N4=0., fsink=0., c0=0., rR2=0.4,
                          rR3=0.3, frR3=0.01, o2law_mask=mask, isw_ledger=1,
                          nRP=1, sRP1R1=0. if mode else 0.08, isw_dom_proc=mode)
            links["RP1"] = "R4"
            if mode:
                params.update(k_L=0.3, k_SL=0.05, k_R=0.025, sR1=0., alpha_SL=0.4)
            if denit:
                params.update(denit=1, DeniX=0.35, reoX=0.05, omonX=1.25, omroX=0.5, chN3o=2700.)
                links.update(N3n="N3n/c", N6="N6/c")
        elif name in DECAY:
            kind = "pom_decay"
            params = dict(k_autolysis=0.15, k_oxidation=0.01)
            for x in "cnp":
                links["RP"+x] = name[:2]+"/"+x
        elif name == "P1":
            kind = "primary_producer"
            params = dict(docdyn=docdyn, sum=2.5, q10=2., srs=0.0373, pu_ea=0.14, pu_ra=0.3,
                          qnlc=0.0042, qplc=0.00015, xqcp=1., xqcn=1., xqn=1.075, xqp=2.,
                          qun3=0.01, qun4=0.01, qurp=0.00037, sdo=0.05, alpha=6.33, beta=0.08,
                          phim=0.0218, Limnut=1, uB1c_O2=0.0833, urB1_O2=0.0833, esni=0.7,
                          ndeposition=0)
            params["exc_R1" if docdyn else "R1R2"] = split
            links.update(N3n="N3n/c", RP="R6")
        else:
            params = dict(q10=2., minfood=12., chuc=32., sum=0.4, pu=0.5, pu_ea=0.5,
                          pe_R1=0.5, srs=0.02, sd=0.05, sdo=0.25, chro=7.81, R1R2=split,
                          qnc=0.0126, qpc=0.000786, urB1_O2=0.0833, gutdiss=0.5, c0=0.0033,
                          xR1n=1., xR1p=1.2, nprey=1, suprey1=1.)
            links.update(RP="R6", prey1="R4")
            if name == "Z4":
                kind = "mesozooplankton"
                params.update(pu_eaR=0.9, Minprey=0., repw=0.0025, mort=0.0025)
            else:
                kind = "microzooplankton"
                params.update(stempn=0.5, stempp=0.5)
        if cnp is not None:
            params["isw_dom_cnp"] = cnp
        params.update(overrides.get(name, {}))
        instances[name] = dict(model="ersem/"+kind, parameters=params, coupling=links)
    return instances


def cell(tmp_path, instances, lib=LIB, light=50, stocks=None):
    path = tmp_path / "fabm.yaml"
    path.write_text(yaml.safe_dump(dict(instances=instances)))
    model = pyfabm.Model(str(path), libname=lib)
    forcing = dict(temperature=20, fractional_saturation_of_oxygen=0.15,
                   downwelling_photosynthetic_radiative_flux=light)
    for dep in model.dependencies:
        if dep.name in forcing:
            dep.value = forcing[dep.name]
    for d in model.diagnostic_variables:
        if d.name.split("/")[0] in ALL:
            d.save = True
    model.cell_thickness = 1.
    assert model.start(), pyfabm.getError()
    initial = {**STOCK, **(stocks or {})}
    for v in model.interior_state_variables:
        v.value = initial.get(v.name, 0.)
    return model


def rates(model):
    src = model.get_sources()[0]
    flux = {v.name: s for v, s in zip(model.interior_state_variables, src)}
    diag = {v.name: float(v.value) for v in model.diagnostic_variables if v.name.split("/")[0] in ALL}
    assert np.isfinite(src).all() and np.isfinite(list(diag.values())).all()
    return flux, diag


def budget(model, values):
    """C in mg including DIC, N and P in mmol including fixed-quota Z4."""
    x = dict(zip((v.name for v in model.interior_state_variables), values))
    z = x.get("Z4/c", 0.)
    return np.array([
        sum(x.get(r+"/c", 0.) for r in POOLS) + M*x["O3c/c"],
        sum(x.get(r+"/n", 0.) for r in POOLS) + x["N4n/c"] + x["N3n/c"] + z*0.0126,
        sum(x.get(r+"/p", 0.) for r in POOLS) + x["N1p/c"] + z*0.000786,
    ])


def evaluate(model):
    flux, diag = rates(model)
    daily = np.array(list(flux.values())) * DAY
    residual = budget(model, daily)
    scale = budget(model, abs(daily))
    assert np.all(abs(residual) <= 16*np.finfo(float).eps*scale), (residual, scale)
    return dict(zip(flux, daily)), diag


@LAWS
@pytest.mark.parametrize("docdyn,split", [(True, 0.), (True, 0.25), (True, 1.), (False, 0.3)])
@pytest.mark.parametrize("light", [0, 50])
def test_legacy_bytes(tmp_path, mask, mode, docdyn, split, light):
    def snapshot(lib, cnp):
        cfg = configuration(cnp=cnp, mask=mask, mode=mode, docdyn=docdyn, split=split,
                            denit=mask == mode == 0)
        f, d = rates(cell(tmp_path, cfg, lib, light))
        return [(k, np.float64(v).tobytes()) for k, v in (*f.items(), *d.items())]

    reference = snapshot(BASE, None)
    assert snapshot(LIB, None) == reference
    assert snapshot(LIB, 0) == reference


@LAWS
@pytest.mark.parametrize("docdyn", [True, False])
def test_sealed(tmp_path, mask, mode, docdyn):
    model = cell(tmp_path, configuration(mask=mask, mode=mode, docdyn=docdyn))
    x = model.interior_state.copy()
    initial = budget(model, x)
    dt = 0.001
    for _ in range(100):
        f, _ = evaluate(model)
        x += dt*np.array(list(f.values()))
        assert x.min() >= 0
        model.interior_state = x
    np.testing.assert_allclose(budget(model, x), initial, rtol=5e-15, atol=0)


def check_uptake(f, d, stocks):
    for r in ("R1", "R2", "R3"):
        c = stocks[r+"/c"]
        k = d[f"B1/f{r}B1c"]/c if c else 0.
        for x in "np":
            uptake = k*stocks[r+"/"+x]
            assert d[f"B1/f{r}B1{x}"] == pytest.approx(uptake, rel=1e-13, abs=1e-16)
            assert f[r+"/"+x] == pytest.approx(d[f"B1/fB1{r}{x}"]-uptake, abs=1e-15)


@LAWS
@pytest.mark.parametrize("substrate", ["R1", "R2", "R3", "mixed", "empty", "inert"])
def test_uptake(tmp_path, mask, mode, substrate):
    opts = dict(sRP1R1=0., frR3=0., sd=0., srs=0.)
    if substrate == "inert":
        opts["k_R" if mode else "rR3"] = 0.
    stocks = {**STOCK, "B1/n": 0.16}
    if substrate not in ("mixed", "inert"):
        for r in ("R1", "R2", "R3"):
            if r != substrate:
                for x in "cnp":
                    stocks[r+"/"+x] = 0.
    cfg = configuration(["B1"], mask=mask, mode=mode, B1=opts)
    f, d = evaluate(cell(tmp_path, cfg, stocks=stocks))
    check_uptake(f, d, stocks)
    for r in ("R1", "R2", "R3"):
        active = stocks[r+"/c"] > 0 and (substrate != "inert" or r != "R3")
        for x in "cnp":
            if active:
                assert f[r+"/"+x] < 0
            else:
                assert f[r+"/"+x] == 0


@LAWS
@pytest.mark.parametrize("alpha", [0., 0.35, 1.])
@pytest.mark.parametrize("carbon_only", [False, True])
def test_product_and_overflow(tmp_path, mask, mode, alpha, carbon_only):
    opts = dict(alpha_SL=alpha)
    if carbon_only:
        opts.update(overflow_qn=0., overflow_qp=0.)
    cfg = configuration(["B1"], mask=mask, mode=mode, B1=opts)
    f, d = evaluate(cell(tmp_path, cfg))
    check_uptake(f, d, STOCK)
    # Rest respiration is excluded from the persistent yield.
    et = 1 if mask else 1-2**-4
    rest = et*(2/3 if mask else 1)
    product = 0.01*(d["B1/fB1O3c"]-rest)
    assert product > 0
    assert d["B1/overflow_c"] == pytest.approx(2.5)
    assert d["B1/fB1R1c"] == pytest.approx(0.5*et + (et-rest))
    if not mode:
        assert d["B1/fRPB1n"] > 0 and d["B1/fRPB1p"] > 0
    for r, fraction in (("R2", alpha), ("R3", 1-alpha)):
        assert d[f"B1/fB1{r}c"] == pytest.approx(product*fraction + (2.5 if r == "R2" else 0))
        for x in "np":
            overflow = 0 if carbon_only else 2.5*EXUD[x]
            assert d["B1/overflow_"+x] == pytest.approx(overflow)
            release = product*fraction*PRODUCT[r][x] + (overflow if r == "R2" else 0)
            assert d[f"B1/fB1{r}{x}"] == pytest.approx(release, abs=1e-15)
            assert d["B1/fB1R1"+x] == pytest.approx(d["B1/fB1R1c"]*STOCK["B1/"+x]/10)


@LAWS
def test_partition_default_and_r1_mineralization(tmp_path, mask, mode):
    cfg = configuration(["B1"], mask=mask, mode=mode)
    params = cfg["B1"]["parameters"]
    params.pop("alpha_SL", None)
    ref, d = evaluate(cell(tmp_path, cfg))
    assert d["B1/fB1R3c"] > 0
    assert d["B1/fB1R2c"]-d["B1/overflow_c"] == pytest.approx(d["B1/fB1R3c"])
    params.update(sR1N1=0.02, sR1N4=0.03)
    f, _ = evaluate(cell(tmp_path, cfg))
    for x, k, target in (("n", 0.03, "N4n/c"), ("p", 0.02, "N1p/c")):
        loss = k*STOCK["R1/"+x]
        assert f["R1/"+x] == pytest.approx(ref["R1/"+x]-loss)
        assert f[target] == pytest.approx(ref[target]+loss)
        for pool in ("B1", "R2", "R3"):
            assert f[pool+"/"+x] == ref[pool+"/"+x]


def test_denitrifying_5a(tmp_path):
    # The existing denitrification sink is outside the sealed organic N budget.
    cfg = configuration(["B1"], denit=True)
    model = cell(tmp_path, cfg)
    src, d = rates(model)
    f = {k: v*DAY for k, v in src.items()}
    check_uptake(f, d, STOCK)
    assert d["B1/fdenit"] > 0
    np.testing.assert_allclose(budget(model, list(f.values())), [0, -d["B1/fdenit"], 0],
                               atol=1e-14, rtol=1e-14)


@LAWS
def test_scarce_b1(tmp_path, mask, mode):
    cfg = configuration(["B1"], mask=mask, mode=mode, B1=dict(alpha_SL=0.5))
    stocks = {"B1/n": 1.e-7, "B1/p": 0.}
    _, d = evaluate(cell(tmp_path, cfg, stocks=stocks))
    assert d["B1/overflow_c"] > 0
    assert d["B1/overflow_n"] == d["B1/overflow_p"] == 0
    assert d["B1/fB1R2p"] == d["B1/fB1R3p"] == 0
    assert d["B1/fB1R2n"] + d["B1/fB1R3n"] == pytest.approx(stocks["B1/n"]-d["B1/fB1R1n"])
    assert d["B1/fB1R2n"]/d["B1/fB1R3n"] == pytest.approx(PRODUCT["R2"]["n"]/PRODUCT["R3"]["n"])


@LAWS
def test_empty_biomass_low_oxygen(tmp_path, mask, mode):
    cfg = configuration(["B1"], mask=mask, mode=mode)
    stocks = {"B1/c": 0., "B1/n": 0., "B1/p": 0., "O2o/c": 1.e-12}
    _, d = evaluate(cell(tmp_path, cfg, stocks=stocks))
    for r in PRODUCT:
        for x in "np":
            assert d[f"B1/fB1{r}{x}"] == 0


@pytest.mark.parametrize("mask", [0, 15])
def test_zero_cap(tmp_path, mask):
    cfg = configuration(["B1"], mask=mask, B1=dict(sR1=0.))
    f, d = evaluate(cell(tmp_path, cfg))
    for x in "cnp":
        assert f["R4/"+x] == 0
        for r in ("R1", "R2", "R3", "RP"):
            assert d[f"B1/f{r}B1{x}"] == 0


def check_decay(f, donors, aut, ox, fractions):
    factor = (1-2**-4)*6/11
    for x, inorganic in zip("cnp", ("O3c/c", "N4n/c", "N1p/c")):
        total = 0.
        for donor in donors:
            name = donor[:2]+"/"+x
            total += STOCK[name]
            assert f[name] == pytest.approx(-(aut+ox)*factor*STOCK[name])
        for r, fraction in zip(("R1", "R2", "R3"), fractions):
            assert f[r+"/"+x] == pytest.approx(aut*factor*total*fraction, rel=1e-14, abs=1e-16)
        assert f[inorganic] == pytest.approx(ox*factor*total/(M if x == "c" else 1))
    assert f["TA/c"] == pytest.approx(f["N4n/c"]-f["N1p/c"])


@pytest.mark.parametrize("donors", [[name] for name in DECAY]+[DECAY])
@pytest.mark.parametrize("aut,ox", [(0.15, 0.), (0., 0.01), (0.15, 0.01)])
def test_decay(tmp_path, donors, aut, ox):
    cfg = configuration(donors)
    split = (0.65, 0.25, 0.10)
    for name in donors:
        params = cfg[name]["parameters"]
        params.update(k_autolysis=aut, k_oxidation=ox)
        if donors == DECAY:
            split = (0.2, 0.3, 0.5)
            params.update(f_G1=0.2, f_G2=0.3, f_G3=0.5)
    f, _ = evaluate(cell(tmp_path, cfg))
    check_decay(f, donors, aut, ox, split)


@pytest.mark.parametrize("name", ["Z4", "Z5"])
@pytest.mark.parametrize("split", [0., 0.5, 1.])
def test_grazer(tmp_path, name, split):
    cfg = configuration([name], split=split)
    f, _ = evaluate(cell(tmp_path, cfg))
    ref, _ = evaluate(cell(tmp_path, configuration([name], split=1., cnp=None), BASE))
    for x in "cnp":
        total = ref["R1/"+x]
        assert total > 0
        assert f["R1/"+x] == pytest.approx(split*total)
        assert f["R2/"+x] == pytest.approx((1-split)*total)


@pytest.mark.parametrize("docdyn", [True, False])
@pytest.mark.parametrize("split", [0., 0.35, 1.])
def test_exudate_split(tmp_path, docdyn, split):
    # HEAD with dynamic all-R2 excretion isolates dissolved lysis and gross excretion.
    ref, _ = evaluate(cell(tmp_path, configuration(["P1"], cnp=None, split=0.), BASE))
    assert ref["R2/c"] > 0 and ref["R1/c"] > 0
    cfg = configuration(["P1"], docdyn=docdyn, split=split)
    f, d = evaluate(cell(tmp_path, cfg))
    for x in "np":
        request = ref["R2/c"]*EXUD[x]
        assert d["P1/exud_cut_"+x] == 0
        assert f["P1/"+x] == pytest.approx(ref["P1/"+x]-request)
        assert f["R6/"+x] == ref["R6/"+x]
        assert ref["R1/"+x] > 0
        r1 = (1 if docdyn else split)*ref["R1/"+x] + split*request
        r2 = (1-split)*(request + (0 if docdyn else ref["R1/"+x]))
        for r, expected in (("R1", r1), ("R2", r2)):
            assert f[r+"/"+x] == pytest.approx(expected, rel=1e-13, abs=1e-16)
            assert d["P1/fPI"+r+x] == pytest.approx(expected, rel=1e-13, abs=1e-16)

    cfg["P1"]["parameters"].update(exud_qn=0., exud_qp=0.)
    sens, _ = evaluate(cell(tmp_path, cfg))
    for x in "np":
        assert sens["P1/"+x] == ref["P1/"+x]
        assert sens["R2/"+x] == pytest.approx((0 if docdyn else 1-split)*ref["R1/"+x])
    for r in ("P1", "R1", "R2", "R6", "O3c"):
        assert sens[r+"/c"] == f[r+"/c"]


@pytest.mark.parametrize("x,floor", [("n", 0.42), ("p", 0.015)])
@pytest.mark.parametrize("surplus", [0., 0.0001])
def test_quota_floor(tmp_path, x, floor, surplus):
    # Background sustains production but cannot be spent on exudate.
    cfg = configuration(["P1"], split=0., P1=dict(sdo=0., srs=0., c0=1., beta=0.))
    f, d = evaluate(cell(tmp_path, cfg, stocks={"P1/"+x: floor+surplus}))
    assert f["R1/"+x] == 0
    assert f["R2/"+x] == pytest.approx(surplus, abs=1.e-15)
    assert d["P1/exud_cut_"+x] > 0
    assert f["R2/"+x]+d["P1/exud_cut_"+x] == pytest.approx(f["R2/c"]*EXUD[x])


def test_dark_lysis(tmp_path):
    cfg = configuration(["P1"], split=0.5)
    f, _ = evaluate(cell(tmp_path, cfg, light=0))
    for x in "cnp":
        assert f["R2/"+x] == 0 and f["R1/"+x] > 0


@pytest.mark.parametrize("name,key", [
    ("B1", "R3n"), ("P1", "R2p"), ("Z4", "R2n"), ("Z5", "R2p"),
    *(("R4_decay", k) for k in ("RPn", "RPp", "N1p", "N4n", "R1n", "R1p", "R2n", "R3p")),
])
def test_missing_links(tmp_path, name, key):
    cfg = configuration([name])
    del cfg[name]["coupling"][key]
    try:
        with pytest.raises(pyfabm.FABMException, match=key):
            cell(tmp_path, cfg)
    finally:
        pyfabm.get_lib(LIB).reset_error_state()


@pytest.mark.parametrize("name,params,message", [
    ("B1", dict(isw_dom_cnp=2), "isw_dom_cnp"),
    ("B1", dict(alpha_SL=1.1), "alpha_SL"),
    ("B1", dict(overflow_qn=-1.), "overflow"),
    ("R4_decay", dict(f_G1=-0.1, f_G2=1.), "fractions"),
    ("R6_decay", dict(f_G2=0.2), "fractions"),
    ("P1", dict(exud_qp=-1.), "exud"),
    ("P1", dict(exud_qn="NaN"), "exud"),
    ("Z4", dict(R1R2=1.1), "R1R2"),
    ("Z5", dict(R1R2=-0.1), "R1R2"),
])
def test_bad_parameters(tmp_path, name, params, message):
    try:
        with pytest.raises(pyfabm.FABMException, match=message):
            cfg = configuration([name], cnp=0 if "isw_dom_cnp" in params else 1, **{name: params})
            cell(tmp_path, cfg)
    finally:
        pyfabm.get_lib(LIB).reset_error_state()


@pytest.mark.parametrize("name,x", [("B1", "n"), ("R6_decay", "p"), ("P1", "n")])
def test_fault_injection(tmp_path, name, x):
    """Wrong links still conserve total mass. The independent class checks must fail."""
    cfg = configuration([name], split=0.)
    links = cfg[name]["coupling"]
    a, b = ("R1"+x, "R2"+x) if name == "P1" else ("R2"+x, "R3"+x)
    links[a], links[b] = links[b], links[a]
    f, d = evaluate(cell(tmp_path, cfg))
    with pytest.raises(AssertionError):
        if name == "B1":
            check_uptake(f, d, STOCK)
        elif name == "P1":
            assert f["R2/n"] == pytest.approx(f["R2/c"]*EXUD["n"])
        else:
            check_decay(f, [name], 0.15, 0.01, (0.65, 0.25, 0.10))
