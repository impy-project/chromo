import importlib
import os
import socket
import subprocess
import sys
import threading
import time
import zipfile

import numpy as np
import pytest
from numpy.testing import assert_equal
from particle import literals as lp
from pytest import approx

from chromo import util


def test_select_mothers():
    mask = np.array([False, True, False])
    assert util.select_mothers(mask, None) is None

    mothers = np.array([[-1, -1], [0, 1], [1, -1]])
    par = util.select_mothers(mask, mothers)
    assert_equal(par, [[-1, -1]])

    mask = np.array([False, True, True])
    mothers = np.array([[-1, -1], [0, 1], [1, -1]])
    par = util.select_mothers(mask, mothers)
    assert_equal(par, [[-1, -1], [0, -1]])


def test_tolerant_string_match():
    assert util.tolerant_string_match("123", "abc1 s2.d34")
    assert not util.tolerant_string_match("123", "321")
    assert not util.tolerant_string_match("123", "3123")
    assert not util.tolerant_string_match("123", "124")


def test_Nuclei():
    photon = lp.photon.pdgid
    proton = lp.proton.pdgid
    carbon = util.name2pdg("C")
    lead = util.name2pdg("Pb")

    a = util.Nuclei()
    assert photon not in a
    assert proton in a
    assert carbon in a
    assert lead in a
    assert repr(a) == "Nuclei(a_min=1, a_max=1000, z_min=0, z_max=1000)"

    b = {photon} | a
    assert photon in b
    assert proton in b
    assert carbon in b
    assert lead in b
    assert repr(b) == "Nuclei(a_min=1, a_max=1000, z_min=0, z_max=1000) | {<PDGID: 22>}"

    c = a | {photon}
    assert photon in c
    assert proton in c
    assert carbon in c
    assert lead in c
    assert repr(c) == "Nuclei(a_min=1, a_max=1000, z_min=0, z_max=1000) | {<PDGID: 22>}"

    d = util.Nuclei(a_max=20)
    assert photon not in d
    assert proton in d
    assert carbon in d
    assert lead not in d
    assert repr(d) == "Nuclei(a_min=1, a_max=20, z_min=0, z_max=1000)"


def test_ecm_elab_conversion():
    elab = 2.1
    m1 = 1.1
    m2 = 0.5
    ecm = util.elab2ecm(elab, m1, m2)
    elab2 = util.ecm2elab(ecm, m1, m2)
    assert elab2 == approx(elab)


def test_momentum_energy_conversion():
    p = 2.1
    m = 1.1
    en = util.momentum2energy(p, m)
    p2 = util.energy2momentum(en, m)
    assert p == approx(p2)


def test_is_real_nucleus():
    proton = 2212
    neutron = 2112

    assert not util.is_real_nucleus(proton)
    assert not util.is_real_nucleus(neutron)

    proton2 = util.AZ2pdg(1, 1)
    neutron2 = util.AZ2pdg(1, 0)

    assert not util.is_real_nucleus(proton2)
    assert not util.is_real_nucleus(neutron2)

    deuterium = util.AZ2pdg(2, 1)

    assert util.is_real_nucleus(deuterium)

    mix = util.CompositeTarget([("p", 0.5), ("He", 0.5)])

    assert util.is_real_nucleus(mix)


def test_cached_data_dir_uses_lock(tmp_path, monkeypatch):
    model_name = "TestModel"
    version = "001"
    zip_name = f"{model_name}_v{version}.zip"
    url = f"https://example.invalid/{zip_name}"

    fake_pkg = tmp_path / "pkg" / "chromo"
    fake_pkg.mkdir(parents=True)
    monkeypatch.setattr(util, "__file__", str(fake_pkg / "util.py"))
    monkeypatch.setenv("HOME", str(tmp_path / "home"))

    cache_dir = tmp_path / "home" / ".cache" / "chromo"
    cache_dir.mkdir(parents=True)
    with zipfile.ZipFile(cache_dir / zip_name, "w") as zf:
        zf.writestr(f"{model_name}/xmldoc/MainProgramSettings.xml", "<xml/>")

    start = threading.Barrier(2)
    extract_calls = []
    real_extract = util._extract_zip

    def wrapped_extract(*args, **kwargs):
        extract_calls.append(time.monotonic())
        time.sleep(0.2)
        return real_extract(*args, **kwargs)

    monkeypatch.setattr(util, "_extract_zip", wrapped_extract)

    results = []
    errors = []

    def worker():
        try:
            start.wait(timeout=5)
            results.append(util._cached_data_dir(url))
        except Exception as exc:  # pragma: no cover
            errors.append(exc)

    t1 = threading.Thread(target=worker)
    t2 = threading.Thread(target=worker)
    t1.start()
    t2.start()
    t1.join(timeout=10)
    t2.join(timeout=10)

    assert not t1.is_alive()
    assert not t2.is_alive()
    assert not errors
    assert len(results) == 2
    assert len(set(results)) == 1
    assert len(extract_calls) == 1


def test_cached_data_dir_skips_lock_when_complete(tmp_path, monkeypatch):
    fake_pkg = tmp_path / "chromo"
    data = fake_pkg / "iamdata" / "TestModel"
    data.mkdir(parents=True)
    (data / "TestModel_v001").touch()
    (fake_pkg / "iamdata" / ".TestModel.lock").touch()
    monkeypatch.setattr(util, "__file__", str(fake_pkg / "util.py"))
    url = "https://example.invalid/TestModel_v001.zip"
    assert util._cached_data_dir(url) == f"{data}/"


@pytest.mark.parametrize("same_host", [True, False])
def test_cache_lock_of_dead_process(tmp_path, same_host):
    host = socket.gethostname() if same_host else "other-node"
    dead = subprocess.Popen([sys.executable, "-c", ""])
    dead.wait()
    lock = tmp_path / "lock"
    lock.write_text(f"{dead.pid} {host}")
    if same_host:
        with util._cache_lock(lock, timeout=1):
            assert lock.read_text() == f"{os.getpid()} {host}"
        assert not lock.exists()
    else:
        with pytest.raises(OSError, match="other-node"):
            with util._cache_lock(lock, timeout=0.3):
                pass
        assert lock.exists()


def test_fortran_chars():
    ref = np.zeros((), dtype="S8")
    assert util.fortran_chars(ref, "abc") == "abc     "
    with pytest.raises(ValueError, match="8 characters"):
        util.fortran_chars(ref, "abcdefghi")


def test_find_models_photon_on_nucleus():
    models = util.find_models(22, "O16")
    names = {m.pyname for m in models}
    assert "DpmjetIII307" in names
    assert "DpmjetIII19" in names
    # QGSJet is hadron-only and must not show up for photon projectiles
    assert "QGSJetIII" not in names
    # the same as a name lookup and only_names
    assert util.find_models("gamma", "Fe56") == models
    assert util.find_models(22, "Fe56", only_names=True) == [
        m.__name__ for m in util.find_models(22, "Fe56")
    ]


def test_find_models_photon_on_nucleon():
    # DPMJET 3.0-7 refuses photons on nucleon targets even though the
    # photon is in its projectile list
    for target in ("p", "n"):
        names = util.find_models(22, target, only_names=True)
        assert "DpmjetIII307" not in names
        assert "DpmjetIII19" in names


def test_find_models_hadron():
    models = util.find_models(2212, "Fe56")
    assert util.find_models("proton", "Fe56") == models
    names = {m.pyname for m in models}
    assert "DpmjetIII307" in names
    assert "QGSJetIII" in names


def test_find_models_composite_and_tuple():
    from chromo.util import CompositeTarget

    air = CompositeTarget([("N", 2 * 0.78), ("O", 2 * 0.21)])
    assert "DpmjetIII307" in {m.pyname for m in util.find_models(22, air)}
    # a composite with a nucleon component must not match for photons
    water = CompositeTarget([("H1", 2), ("O16", 1)])
    assert "DpmjetIII307" not in {m.pyname for m in util.find_models(22, water)}
    # (A, Z) tuple specification
    assert "DpmjetIII307" in {
        m.pyname for m in util.find_models(22, util.AZ2pdg(16, 8))
    }
    assert util.find_models(22, (56, 26)) == util.find_models(22, "Fe56")


@pytest.mark.parametrize(
    ("module", "old", "new"),
    (
        ("chromo.models", "DpmjetIII193", "DpmjetIII19"),
        ("chromo.models", "Phojet193", "Phojet19"),
        ("chromo.models.dpmjetIII", "DpmjetIII193_DEV", "DpmjetIII19_DEV"),
    ),
)
def test_deprecated_model_aliases(module, old, new):
    mod = importlib.import_module(module)
    with pytest.warns(DeprecationWarning, match=f"use {new}"):
        assert getattr(mod, old) is getattr(mod, new)
    with pytest.raises(AttributeError):
        mod.NoSuchModel
