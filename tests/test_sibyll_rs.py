import pytest

from chromo.kinematics import CenterOfMass

from .util import run_in_separate_process

pytest.importorskip("_sibyll_rs", reason="DPMJET-rs is not installed")

from chromo.models._extra_models import SibyllRS

HMD = "diffraction.fully_resolved_hmd"


def _run(params):
    m = SibyllRS(CenterOfMass(1000, "p", "p"), seed=1, params=params)
    n = sum(len(ev.final_state()) for ev in m(200))
    return m._lib.get_params()[HMD], m.cross_section().inelastic, n


def test_params():
    value, sigma, n = run_in_separate_process(_run, None)
    assert value == 0
    assert 45 < sigma < 60
    value, _, n_hmd = run_in_separate_process(_run, {HMD: True})
    assert value == 1
    assert n_hmd != n
