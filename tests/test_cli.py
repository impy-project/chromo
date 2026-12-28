import os
import platform
import re
import subprocess as subp
import tempfile
from pathlib import Path

import numpy as np
import pyhepmc
import pytest
import uproot
from particle import Particle

from chromo import __version__ as version
from chromo import models as im
from chromo.cli import MODELS

# Implementation notes:
#
# Most of these tests generate files, which are then checked to pass
# certain criteria. The utility function `run` automates most of the
# boilerplate, it can also check the stdout or stderr and you can pass
# configuration.
#
# Generating files with potentially conflicting names can cause tests
# to fail seemingly randomly when pytext-xdist is used to run tests in
# parallel. To avoid that, `run` creates the output in a unique
# temporary directory.


def format_matches_extension(p):
    ext = p.suffixes
    if ext[0] == ".hepmc":
        with pyhepmc.open(p) as f:
            event = f.read()
        assert event is not None
    elif ext[0] == ".root":
        with uproot.open(p) as f:
            tree = f["event"]
            assert tree.num_entries > 0


def run(
    *cmd,
    returncode=0,
    stdout=None,
    stderr=None,
    file=None,
    config=None,
    filter_src=None,
    checks=(format_matches_extension,),
):
    with tempfile.TemporaryDirectory() as cwd:
        cwd = Path(cwd)
        if config:
            with open(cwd / "config.cfg", "w") as f:
                f.write(config)

            cmd += ("-c", "config.cfg")
        if filter_src is not None:
            with open(cwd / "filter.py", "w") as f:
                f.write(filter_src)

            cmd += ("--filter", "filter.py")
        r = subp.run(("chromo", *cmd), cwd=cwd, capture_output=True, check=False)
        assert r.returncode == returncode, r.stderr.decode()
        match = None
        if stdout is not None:
            actual = r.stdout.decode()
            if stdout in actual:  # also check for literal match
                match = True
            else:
                match = re.search(stdout, actual)
            assert match, "\n" + actual
        if stderr is not None:
            actual = r.stderr.decode()
            if stderr in actual:  # also check for literal match
                match = True
            else:
                match = re.search(stderr, actual)
            assert match, f"\n  [expected] {stderr}\n  [  got   ] {actual}"
        if file:
            if match is not None:
                p = cwd / file.format(*match.groups())
            else:
                p = cwd / file
            assert p.exists()

            if checks:
                for check in checks:
                    check(p)

            p.unlink()


# In the tests below, make sure that all output files
# have unique names, so that running tests in parallel does
# cause errors.


def test_no_args():
    run(
        returncode=1,
        stderr="Error: you need to specify particle momenta or the CMS energy",
    )


def test_version():
    run("-v", stdout=f"chromo {version}")


def test_minimum():
    run(
        "-S",
        "100",
        stdout="Seed[ \t]*([0-9]+)",
        file="chromo_eposlhc_{0}_2212_2212_100.hepmc",
    )


@pytest.mark.parametrize("seed", (0, -1))
def test_seed_1(seed):
    run(
        "-S",
        "100",
        "-s",
        f"{seed}",
        stdout="Seed[ \t]*([0-9]+)",
        file="chromo_eposlhc_{0}_2212_2212_100.hepmc",
    )


def test_seed_2():
    run(
        "-S",
        "100",
        "-s",
        "123",
        stdout="Seed[ \t]*123",
        file="chromo_eposlhc_123_2212_2212_100.hepmc",
    )


def test_number_1():
    run(
        "-S",
        "100",
        "-s",
        "1",
        "-n",
        "123",
        stdout="Collisions[ \t]*123",
        file="chromo_eposlhc_1_2212_2212_100.hepmc",
    )


def test_number_2():
    run("-S", "100", "-s", "1", "-n", "0", returncode=1)


@pytest.mark.parametrize(
    "spec,Model",
    (
        *tuple((str(k), v) for k, v in MODELS.items()),
        ("EPOS-LHC", im.EposLHC),
        ("EPOS-LHC-R hadr. rescattering", im.EposLHCRHadrRescattering),
        ("sibyll-2.3d", im.Sibyll23d),
        ("sibyll-2.3e", im.Sibyll23e),
        ("sibyll-2.3e-original", im.Sibyll23eOriginal),
        ("sibyll-2.3e2Star", im.Sibyll23e2Star),
        ("sibyll-2.3eStar-mix", im.Sibyll23eStarMixed),
        ("sib21", im.Sibyll21),
        ("sibyll-2.3c", im.Sibyll23c),
        ("sibyll-2.3dStar-Mix", im.Sibyll23dStarMixed),
    ),
)
def test_model_1(spec, Model):
    run(
        "-S",
        "100",
        "-s",
        "2",
        "-m",
        spec,
        stdout=f"Model[ \t]*{Model.label}",
        file=f"chromo_{Model.pyname.lower()}_2_2212_2212_100.hepmc",
    )


@pytest.mark.skipif(
    platform.system() == "Windows", reason="Pythia-8 not available on Windows"
)
def test_model_2():
    run(
        "-m",
        "py8",
        returncode=1,
        stderr="Error: model=py8 is ambiguous, matches "
        "\\(Pythia-6.428, Pythia-8.[0-9]+, Pythia8Angantyr-8.[0-9]+, Pythia8Cascade-8.[0-9]+\\)",
    )


def test_model_3():
    run(
        "-m",
        "sib",
        returncode=1,
        stderr=(
            "Error: model=sib is ambiguous, matches (SIBYLL-2.1, "
            "SIBYLL-2.3c, SIBYLL-2.3d, SIBYLL-2.3dStar-mix, "
            "SIBYLL-2.3e-chromo, SIBYLL-2.3e2Star-chromo, SIBYLL-2.3e-original, "
            "SIBYLL-2.3eStar-mix-chromo, SIBYLL-2.3eStar-mix-original)"
        ),
    )


@pytest.mark.parametrize(
    "spec,expected",
    (
        ("pi+", 211),
        ("pi-", -211),
        ("p", 2212),
        ("O", 1000080160),
        ("211", 211),
        ("2212", 2212),
    ),
)
def test_projectile(spec, expected):
    p = Particle.from_pdgid(expected)
    name = p.name.replace("+", "\\+")
    run(
        "-S",
        "100",
        "-s",
        "3",
        "-i",
        spec,
        stdout=f"Projectile[ \t]*{name} \\({expected}\\)",
        file=f"chromo_eposlhc_3_{expected}_2212_100.hepmc",
    )


@pytest.mark.parametrize(
    "spec,expected",
    (
        ("p", 2212),
        ("C", 1000060120),
        ("O", 1000080160),
        ("2212", 2212),
    ),
)
def test_target(spec, expected):
    p = Particle.from_pdgid(expected)
    run(
        "-S",
        "100",
        "-s",
        "4",
        "-I",
        spec,
        stdout=f"Target[ \t]*{p.name} \\({expected}\\)",
        file=f"chromo_eposlhc_4_2212_{expected}_100.hepmc",
    )


def test_momentum_1():
    run(
        "-s",
        "5",
        "-p 1000",
        "-P -1000",
        stdout="sqrt\\(s\\)[ \t]*2000 GeV",
        file="chromo_eposlhc_5_2212_2212_2000.hepmc",
    )


def test_momentum_2():
    run(
        "-s",
        "6",
        "-p 1000",
        "-P 0",
        stdout="""\
[ |]*Projectile momentum[ \t]*1000 GeV/c *|
[ |]*Target momentum[ \t]*0 GeV/c *|
[ |]*sqrt\\(s\\)[ \t]*43.3394 GeV\
""",
        file="chromo_eposlhc_6_2212_2212_43.hepmc",
    )


def test_format_1():
    run(
        "-s",
        "7",
        "-S",
        "100",
        stdout="Format[ \t]*hepmc",
        file="chromo_eposlhc_7_2212_2212_100.hepmc",
    )


@pytest.mark.parametrize("format", ("hepmc", "hepmc:gz", "root", "root:vertex"))
@pytest.mark.parametrize("model", ("EPOS-LHC", "SIBYLL-2.1", "Pythia-6.4"))
def test_format_2(format, model):
    ext, *options = format.split(":")
    if "gz" in options:
        ext += ".gz"

    pyname = {"EPOS-LHC": "eposlhc", "SIBYLL-2.1": "sibyll21", "Pythia-6.4": "pythia6"}[
        model
    ]

    # seeds must be unique to not have clashing file names
    seed = "888" if "vertex" in options else "8"

    run(
        "-s",
        seed,
        "-S",
        "100",
        "-o",
        format,
        "-m",
        model,
        stdout=f"Format[ \t]*{format}",
        file=f"chromo_{pyname}_{seed}_2212_2212_100.{ext}",
    )


# Error in Windows: "UnicodeEncodeError: 'charmap' codec can't encode character '\u0394'"
#            " in  position 20049: character maps to <undefined>"
@pytest.mark.skipif(
    ((platform.system() == "Linux") and ("CIBUILDWHEEL" in os.environ))
    or ("CHROMO_SKIP_GRAPHVIZ" in os.environ)
    or (platform.system() == "Windows"),
    reason="Skip it because of the problems with graphviz installation "
    "in manylinux container in cibuildwheel, MacOS-13 and Windows",
)
def test_format_3():
    run(
        "-s",
        "9",
        "-S",
        "100",
        "-o",
        "svg",
        stdout="Format[ \t]*svg",
        file="chromo_eposlhc_9_2212_2212_100_000.svg",
    )


@pytest.mark.parametrize("make_pi_0_stable", (False, True))
def test_config(make_pi_0_stable):
    def check(p):
        import pyhepmc
        from particle import literals as lp

        with pyhepmc.open(p) as f:
            event = f.read()
            status = np.array([gen_ptcl.status for gen_ptcl in event.particles])
            is_final = status == 1
            pid = np.array([gen_ptcl.pid for gen_ptcl in event.particles])
            is_pi_0 = pid == lp.pi_0.pdgid
            if make_pi_0_stable:
                assert np.sum(is_final & is_pi_0) > 0
            else:
                assert np.sum(is_final & is_pi_0) == 0

    config = f"""
from particle import literals as lp
model.set_stable(lp.pi_0.pdgid, {make_pi_0_stable!r})
"""

    ofile = f"pi_0_stable_{make_pi_0_stable}.hepmc"

    run(
        "-s",
        "10",
        "-S",
        "100",
        "-f",
        ofile,
        file=ofile,
        config=config,
        stdout="Configuration[ \t]*config.cfg",
        checks=(check,),
    )


def test_filename_option():
    run(
        "-s",
        "10",
        "-S",
        "100",
        "-f",
        "foobar",
        file="foobar",
        checks=(),
    )


def test_estimate_final_size():
    from chromo.cli import estimate_final_size

    assert estimate_final_size(0, 0, 100) is None
    assert estimate_final_size(500, 0, 100) is None
    assert estimate_final_size(50, -1, 100) is None
    assert estimate_final_size(500, 10, 100) == 5000
    assert estimate_final_size(500, 100, 100) == 500


@pytest.mark.skipif(
    platform.system() == "Windows", reason="Pythia-8 not available on Windows"
)
def test_size_column_in_progress():
    run(
        "-m",
        im.Pythia8.label,
        "-S",
        "100",
        "-s",
        "1",
        "-n",
        "20",
        "-f",
        "size_column.hepmc",
        stdout=r"~[0-9.]+\s*(bytes|k(B|B)?|M(B|B)?)",
        file="size_column.hepmc",
    )


def _count_hepmc_events(path, expected):
    with open(path) as f:
        n = sum(1 for line in f if line.startswith("E "))
    assert n == expected, f"{n} events written, expected {expected}"


def test_filter_keeps_events():
    run(
        "-m",
        "6",
        "-S",
        "100",
        "-s",
        "1",
        "-n",
        "3",
        "-f",
        "filt_keep.hepmc",
        file="filt_keep.hepmc",
        filter_src="def filter(event):\n    return event\n",
        stdout="Filter[ \t]*filter.py",
        checks=(lambda p: _count_hepmc_events(p, 3),),
    )


def test_filter_rejects_all_events():
    run(
        "-m",
        "6",
        "-S",
        "100",
        "-s",
        "1",
        "-n",
        "3",
        "-f",
        "filt_rej.hepmc",
        file="filt_rej.hepmc",
        checks=(lambda p: _count_hepmc_events(p, 0),),
        filter_src="def filter(event):\n    return None\n",
    )


def test_filter_selects_particles():
    """A filter that masks the particle list must write fewer particles."""
    run(
        "-m",
        "6",
        "-S",
        "100",
        "-s",
        "1",
        "-n",
        "3",
        "-f",
        "filt_mask.hepmc",
        file="filt_mask.hepmc",
        checks=(lambda p: _count_hepmc_events(p, 3),),
        filter_src=(
            "import numpy as np\n"
            "from chromo.constants import long_lived\n"
            "\n"
            "def filter(event):\n"
            "    apid = np.abs(event.pid)\n"
            "    ma = np.zeros_like(apid, dtype=bool)\n"
            "    for llpid in long_lived:\n"
            "        ma |= apid == llpid\n"
            "    return event[ma]\n"
        ),
    )


def test_filter_file_missing():
    run(
        "-m",
        "6",
        "-S",
        "100",
        "--filter",
        "does_not_exist.py",
        returncode=1,
        stderr="Error: filter file does_not_exist.py does not exist",
    )


def test_filter_function_missing():
    run(
        "-m",
        "6",
        "-S",
        "100",
        returncode=1,
        stderr="must define a function filter(event)",
        filter_src="x = 1\n",
    )


def test_filter_raises():
    run(
        "-m",
        "6",
        "-S",
        "100",
        "-n",
        "2",
        returncode=1,
        stderr="Error in filter file filter.py",
        filter_src="def filter(event):\n    raise ValueError('boom')\n",
    )
