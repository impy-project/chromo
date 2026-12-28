import numpy as np
from particle import PDGID
from particle import literals as lp

from chromo.common import CrossSectionData, MCEvent, MCRun
from chromo.constants import GeV
from chromo.kinematics import EventFrame
from chromo.util import Nuclei, is_real_nucleus

_hadrons = {
    p.pdgid
    for p in (
        lp.p,
        lp.n,
        lp.pi_plus,
        lp.pi_0,
        lp.K_plus,
        lp.K_0,
        lp.K_S_0,
        lp.K_L_0,
    )
}

# nucleon codes of chromo's nuclear PDG IDs
_nucleons = {1000010010: 2212, 1000000010: 2112}


def _beam(p):
    """(pdg, A, Z) of a chromo beam particle."""
    if is_real_nucleus(p):
        return (2212, int(p.A), int(p.Z))
    pdg = int(p)
    return (_nucleons.get(pdg, pdg), 1, 0)


class DpmjetRSEvent(MCEvent):
    """Wrapper class around the DPMJET-rs particle stack."""

    def __init__(self, generator):
        super().__init__(generator)
        self._prepend_initial_beam()
        self.mothers[2:] = [0, 1]
        self.daughters[:] = -1

    def _get_charge(self, npart):
        return self._lib.ichg[:npart]

    def _get_impact_parameter(self):
        return self._lib.b

    def _get_n_wounded(self):
        return self._lib.nwounded


class DpmjetRS(MCRun):
    """Implements all abstract attributes of MCRun for DPMJET-rs.

    The module ``_dpmjet_rs`` is installed by the DPMJET-rs project and not
    built with chromo.

    Parameters
    ----------
    evt_kin : EventKinematics
        Beams and energy.
    seed : int, optional
        Seed of the random generator.
    tune : str, optional
        ``"k1"`` (default) or ``"dpmjet"``, the parameters of DPMJET-III 19.4.
    variant : str, optional
        Comma-separated model switches on top of the tune, e.g. ``"nnpdf40mc"``;
        ``_dpmjet_rs.variants()`` lists them. Default: none.
    """

    _name = "DPMJET-rs"
    _version = "27.0"
    _library_name = "_dpmjet_rs"
    _event_class = DpmjetRSEvent
    _frame = EventFrame.CENTER_OF_MASS
    _projectiles = _hadrons | Nuclei(a_max=280)
    _targets = Nuclei()
    _ecm_min = 2 * GeV
    _restartable = True
    _restore_beam_and_history = False
    randomize_azimuth = True

    def __init__(self, evt_kin, *, seed=None, tune="k1", variant=""):
        super().__init__(seed)
        # passed only if set: older DPMJET-rs versions do not know it
        switches = {"variant": variant} if variant else {}
        self._lib = self._lib.Generator(
            int(self._rng.integers(0, 2**63 - 1)), tune=tune, **switches
        )
        self.kinematics = evt_kin
        self._set_final_state_particles()
        self._activate_decay_handler(
            on=True, seed=int(self._rng.integers(0, 900_000_000))
        )

    def _check_kinematics(self, kin):
        # Called unbound by beam-order logic, hence no super()
        MCRun._check_kinematics(self, kin)
        # MCRun compares abs(kin.p2)
        if isinstance(kin.p2, PDGID) and int(kin.p2) < 0:
            msg = (
                f"DPMJET-rs does not take an antibaryon target "
                f"({int(kin.p2)}); exchange projectile and target"
            )
            raise ValueError(msg)

    def _set_kinematics(self, kin):
        self._lib.set_kinematics(_beam(kin.p1), _beam(kin.p2), kin.ecm)

    def _cross_section(self, kin=None, max_info=False):
        kin = self.kinematics if kin is None else kin
        xs = self._lib.cross_section(_beam(kin.p1), _beam(kin.p2), kin.ecm)
        if "prod" in xs:
            # inelastic (production plus quasi-elastic) only if the tune
            # generates quasi-elastic events
            return CrossSectionData(
                prod=xs["prod"], inelastic=xs.get("inelastic", np.nan)
            )
        return CrossSectionData(
            total=xs["total"],
            inelastic=xs["inelastic"],
            elastic=xs["elastic"],
            prod=xs["inelastic"],
            diffractive_xb=xs["sd_proj"],
            diffractive_ax=xs["sd_targ"],
            diffractive_xx=xs["dd"],
            diffractive_axb=xs["cd"],
            diffractive_sum=xs["sd_proj"] + xs["sd_targ"] + xs["dd"] + xs["cd"],
            b_elastic=xs["b_elastic"],
        )

    @staticmethod
    def _generation_cross_section(p1, p2, cs):
        """Return the inelastic cross section if it is known, else production.

        Hadron-nucleus events of the tune k1 include quasi-elastic ones.
        """
        return cs.prod if np.isnan(cs.inelastic) else cs.inelastic

    def _set_stable(self, pdgid, stable):
        # Charm and bottom are left to the decay handler, which must follow
        # direct calls of _set_stable
        self._lib.set_stable(pdgid, stable)
        if self._decay_handler is None:
            return
        fsp = np.asarray(self._final_state_particles, dtype=np.int64)
        if stable:
            fsp = np.unique(np.append(fsp, pdgid))
        else:
            fsp = fsp[fsp != pdgid]
        self._final_state_particles = fsp
        self._sync_decay_handler()

    def _generate(self):
        self._lib.event()
        return True
