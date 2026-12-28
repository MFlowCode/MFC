"""
Unit tests for case_validator.py constraint checks.

These cover constraints that are enforced only in Python: the Fortran
m_checker*.fpp counterparts were removed, so a check that silently stops
firing would otherwise go unnoticed (validating the example cases only
exercises configurations that are meant to pass).
"""

import fnmatch
import math
import unittest

from .case_validator import AMR_VETTED_FLAGS, CaseConstraintError, CaseValidator, _logical_switch_names, amr_unvetted_flags, apply_amr_defaults, validate_case_constraints
from .params.definitions import CONSTRAINTS

# A minimal 1D case that passes simulation validation.
BASE = {
    "m": 50,
    "n": 0,
    "p": 0,
    "model_eqns": 2,
    "num_fluids": 1,
    "num_patches": 1,
    "t_step_start": 0,
    "t_step_stop": 100,
    "t_step_save": 10,
    "dt": 1e-6,
    "weno_order": 5,
    "weno_eps": 1e-6,
    "riemann_solver": 2,
    "wave_speeds": 1,
    "avg_state": 2,
    "bc_x%beg": -1,
    "bc_x%end": -1,
    "x_domain%beg": 0.0,
    "x_domain%end": 1.0,
    "patch_icpp(1)%geometry": 1,
    "patch_icpp(1)%x_centroid": 0.5,
    "patch_icpp(1)%length_x": 1.0,
    "patch_icpp(1)%vel(1)": 0.0,
    "patch_icpp(1)%pres": 1.0,
    "patch_icpp(1)%alpha_rho(1)": 1.0,
    "patch_icpp(1)%alpha(1)": 1.0,
    "fluid_pp(1)%gamma": 0.4,
    "fluid_pp(1)%pi_inf": 0.0,
}

BASE_2D = {
    **BASE,
    "n": 50,
    "bc_y%beg": -1,
    "bc_y%end": -1,
    "y_domain%beg": 0.0,
    "y_domain%end": 1.0,
    "patch_icpp(1)%y_centroid": 0.5,
    "patch_icpp(1)%length_y": 1.0,
    "patch_icpp(1)%vel(2)": 0.0,
}

# A fixed no-slip circle in a 2D periodic box.
CYLINDER = {
    **{k: v for k, v in BASE_2D.items() if k not in BASE},
    "n": 50,
    "ib": "T",
    "num_ibs": 1,
    "fd_order": 2,
    "patch_ib(1)%geometry": 2,
    "patch_ib(1)%x_centroid": 0.5,
    "patch_ib(1)%y_centroid": 0.5,
    "patch_ib(1)%radius": 0.1,
}

# A reactive-burn case satisfying every rburn constraint.
REACTIVE_BURN = {
    **BASE,
    "num_fluids": 2,
    "reactive_burn": "T",
    "rburn%k": 1.0e6,
    "rburn%pign": 1.0e8,
    "rburn%pref": 1.0e8,
    "rburn%n": 1.0,
    "rburn%ta": 0.0,
    "fluid_pp(1)%qv": 1.0e6,
    "fluid_pp(2)%gamma": 0.4,
    "fluid_pp(2)%pi_inf": 0.0,
    "fluid_pp(2)%qv": 0.0,
    "patch_icpp(1)%alpha_rho(2)": 0.0,
    "patch_icpp(1)%alpha(2)": 0.0,
}

CHEMISTRY = {**BASE, "chemistry": "T", "cantera_file": "h2o2.yaml"}

# Two-fluid variants, which alt_soundspeed requires (the Kapila K coefficient is a
# two-fluid closure).
TWO_FLUID = {
    **BASE,
    "num_fluids": 2,
    "fluid_pp(2)%gamma": 0.4,
    "fluid_pp(2)%pi_inf": 0.0,
    "patch_icpp(1)%alpha_rho(2)": 0.0,
    "patch_icpp(1)%alpha(2)": 0.0,
}

# 2D axisymmetric (p = 0) and 3D cylindrical (p > 0, odd) two-fluid cases.
CYL_2D = {
    **BASE_2D,
    **{k: v for k, v in TWO_FLUID.items() if k not in BASE},
    "num_fluids": 2,
    "cyl_coord": "T",
    "bc_y%beg": -2,
    "bc_y%end": -2,
    "y_domain%beg": 0.0,
}

CYL_3D = {
    **CYL_2D,
    "p": 49,
    "bc_y%beg": -14,
    "bc_z%beg": -1,
    "bc_z%end": -1,
    "z_domain%beg": 0.0,
    "z_domain%end": 6.28,
    "patch_icpp(1)%z_centroid": 3.14,
    "patch_icpp(1)%length_z": 6.28,
    "patch_icpp(1)%vel(3)": 0.0,
}


class ConstraintTestCase(unittest.TestCase):
    """Base class providing assertions over simulation-stage validation."""

    def errors_for(self, params) -> str:
        """Return the constraint violations for params, or "" if it validates.

        Only CaseConstraintError is caught. Anything else -- a KeyError or
        TypeError from a regression in the validator -- propagates and fails
        the test, rather than being stringified into something an assertion
        might accept.
        """
        validator = CaseValidator(dict(params))
        try:
            validator.validate("simulation")
        except CaseConstraintError as exc:
            return str(exc)
        return ""

    def assertRejects(self, params, expected: str):
        """params must fail validation, and expected must name the reason."""
        errors = self.errors_for(params)
        self.assertNotEqual(errors, "", f"expected validation to fail with {expected!r}, but the case was accepted")
        self.assertIn(expected, errors)

    def assertAccepts(self, params):
        """params must validate cleanly -- no violations at all.

        Asserting full validity rather than the absence of one message means a
        fixture that breaks for an unrelated reason fails here instead of
        silently satisfying a narrower check.
        """
        self.assertEqual(self.errors_for(params), "")


class TestImmersedBoundaryFlags(ConstraintTestCase):
    MSG = "many_ib_patch_parallelism requires ib"

    def test_requires_ib(self):
        self.assertRejects({**BASE, "many_ib_patch_parallelism": "T"}, self.MSG)

    def test_not_tripped_when_disabled(self):
        self.assertAccepts(BASE)


class TestBodyForceSpatialSupport(ConstraintTestCase):
    MSG = "bf_spatial_support is implemented for 2D only"

    def test_rejects_1d(self):
        self.assertRejects({**BASE, "bf_spatial_support": "T"}, self.MSG)

    def test_rejects_3d(self):
        self.assertRejects({**BASE_2D, "p": 50, "bf_spatial_support": "T"}, self.MSG)

    def test_accepts_2d(self):
        self.assertAccepts({**BASE_2D, "bf_spatial_support": "T"})


class TestChemistryDiffusion(ConstraintTestCase):
    def test_rejects_diffusion_without_chemistry(self):
        self.assertRejects({**BASE, "chem_params%diffusion": "T"}, "chem_params%diffusion requires chemistry")

    def test_accepts_diffusion_with_chemistry(self):
        self.assertAccepts({**CHEMISTRY, "chem_params%diffusion": "T"})


class TestMeanPressureGradient(ConstraintTestCase):
    def test_accepts_periodic(self):
        self.assertAccepts({**BASE, "mean_dpdx(1)": -1.0})

    def test_accepts_controller(self):
        self.assertAccepts({**BASE, "mean_mflux(1)": 1.0, "mean_dpdx_gain": 0.5})

    def test_rejects_nonperiodic(self):
        self.assertRejects({**BASE, "bc_x%end": -3, "mean_dpdx(1)": -1.0}, "require periodic bc_x")

    def test_rejects_inactive_direction(self):
        self.assertRejects({**BASE, "mean_dpdx(2)": -1.0}, "inactive direction")

    def test_accepts_ib(self):
        self.assertAccepts({**BASE, **CYLINDER, "mean_dpdx(1)": -1.0})

    def test_allows_amr_with_ib(self):
        self.assertNotIn("do not support ib", self.errors_for({**BASE, **CYLINDER, "amr": "T", "mean_dpdx(1)": -1.0}))

    def test_rejects_missing_gain(self):
        self.assertRejects({**BASE, "mean_mflux(1)": 1.0}, "mean_dpdx_gain must be set")

    def test_rejects_unstable_gain(self):
        self.assertRejects({**BASE, "mean_mflux(1)": 1.0, "mean_dpdx_gain": 2.0}, "mean_dpdx_gain must be in")

    def test_rejects_orphan_gain(self):
        self.assertRejects({**BASE, "mean_dpdx_gain": 0.5}, "no mean_mflux target")

    def test_rejects_a_controller_under_adaptive_dt(self):
        ctrl = {**BASE, "mean_mflux(1)": 1.0, "mean_dpdx_gain": 0.5}
        self.assertRejects({**ctrl, "cfl_adap_dt": "T"}, "mean_mflux requires a constant time step")
        self.assertAccepts({**ctrl, "cfl_const_dt": "T"})
        self.assertAccepts({**BASE, "mean_dpdx(1)": -1.0, "cfl_adap_dt": "T"})


class TestMeanTemperatureSource(ConstraintTestCase):
    PERIODIC = {**CHEMISTRY, "bc_x%beg": -1, "bc_x%end": -1}
    WALL_CHANNEL = {
        **PERIODIC,
        "n": 10,
        "bc_y%beg": -16,
        "bc_y%end": -16,
        "bc_y%isothermal_in": "T",
        "bc_y%isothermal_out": "T",
        "bc_y%Twall_in": 330.0,
        "bc_y%Twall_out": 330.0,
        "chem_params%diffusion": "T",
        "mean_mflux(1)": 1.0,
        "mean_dpdx_gain": 0.5,
        "mean_temp": 300.0,
        "mean_temp_gain": 0.1,
        "mean_temp_wall": 330.0,
    }

    def test_accepts_controller(self):
        self.assertAccepts({**self.PERIODIC, "mean_temp": 1500.0, "mean_temp_gain": 0.1})

    def test_rejects_no_chemistry(self):
        self.assertRejects({**BASE, "mean_qdot": 1.0e6}, "require chemistry")

    def test_rejects_nonperiodic(self):
        self.assertRejects({**CHEMISTRY, "bc_x%end": -3, "mean_qdot": 1.0e6}, "require periodic (-1) bc_x")

    def test_accepts_ib(self):
        self.assertAccepts({**self.PERIODIC, **CYLINDER, "mean_qdot": 1.0e6})

    def test_allows_amr_with_ib(self):
        self.assertNotIn("do not support ib", self.errors_for({**self.PERIODIC, **CYLINDER, "amr": "T", "mean_qdot": 1.0e6}))

    def test_allows_amr_with_wall(self):
        self.assertNotIn("mean_temp_wall does not support amr", self.errors_for({**self.WALL_CHANNEL, "amr": "T"}))

    def test_rejects_missing_gain(self):
        self.assertRejects({**self.PERIODIC, "mean_temp": 1500.0}, "mean_temp_gain must be set")

    def test_rejects_orphan_gain(self):
        self.assertRejects({**self.PERIODIC, "mean_temp_gain": 0.1}, "no mean_temp target")

    def test_accepts_wall_channel(self):
        self.assertAccepts(self.WALL_CHANNEL)

    def test_wall_temperature_needs_isothermal_walls_conduction_and_a_held_flow(self):
        chan = self.WALL_CHANNEL
        self.assertRejects({**chan, "bc_y%Twall_in": 350.0}, "bc_y%beg to be isothermal at mean_temp_wall")
        self.assertRejects({**chan, "bc_y%isothermal_out": "F"}, "bc_y%end to be isothermal at mean_temp_wall")
        self.assertRejects({**chan, "chem_params%diffusion": "F"}, "requires chem_params%diffusion = T")
        self.assertRejects({k: v for k, v in chan.items() if k != "mean_mflux(1)"}, "requires mean_mflux(1) > 0")

    def test_wall_temperature_needs_isothermal_bodies(self):
        body = {**self.WALL_CHANNEL, **CYLINDER, "patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": 330.0, "bc_y%beg": -1, "bc_y%end": -1, "bc_y%isothermal_in": "F", "bc_y%isothermal_out": "F"}
        self.assertAccepts(body)
        self.assertRejects({**body, "patch_ib(1)%Twall": 400.0}, "patch_ib(1) to be isothermal at mean_temp_wall")
        self.assertRejects({**body, "patch_ib(1)%thermal_bc": 0}, "patch_ib(1) to be isothermal at mean_temp_wall")

    def test_rejects_open_y(self):
        self.assertRejects({**self.PERIODIC, "n": 10, "bc_y%beg": -3, "bc_y%end": -1, "mean_qdot": 1.0e6}, "wall (-15, -16) bc_y")

    def test_rejects_orphan_wall_temperature(self):
        self.assertRejects({**self.PERIODIC, "mean_qdot": 1.0e6, "mean_temp_wall": 330.0}, "mean_temp_wall requires a mean_temp")

    def test_rejects_nonpositive_wall_temperature(self):
        self.assertRejects({**self.PERIODIC, "mean_temp": 300.0, "mean_temp_gain": 0.1, "mean_temp_wall": 0.0}, "mean_temp_wall must be positive")

    def test_rejects_a_controller_under_adaptive_dt(self):
        self.assertRejects({**self.PERIODIC, "mean_temp": 1500.0, "mean_temp_gain": 0.1, "cfl_adap_dt": "T"}, "mean_temp requires a constant time step")
        self.assertAccepts({**self.PERIODIC, "mean_temp": 1500.0, "mean_temp_gain": 0.1, "cfl_const_dt": "T"})


class TestChemistrySubstepping(ConstraintTestCase):
    def test_rejects_negative_substeps(self):
        self.assertRejects({**CHEMISTRY, "chem_params%reaction_substeps": -1}, "reaction_substeps must be >= 0")

    def test_rejects_substepping_with_igr(self):
        self.assertRejects({**CHEMISTRY, "igr": "T", "chem_params%reaction_substeps": 2}, "not supported with igr")

    def test_rejects_adaptive_without_substeps(self):
        """adap_substeps with reaction_substeps unset: the Fortran default is 0, below the floor of 1."""
        self.assertRejects({**CHEMISTRY, "chem_params%adap_substeps": "T"}, "requires reaction_substeps >= 1")

    def test_rejects_adaptive_with_zero_substeps(self):
        self.assertRejects({**CHEMISTRY, "chem_params%adap_substeps": "T", "chem_params%reaction_substeps": 0}, "requires reaction_substeps >= 1")

    def test_rejects_max_below_floor(self):
        params = {**CHEMISTRY, "chem_params%adap_substeps": "T", "chem_params%reaction_substeps": 5, "chem_params%reaction_substeps_max": 2}
        self.assertRejects(params, "reaction_substeps_max must be >=")

    def test_rejects_max_unset_below_floor(self):
        """reaction_substeps_max unset defaults to 0 in the Fortran, below a floor of 5."""
        self.assertRejects({**CHEMISTRY, "chem_params%adap_substeps": "T", "chem_params%reaction_substeps": 5}, "reaction_substeps_max must be >=")

    def test_accepts_no_substepping(self):
        self.assertAccepts(CHEMISTRY)

    def test_accepts_valid_adaptive_substepping(self):
        params = {**CHEMISTRY, "chem_params%adap_substeps": "T", "chem_params%reaction_substeps": 2, "chem_params%reaction_substeps_max": 8}
        self.assertAccepts(params)

    def test_accepts_igr_without_substepping(self):
        self.assertAccepts({**CHEMISTRY, **BASE_2D, "igr": "T", "chem_params%reaction_substeps": 0})

    def test_rejects_igr_in_1d(self):
        self.assertRejects({**CHEMISTRY, "igr": "T", "chem_params%reaction_substeps": 0}, "igr requires a 2D or 3D case")


class TestChemistryTransportDt(ConstraintTestCase):
    VALID = {**CHEMISTRY, "chem_params%transport_dt": "T", "cfl_adap_dt": "T", "chem_params%diffusion": "T"}

    def test_accepts_valid(self):
        self.assertAccepts(self.VALID)

    def test_rejects_without_cfl_dt(self):
        self.assertRejects({**self.VALID, "cfl_adap_dt": "F"}, "transport_dt requires cfl_adap_dt or cfl_const_dt")

    def test_rejects_without_transport(self):
        self.assertRejects({**self.VALID, "chem_params%diffusion": "F"}, "transport_dt requires viscous = T or chem_params%diffusion = T")

    def test_rejects_igr(self):
        self.assertRejects({**self.VALID, "igr": "T"}, "transport_dt is not supported with igr")

    def test_accepts_bulk_viscosity(self):
        self.assertAccepts({**self.VALID, "viscous": "T", "fluid_pp(1)%Re(1)": 1.0e3, "fluid_pp(1)%Re(2)": 1.0e3})


class TestReactiveBurnFluidPairing(ConstraintTestCase):
    def test_rejects_wrong_num_fluids(self):
        self.assertRejects({**REACTIVE_BURN, "num_fluids": 3}, "reactive_burn requires num_fluids = 2")

    def test_rejects_gamma_mismatch(self):
        self.assertRejects({**REACTIVE_BURN, "fluid_pp(2)%gamma": 0.5}, "fluid_pp(1)%gamma == fluid_pp(2)%gamma")

    def test_rejects_pi_inf_mismatch(self):
        self.assertRejects({**REACTIVE_BURN, "fluid_pp(2)%pi_inf": 1.0e5}, "fluid_pp(1)%pi_inf == fluid_pp(2)%pi_inf")

    def test_rejects_equal_qv(self):
        self.assertRejects({**REACTIVE_BURN, "fluid_pp(1)%qv": 0.0}, "fluid_pp(1)%qv > fluid_pp(2)%qv")

    def test_rejects_inverted_qv(self):
        self.assertRejects({**REACTIVE_BURN, "fluid_pp(1)%qv": 0.0, "fluid_pp(2)%qv": 1.0e6}, "fluid_pp(1)%qv > fluid_pp(2)%qv")

    def test_rejects_unset_qv(self):
        """qv defaults to 0 in the Fortran, so leaving both unset means no energy release."""
        params = {k: v for k, v in REACTIVE_BURN.items() if not k.endswith("%qv")}
        self.assertRejects(params, "fluid_pp(1)%qv > fluid_pp(2)%qv")

    def test_rejects_unset_fluid2_eos(self):
        """Unset gamma/pi_inf defaults to dflt_real in the solver, so fluid 2 would
        carry a negative stiffened-gas EOS. The Fortran caught this by comparing
        against the sentinel; an `is not None` guard would silently pass it."""
        for prop in ("gamma", "pi_inf"):
            params = {k: v for k, v in REACTIVE_BURN.items() if k != f"fluid_pp(2)%{prop}"}
            self.assertRejects(params, f"both fluid_pp(1)%{prop} and fluid_pp(2)%{prop} to be set")

    def test_rejects_unset_num_fluids(self):
        params = {k: v for k, v in REACTIVE_BURN.items() if k != "num_fluids"}
        self.assertRejects(params, "reactive_burn requires num_fluids = 2")

    def test_rejects_unset_model_eqns(self):
        params = {k: v for k, v in REACTIVE_BURN.items() if k != "model_eqns"}
        self.assertRejects(params, "reactive_burn requires model_eqns = 2 or 3")

    def test_accepts_valid_configuration(self):
        self.assertAccepts(REACTIVE_BURN)


class TestPhaseChangeFluidPairing(ConstraintTestCase):
    MSG = "phase change requires num_fluids >= 2 (liquid = 1, vapor = 2)"

    def test_rejects_single_fluid(self):
        self.assertRejects({**BASE, "relax": "T", "relax_model": 5}, self.MSG)

    def test_rejects_unset_num_fluids(self):
        params = {k: v for k, v in TWO_FLUID.items() if k != "num_fluids"}
        self.assertRejects({**params, "relax": "T", "relax_model": 5}, self.MSG)

    def test_accepts_two_fluids(self):
        self.assertAccepts({**TWO_FLUID, "relax": "T", "relax_model": 5})

    def test_accepts_three_fluids(self):
        params = {
            **TWO_FLUID,
            "num_fluids": 3,
            "fluid_pp(3)%gamma": 0.4,
            "fluid_pp(3)%pi_inf": 0.0,
            "patch_icpp(1)%alpha_rho(3)": 0.0,
            "patch_icpp(1)%alpha(3)": 0.0,
            "relax": "T",
            "relax_model": 5,
        }
        self.assertAccepts(params)

    def test_not_checked_when_disabled(self):
        self.assertAccepts({**BASE, "relax": "F"})


class TestSyntheticTurbulence(ConstraintTestCase):
    """A 2D case with one fully specified forcing zone."""

    ENABLED = {
        **BASE_2D,
        "synthetic_turbulence": "T",
        "num_turbulent_sources": 1,
        "turb_pos(1,1)": 0.5,
        "turb_pos(1,2)": 0.5,
        "synth_L(1,1)": 1.0,
        "synth_L(1,2)": 1.0,
    }

    def test_rejects_zero_sources(self):
        self.assertRejects({**self.ENABLED, "num_turbulent_sources": 0}, "num_turbulent_sources must be > 0")

    def test_rejects_unset_sources(self):
        params = {k: v for k, v in self.ENABLED.items() if k != "num_turbulent_sources"}
        self.assertRejects(params, "num_turbulent_sources must be > 0")

    def test_rejects_missing_position(self):
        params = {k: v for k, v in self.ENABLED.items() if k != "turb_pos(1,2)"}
        self.assertRejects(params, "turb_pos(1,2) must be specified")

    def test_rejects_missing_extent(self):
        params = {k: v for k, v in self.ENABLED.items() if k != "synth_L(1,2)"}
        self.assertRejects(params, "synth_L(1,2) must be positive")

    def test_rejects_nonpositive_extent(self):
        self.assertRejects({**self.ENABLED, "synth_L(1,2)": 0.0}, "synth_L(1,2) must be positive")

    def test_accepts_fully_specified_zone(self):
        """ENABLED sets d = 1, 2 only. The Fortran loops d = 1, num_dims, so a 2D
        case needs no z components -- accepting it proves turb_pos(1,3) and
        synth_L(1,3) are not required."""
        self.assertAccepts(self.ENABLED)

    def test_not_checked_when_disabled(self):
        self.assertAccepts(BASE_2D)


class TestTimeStep(ConstraintTestCase):
    """The Fortran checked `if (.not. cfl_dt) dt <= 0`, which fired both on an
    explicitly bad dt and on the dflt_real sentinel left by an unset one."""

    def test_rejects_negative_dt(self):
        self.assertRejects({**BASE, "dt": -1.0}, "dt must be positive")

    def test_rejects_zero_dt(self):
        self.assertRejects({**BASE, "dt": 0.0}, "dt must be positive")

    def test_rejects_unset_dt_under_fixed_stepping(self):
        params = {k: v for k, v in BASE.items() if k != "dt"}
        self.assertRejects(params, "dt must be set when using fixed time stepping")

    def test_rejects_unset_dt_with_adap_dt(self):
        """adap_dt is not an exemption -- it uses dt as its initial value, and the
        Fortran aborted on the sentinel regardless of adap_dt."""
        params = {k: v for k, v in BASE.items() if k != "dt"}
        params.update({"adap_dt": "T", "bubbles_euler": "T", "polytropic": "T", "adv_n": "T", "nb": 1})
        self.assertRejects(params, "dt must be set when using fixed time stepping")

    def test_accepts_cfl_adap_dt_without_dt(self):
        """CFL-driven stepping genuinely needs no dt (e.g. 2D_lagrange_rising_bubble)."""
        params = {k: v for k, v in BASE.items() if k not in ("dt", "t_step_start", "t_step_stop", "t_step_save")}
        params.update({"cfl_adap_dt": "T", "cfl_target": 0.5, "t_stop": 1.0, "t_save": 0.1, "n_start": 0})
        self.assertAccepts(params)

    def test_accepts_positive_dt(self):
        self.assertAccepts(BASE)


class TestSurfaceTensionRiemannSolver(ConstraintTestCase):
    """Only HLLC adds the capillary stress flux; another solver would drop the surface tension silently."""

    MSG = "The surface tension model requires the HLLC Riemann solver"
    CASE = {**BASE, "num_fluids": 2, "model_eqns": 3, "surface_tension": "T", "sigma": 1.0}

    def test_rejects_hll(self):
        self.assertRejects({**self.CASE, "riemann_solver": 1}, self.MSG)

    def test_hllc_not_rejected_for_the_solver(self):
        self.assertNotIn(self.MSG, self.errors_for({**self.CASE, "riemann_solver": 2}))


class TestSurfaceTensionBalancedForce(ConstraintTestCase):
    """surface_tension_model = 2 runs only where its capillary pressure is carried through."""

    MSG = "surface_tension_model = 2 (balanced-force CSF)"
    CASE = {
        **BASE_2D,
        **{k: v for k, v in TWO_FLUID.items() if k not in BASE},
        "num_fluids": 2,
        "model_eqns": 2,
        "riemann_solver": 2,
        "wave_speeds": 1,
        "surface_tension": "T",
        "sigma": 1.0,
        "surface_tension_model": 2,
    }

    def test_accepts_planar_five_equation(self):
        self.assertAccepts(self.CASE)

    def test_accepts_stress_model(self):
        self.assertAccepts({**self.CASE, "model_eqns": 3, "surface_tension_model": 1})

    def test_rejects(self):
        for mods in ({"model_eqns": 3}, {"wave_speeds": 2}, {"bc_x%beg": -6}, {"alt_soundspeed": "T"}):
            with self.subTest(mods=mods):
                self.assertRejects({**self.CASE, **mods}, self.MSG)

    def test_axisymmetric(self):
        st = {k: self.CASE[k] for k in ("model_eqns", "riemann_solver", "wave_speeds", "surface_tension", "sigma", "surface_tension_model")}
        self.assertAccepts({**CYL_2D, **st})
        self.assertRejects({**CYL_3D, **st}, self.MSG)

    def test_rejects_unknown_model(self):
        self.assertNotEqual(self.errors_for({**self.CASE, "surface_tension_model": 3}), "")


class TestCurvatureCap(ConstraintTestCase):
    """curvature_cap caps the capillary force of either model, outside AMR and 3D cylindrical coordinates."""

    CASE = {**TestSurfaceTensionBalancedForce.CASE, "curvature_cap": 0.5}

    def test_accepts_both_models(self):
        self.assertAccepts(self.CASE)
        self.assertAccepts({**self.CASE, "surface_tension_model": 1})

    def test_rejects(self):
        st = {k: self.CASE[k] for k in ("model_eqns", "riemann_solver", "wave_speeds", "surface_tension", "sigma", "curvature_cap")}
        for case, msg in (({**self.CASE, "curvature_cap": 0.0}, "curvature_cap must be positive"), ({**CYL_3D, **st}, "curvature_cap does not support 3D cylindrical")):
            with self.subTest(msg=msg):
                self.assertRejects(case, msg)


class TestHllMethodTwoGeometry(ConstraintTestCase):
    MSG = "HLL Method 2 is not supported for 3D cylindrical geometry"

    def test_rejects_3d_cylindrical(self):
        self.assertRejects({**CYL_3D, "riemann_solver": 1, "hll_u_interface": "T"}, self.MSG)

    def test_accepts_2d_axisymmetric(self):
        self.assertAccepts({**CYL_2D, "riemann_solver": 1, "hll_u_interface": "T"})

    def test_accepts_3d_cylindrical_without_method_two(self):
        self.assertAccepts({**CYL_3D, "riemann_solver": 1})


class TestAltSoundspeedGeometry(ConstraintTestCase):
    """alt_soundspeed with HLL has no cylindrical geometric-source treatment."""

    AXISYM_MSG = "alt_soundspeed with HLL Method 1 is not supported for 2D axisymmetric geometry"
    CYL_3D_MSG = "alt_soundspeed with HLL is not currently supported for 3D cylindrical geometry"

    def test_rejects_hll_method_one_2d_axisymmetric(self):
        self.assertRejects({**CYL_2D, "riemann_solver": 1, "alt_soundspeed": "T"}, self.AXISYM_MSG)

    def test_accepts_hll_method_two_2d_axisymmetric(self):
        """Method 2 carries the shared interface velocity the source term needs."""
        self.assertAccepts({**CYL_2D, "riemann_solver": 1, "hll_u_interface": "T", "alt_soundspeed": "T"})

    def test_rejects_hll_3d_cylindrical(self):
        self.assertRejects({**CYL_3D, "riemann_solver": 1, "hll_u_interface": "T", "alt_soundspeed": "T"}, self.CYL_3D_MSG)

    def test_accepts_hllc_cartesian(self):
        self.assertAccepts({**TWO_FLUID, "riemann_solver": 2, "alt_soundspeed": "T"})


class TestAltSoundspeedHlld(ConstraintTestCase):
    MSG = "alt_soundspeed with HLLD requires hypoelasticity = T"

    def test_rejects_hlld_without_hypoelasticity(self):
        self.assertRejects({**TWO_FLUID, "riemann_solver": 4, "alt_soundspeed": "T"}, self.MSG)

    def test_not_tripped_without_alt_soundspeed(self):
        self.assertNotIn(self.MSG, self.errors_for({**TWO_FLUID, "riemann_solver": 4}))


class TestWenoReFluxWithoutAvg(ConstraintTestCase):
    """weno_Re_flux without weno_avg grows grid-scale noise (#2435) and misses jumps between cells (#2391): an error."""

    MSG = "weno_Re_flux requires weno_avg = T"
    VISCOUS = {**BASE, "viscous": "T", "fluid_pp(1)%Re(1)": 100.0, "weno_Re_flux": "T"}

    def test_rejects_without_weno_avg(self):
        self.assertRejects(self.VISCOUS, self.MSG)

    def test_rejects_weno_avg_false(self):
        self.assertRejects({**self.VISCOUS, "weno_avg": "F"}, self.MSG)

    def test_accepts_with_weno_avg(self):
        self.assertAccepts({**self.VISCOUS, "weno_avg": "T"})

    def test_accepts_without_weno_Re_flux(self):
        self.assertAccepts({**self.VISCOUS, "weno_Re_flux": "F"})


class TestMppLimWarning(unittest.TestCase):
    """mpp_lim breaks interface pressure equilibrium (#2476): a warning, except where AMR requires it or bubbles use it."""

    MSG = "mpp_lim clips volume fractions"

    def warned(self, params):
        return any(self.MSG in w for w in CaseValidator(dict(params)).validate("simulation"))

    def test_warns_when_on(self):
        self.assertTrue(self.warned({**TWO_FLUID, "mpp_lim": "T"}))

    def test_silent_when_off(self):
        self.assertFalse(self.warned(TWO_FLUID))

    def check_only(self, params):
        """The rule alone: a full valid AMR or Euler-Euler bubble case needs many unrelated keys."""
        validator = CaseValidator(dict(params))
        validator.check_mpp_lim()
        return any(self.MSG in w for w in validator.warnings)

    def test_silent_with_two_fluid_amr(self):
        self.assertTrue(self.check_only({**TWO_FLUID, "mpp_lim": "T"}))
        self.assertFalse(self.check_only({**TWO_FLUID, "mpp_lim": "T", "amr": "T"}))

    def test_silent_with_bubbles_euler(self):
        self.assertFalse(self.check_only({**TWO_FLUID, "mpp_lim": "T", "bubbles_euler": "T"}))


class TestNumLocalIbsMax(ConstraintTestCase):
    """num_local_ibs_max sizes the per-rank IB arrays and must be positive."""

    MSG = "num_local_ibs_max must be >= 1"

    def test_default_accepted(self):
        self.assertAccepts({**BASE_2D, **CYLINDER})

    def test_positive_accepted(self):
        self.assertAccepts({**BASE_2D, **CYLINDER, "num_local_ibs_max": 64})

    def test_non_positive_rejected(self):
        self.assertRejects({**BASE_2D, **CYLINDER, "num_local_ibs_max": 0}, self.MSG)


class TestAmrDefaults(unittest.TestCase):
    """The derived AMR defaults apply only where the validator admits them, and never to a non-AMR case."""

    AMR = {**BASE, "amr": "T", "amr_regrid_int": 0, "amr_max_grid_size": 16, "time_stepper": 3, "amr_block_beg(1)": 10, "amr_block_end(1)": 30}

    def test_admissible_amr_case_gets_defaults(self):
        p = dict(self.AMR)
        self.assertTrue(apply_amr_defaults(p))
        self.assertEqual(p["amr_device_pack"], "T")
        for cap in (96, 0):  # large or rank-derived blocks get the fused kernels too
            q = {**self.AMR, "amr_max_grid_size": cap}
            self.assertTrue(apply_amr_defaults(q))
            self.assertEqual(q["amr_device_pack"], "T")
        r = {**self.AMR, "amr_device_pack": "F"}
        self.assertTrue(apply_amr_defaults(r))
        self.assertEqual(r["amr_device_pack"], "F")
        self.assertNotIn("amr_snap", r)  # static block: no regrid, no snap
        d = {**self.AMR, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 4}
        self.assertTrue(apply_amr_defaults(d))
        self.assertEqual(d["amr_snap"], 2)
        d3 = {**self.AMR, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 3}
        self.assertTrue(apply_amr_defaults(d3))
        self.assertEqual(d3["amr_snap"], 1)
        d2 = {**self.AMR, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 2}
        self.assertTrue(apply_amr_defaults(d2))
        self.assertNotIn("amr_snap", d2)
        e = {**self.AMR, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 4, "amr_snap": 0}
        self.assertTrue(apply_amr_defaults(e))
        self.assertEqual(e["amr_snap"], 0)
        # multi-level: a child's padding is clipped by the parent inset, so snapping could let a front leave its block
        ml = {**self.AMR, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 4, "amr_max_level": 2, "amr_max_blocks": 8}
        self.assertTrue(apply_amr_defaults(ml))
        self.assertNotIn("amr_snap", ml)
        validate_case_constraints(p, "simulation")

    def test_snap_needs_one_level_under_regrid(self):
        dyn = {**self.AMR, "amr_regrid_int": 4, "amr_buf": 4, "amr_snap": 2}
        validate_case_constraints(dyn, "simulation")
        with self.assertRaises(CaseConstraintError):
            validate_case_constraints({**dyn, "amr_max_level": 2}, "simulation")
        validate_case_constraints({**dyn, "amr_max_level": 2, "amr_snap": 0}, "simulation")

    def test_unsupported_physics_is_prohibited_under_amr(self):
        for k in ("stretch_x", "cyl_coord", "relax"):
            with self.assertRaises(CaseConstraintError, msg=k):
                validate_case_constraints({**self.AMR, k: "T"}, "simulation")

    def test_bubbles_euler_under_amr(self):
        """Single-fluid Euler bubbles (polytropic or not, with adv_n, polydisperse or QBMM) are allowed; adap_dt, more than one
        fluid, the quartic prolongation and immersed bodies are not."""
        bub = {**self.AMR, "bubbles_euler": "T", "nb": 1, "bubble_model": 2, "polytropic": "T", "thermal": 3}
        bub.update({"bub_pp%R0ref": 1.0, "bub_pp%p0ref": 1.0, "bub_pp%rho0ref": 1.0, "bub_pp%ss": 0.07, "bub_pp%pv": 0.02, "bub_pp%mu_l": 0.01})
        bub.update({"bub_pp%gam_g": 1.4, "fluid_pp(1)%eos": 1, "fluid_pp(1)%pi_inf": 3515.0, "patch_icpp(1)%r0": 1.0, "patch_icpp(1)%v0": 0.0})
        validate_case_constraints(bub, "simulation")
        validate_case_constraints({**bub, "adv_n": "T"}, "simulation")
        validate_case_constraints({**bub, "nb": 3, "polydisperse": "T", "poly_sigma": 0.3}, "simulation")
        validate_case_constraints({**bub, "nb": 3, "qbmm": "T"}, "simulation")
        validate_case_constraints({**bub, "nb": 3, "qbmm": "T", "polytropic": "F"}, "simulation")
        validate_case_constraints({**bub, "polytropic": "F"}, "simulation")
        for mods, msg in (
            ({"adap_dt": "T"}, "does not support adap_dt"),
            ({"num_fluids": 2, "mpp_lim": "T"}, "requires num_fluids = 1"),
            ({"amr_prolong": 2}, "requires amr_prolong = 1"),
            ({"ib": "T", "num_ibs": 1}, "does not support ib"),
        ):
            with self.assertRaises(CaseConstraintError, msg=str(mods)) as ctx:
                validate_case_constraints({**bub, **mods}, "simulation")
            self.assertIn(msg, str(ctx.exception))

    def test_multilevel_block_pool(self):
        """amr_max_level > 1 needs one pool slot per level, as the static builder's abort."""
        ml = {**self.AMR, "amr_max_level": 3}
        validate_case_constraints({**ml, "amr_max_blocks": 3}, "simulation")
        with self.assertRaises(CaseConstraintError) as ctx:
            validate_case_constraints({**ml, "amr_max_blocks": 2}, "simulation")
        self.assertIn("needs amr_max_blocks >= amr_max_level", str(ctx.exception))

    def test_surface_tension_on_two_levels(self):
        st = {**self.AMR, "num_fluids": 2, "model_eqns": 3, "mpp_lim": "T", "riemann_solver": 2, "surface_tension": "T", "sigma": 1.0}
        validate_case_constraints(st, "simulation")
        validate_case_constraints({**st, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_max_level": 2, "amr_max_blocks": 8}, "simulation")

    def test_tag_var(self):
        validate_case_constraints({**self.AMR, "amr_tag_var": 2}, "simulation")
        validate_case_constraints({**self.AMR, "amr_tag_var": 3, "amr_tag_abs": "T"}, "simulation")
        validate_case_constraints({**self.AMR, "amr_tag_var": 4}, "simulation")
        validate_case_constraints({**self.AMR, "amr_tag_var": 4, "model_eqns": 3, "num_fluids": 2, "mpp_lim": "T"}, "simulation")
        validate_case_constraints({**self.AMR, "amr_tag_var": 5, "n": 32, "bc_y%beg": -3, "bc_y%end": -3, "amr_block_beg(2)": 10, "amr_block_end(2)": 20}, "simulation")
        chem = {**self.AMR, "chemistry": "T", "cantera_file": "h2o2.yaml"}
        validate_case_constraints({**chem, "amr_tag_var": 6}, "simulation")
        validate_case_constraints({**chem, "amr_tag_var": 7, "amr_tag_species": 2, "amr_tag_abs": "T"}, "simulation")
        bads = (
            ({"amr_tag_var": 8}, "amr_tag_var must be"),
            ({"amr_tag_var": 3}, "requires amr_tag_abs = T"),
            ({"amr_tag_var": 4, "mhd": "T", "relativity": "T"}, "not available with relativity"),
            ({"amr_tag_var": 5}, "vanishes in 1D"),
            ({"amr_tag_var": 6}, "require chemistry"),
            ({"amr_tag_var": 7, "amr_tag_abs": "T"}, "require chemistry"),
            ({"chemistry": "T", "cantera_file": "h2o2.yaml", "amr_tag_var": 7}, "requires amr_tag_abs = T"),
            ({"chemistry": "T", "cantera_file": "h2o2.yaml", "amr_tag_var": 7, "amr_tag_abs": "T", "amr_tag_species": 0}, "amr_tag_species must be >= 1"),
        )
        for bad, msg in bads:
            with self.assertRaises(CaseConstraintError) as ctx:
                validate_case_constraints({**self.AMR, **bad}, "simulation")
            self.assertIn(msg, str(ctx.exception))

    def test_subcycle_needs_a_step_start_state(self):
        sub = {**self.AMR, "amr_subcycle": "T"}
        validate_case_constraints({**sub, "time_stepper": 2}, "simulation")
        with self.assertRaises(CaseConstraintError) as ctx:
            validate_case_constraints({**sub, "time_stepper": 1}, "simulation")
        self.assertIn("amr_subcycle requires time_stepper = 2 or 3", str(ctx.exception))

    def test_subcycle_any_ratio_and_depth(self):
        sub = {**self.AMR, "amr_subcycle": "T", "amr_max_blocks": 8, "amr_block_beg(1)": 30, "amr_block_end(1)": 33}
        validate_case_constraints({**sub, "amr_ref_ratio": 4, "amr_max_level": 2}, "simulation")
        validate_case_constraints({**sub, "amr_max_level": 3}, "simulation")
        validate_case_constraints({**sub, "amr_ref_ratio": 4, "amr_prolong": 2}, "simulation")

    def test_every_logical_switch_is_vetted_or_rejected(self):
        """A LOG parameter AMR_VETTED_FLAGS does not cover must make check_amr reject the case."""
        for name in sorted(_logical_switch_names()):
            if any(fnmatch.fnmatchcase(name, pat) for pat in AMR_VETTED_FLAGS):
                continue
            with self.subTest(flag=name):
                with self.assertRaises(CaseConstraintError) as ctx:
                    validate_case_constraints({**self.AMR, name: "T"}, "simulation")
                self.assertIn("amr", str(ctx.exception))

    def test_ib_gates_under_amr(self):
        """The flux wall with surface or heat output, the lumped wall or a regrid, and its port flow control, are rejected; STL bodies (static,
        moving or regridded), an analytic non-box body that regrids, the isothermal wall, reacting or not, its thermal layer, the
        surface energy balance, the lumped wall, the flux wall, ib_surface_wrt and ib_heat_wrt are allowed."""
        ib = {**self.AMR, **BASE_2D, "amr": "T", "amr_block_beg(2)": 10, "amr_block_end(2)": 30, "ib": "T", "num_ibs": 1, "fd_order": 2}
        ib.update({"patch_ib(1)%geometry": 2, "patch_ib(1)%x_centroid": 0.5, "patch_ib(1)%y_centroid": 0.5, "patch_ib(1)%radius": 0.1})
        validate_case_constraints(dict(ib), "simulation")
        react = {"chemistry": "T", "cantera_file": "h2o2.yaml", "surface_cantera_file": "s.yaml", "surface_phase": "surf", "patch_ib(1)%surface_reaction": 1}
        react.update({"patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": 1200.0})
        validate_case_constraints({**ib, **react}, "simulation")
        validate_case_constraints({**ib, "chemistry": "T", "cantera_file": "h2o2.yaml", "patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": 1200.0, "patch_ib(1)%thermal_layer": 1.0e-3}, "simulation")
        validate_case_constraints({**ib, **react, "patch_ib(1)%thermal_bc": 2}, "simulation")
        validate_case_constraints({**ib, **react, "ib_flux_wall": "T"}, "simulation")
        port = {"ib_flux_wall": "T", "patch_ib(1)%v_blow": 0.05, "patch_ib(1)%inj_fluid": 1, "patch_ib(1)%inj_rho": 1.5, "patch_ib(1)%inj_radius": 0.06}
        port.update({"patch_ib(1)%inj_center(1)": 0.1})
        validate_case_constraints({**ib, **port}, "simulation")
        rejected = [
            ({**port, "patch_ib(1)%inj_tau": 1.0e-3}, "patch_ib(1)%inj_tau is not supported with amr"),
            ({**react, "ib_flux_wall": "T", "ib_surface_wrt": "T"}, "ib_flux_wall with amr does not support ib_surface_wrt or ib_heat_wrt"),
            ({**port, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 2}, "ib_flux_wall with amr requires static blocks (amr_regrid_int = 0)"),
            ({**react, "ib_mass_relax": 5}, "ib_mass_relax with amr does not support a reacting body"),
        ]
        lumped = {**react, "patch_ib(1)%thermal_bc": 3, "patch_ib(1)%rho_solid": 2000.0, "patch_ib(1)%cp_solid": 700.0}
        validate_case_constraints({**ib, **lumped, "ib_surface_wrt": "T", "ib_heat_wrt": "T"}, "simulation")
        stl = {**ib, "patch_ib(1)%geometry": 5, "patch_ib(1)%model_id": 1, "num_stl_models": 1}
        validate_case_constraints(stl, "simulation")
        # STL bodies are bounded by the model's box, so they may move or regrid too
        validate_case_constraints({**stl, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 2}, "simulation")
        validate_case_constraints({**stl, "patch_ib(1)%moving_ibm": 1}, "simulation")
        # the mass relaxation and the uncovered-cell fill act on the composite grid
        validate_case_constraints({**ib, "patch_ib(1)%moving_ibm": 1, "ib_mass_relax": 5, "ib_uncover_fill": "T"}, "simulation")
        validate_case_constraints({**ib, "patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": 1.5, "fluid_pp(1)%k_therm": 1.0e-3, "fluid_pp(1)%cv": 1.0}, "simulation")
        validate_case_constraints({**ib, "chemistry": "T", "cantera_file": "h2o2.yaml", "patch_ib(1)%thermal_bc": 1, "patch_ib(1)%Twall": 1200.0}, "simulation")
        # analytic non-box bodies are bounded by their marker-drawing radius, so they may move or regrid
        validate_case_constraints({**ib, "patch_ib(1)%geometry": 6, "patch_ib(1)%length_x": 0.2, "patch_ib(1)%length_y": 0.1, "amr_regrid_int": 2, "amr_tag_eps": 0.01, "amr_buf": 2}, "simulation")
        for mods, msg in rejected:
            with self.assertRaises(CaseConstraintError, msg=str(mods)) as ctx:
                validate_case_constraints({**ib, **mods}, "simulation")
            self.assertIn(msg, str(ctx.exception))

    def test_multilevel_moving_ib_under_amr(self):
        """A moving body at amr_max_level = 2 needs dynamic regrid: the static level-2 block is blind to the body."""
        ib = {**self.AMR, **BASE_2D, "amr": "T", "amr_block_beg(2)": 10, "amr_block_end(2)": 30, "ib": "T", "num_ibs": 1, "fd_order": 2}
        ib.update({"patch_ib(1)%geometry": 2, "patch_ib(1)%x_centroid": 0.5, "patch_ib(1)%y_centroid": 0.5, "patch_ib(1)%radius": 0.05})
        ib.update({"patch_ib(1)%moving_ibm": 1, "amr_max_level": 2, "amr_max_blocks": 16})
        validate_case_constraints({**ib, "amr_regrid_int": 2, "amr_tag_eps": 1.0e-4, "amr_buf": 2}, "simulation")
        with self.assertRaises(CaseConstraintError) as ctx:
            validate_case_constraints({**ib, "amr_regrid_int": 0}, "simulation")
        self.assertIn("requires amr_regrid_int > 0", str(ctx.exception))

    def test_subcycle_particle_cloud(self):
        """A prescribed-motion cloud may subcycle; a force-driven one may not (its collisions run on the coarse stages)."""
        ib = {**self.AMR, **BASE_2D, "amr": "T", "amr_block_beg(2)": 10, "amr_block_end(2)": 30, "ib": "T", "num_ibs": 0, "fd_order": 2}
        ib.update({"num_particle_clouds": 1, "particle_cloud(1)%num_particles": 4, "particle_cloud(1)%radius": 0.01, "amr_subcycle": "T"})
        ib.update({"particle_cloud(1)%packing_method": 1, "particle_cloud(1)%mass": 1.0})
        validate_case_constraints({**ib, "particle_cloud(1)%moving_ibm": 1}, "simulation")
        with self.assertRaises(CaseConstraintError) as ctx:
            validate_case_constraints({**ib, "particle_cloud(1)%moving_ibm": 2}, "simulation")
        self.assertIn("amr_subcycle does not support force-driven particle clouds", str(ctx.exception))

    def test_subcycle_force_driven_ib(self):
        """A force-driven body may subcycle: its step impulse takes the fine faces after the substeps."""
        ib = {**self.AMR, **BASE_2D, "amr": "T", "amr_block_beg(2)": 10, "amr_block_end(2)": 30, "ib": "T", "num_ibs": 1, "fd_order": 2}
        ib.update({"patch_ib(1)%geometry": 2, "patch_ib(1)%x_centroid": 0.5, "patch_ib(1)%y_centroid": 0.5, "patch_ib(1)%radius": 0.05})
        validate_case_constraints({**ib, "amr_subcycle": "T", "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 1.0}, "simulation")

    def test_static_ib_nesting_depth(self):
        """Static nesting with ib stops at level 2: deeper fixed insets do not track the body."""
        ib = {**self.AMR, **BASE_2D, "amr": "T", "amr_block_beg(2)": 10, "amr_block_end(2)": 30, "ib": "T", "num_ibs": 1, "fd_order": 2}
        ib.update({"patch_ib(1)%geometry": 2, "patch_ib(1)%x_centroid": 0.5, "patch_ib(1)%y_centroid": 0.5, "patch_ib(1)%radius": 0.05})
        ib.update({"amr_max_blocks": 16, "amr_regrid_int": 0})
        validate_case_constraints({**ib, "amr_max_level": 2}, "simulation")
        with self.assertRaises(CaseConstraintError) as ctx:
            validate_case_constraints({**ib, "amr_max_level": 3}, "simulation")
        self.assertIn("with ib supports up to amr_max_level = 2", str(ctx.exception))

    def test_non_amr_untouched(self):
        q = dict(BASE)
        self.assertFalse(apply_amr_defaults(q))
        self.assertNotIn("amr_device_pack", q)


if __name__ == "__main__":
    unittest.main()


class TestMieGruneisenSelector(ConstraintTestCase):
    """fluid_pp(i)%eos = 'mie_gruneisen' requires its reference curve and forbids what it makes redundant."""

    MG = {
        "patch_icpp(1)%alpha_rho(1)": 8930.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "patch_icpp(1)%pres": 1.0e5,
        "fluid_pp(1)%eos": 3,
        "fluid_pp(1)%gamma": None,
        "fluid_pp(1)%pi_inf": None,
        "fluid_pp(1)%qv": None,
        "fluid_pp(1)%mg_rho0": 8930.0,
        "fluid_pp(1)%mg_c0": 3940.0,
        "fluid_pp(1)%mg_s": 1.49,
        "fluid_pp(1)%mg_gruneisen": 2.0,
    }

    def test_accepts_complete_curve(self):
        self.assertAccepts({**BASE, **self.MG})

    def test_scope_is_the_five_equation_riemann_path(self):
        base = {**BASE, **self.MG}
        self.assertAccepts({**base, "model_eqns": 3})
        self.assertRejects({**base, "model_eqns": 3, "relax": "T"}, "not supported with relax = T")
        self.assertRejects({**base, "igr": "T"}, "not supported with igr = T")
        self.assertRejects({**base, "particles_lagrange": "T"}, "not supported with particles_lagrange = T")
        self.assertAccepts({**base, "bc_x%beg": -5, "bc_x%end": -5})

    def test_requires_all_four_parameters(self):
        p = {**BASE, **self.MG}
        del p["fluid_pp(1)%mg_s"]
        self.assertRejects(p, "requires fluid_pp(1)%mg_{rho0, c0, s, gruneisen}")

    def test_rejects_parameters_under_stiffened_gas(self):
        self.assertRejects({**BASE, "fluid_pp(1)%mg_c0": 3940.0}, "only read when fluid_pp(1)%eos = 'mie_gruneisen'")

    def test_rejects_the_stiffened_gas_parameters(self):
        for k in ("gamma", "pi_inf"):
            self.assertRejects({**BASE, **self.MG, f"fluid_pp(1)%{k}": 1.0}, f"fluid_pp(1)%{k} is not read with eos = 'mie_gruneisen'")

    def test_initial_state_must_lie_inside_the_eos(self):
        # compressed to 10% above rho0 at 1 bar: p_ref far exceeds p, so Pi and with it rho e are negative
        bad = {**BASE, **self.MG, "patch_icpp(1)%alpha_rho(1)": 9800.0, "patch_icpp(1)%alpha(1)": 1.0, "patch_icpp(1)%pres": 1.0e5}
        self.assertRejects(bad, "starts fluid 1 outside its equation of state")
        self.assertAccepts({**BASE, **self.MG, "patch_icpp(1)%alpha_rho(1)": 8930.0, "patch_icpp(1)%alpha(1)": 1.0, "patch_icpp(1)%pres": 1.0e5})

    def test_temperature_output_needs_cv_and_t0(self):
        self.assertRejects({**BASE, **self.MG, "T_wrt": "T", "fluid_pp(1)%cv": 0.0}, "T_wrt = T needs fluid_pp(1)%cv > 0")
        self.assertRejects({**BASE, **self.MG, "T_wrt": "T", "fluid_pp(1)%cv": 400.0}, "needs fluid_pp(1)%mg_t0 > 0")
        self.assertAccepts({**BASE, **self.MG, "T_wrt": "T", "fluid_pp(1)%cv": 400.0, "fluid_pp(1)%mg_t0": 300.0})

    def test_zero_density_is_singular(self):
        self.assertRejects({**BASE, **self.MG, "patch_icpp(1)%alpha_rho(1)": 0.0, "patch_icpp(1)%alpha(1)": 1.0}, "outside its equation of state")

    def test_cubic_fit_has_a_maximum_compression(self):
        fit = {"fluid_pp(1)%mg_rho0": 1.0, "fluid_pp(1)%mg_c0": 1.0, "fluid_pp(1)%mg_s": 1.5, "fluid_pp(1)%mg_s2": 0.3, "fluid_pp(1)%mg_s3": 0.1}
        cubic = {**BASE, **self.MG, **fit, "patch_icpp(1)%alpha(1)": 1.0, "patch_icpp(1)%pres": 1.0}
        self.assertAccepts({**cubic, "patch_icpp(1)%alpha_rho(1)": 1.3})
        self.assertRejects({**cubic, "patch_icpp(1)%alpha_rho(1)": 1.7}, "maximum compression is exceeded")

    def test_pvrs_wave_speeds_are_refused(self):
        self.assertRejects({**BASE, **self.MG, "wave_speeds": 2}, "requires wave_speeds = 1")

    def test_gruneisen_slope_is_optional_and_owned(self):
        self.assertAccepts({**BASE, **self.MG, "fluid_pp(1)%mg_gruneisen_a": 0.5})
        self.assertRejects({**BASE, "fluid_pp(1)%mg_gruneisen_a": 0.5}, "fluid_pp(1)%mg_* are only read when fluid_pp(1)%eos = 'mie_gruneisen'")

    def test_ideal_gas_may_not_set_pi_inf(self):
        self.assertRejects({**BASE, "fluid_pp(1)%eos": 2, "fluid_pp(1)%pi_inf": 0.0}, "has no stiffness; do not set fluid_pp(1)%pi_inf")
        self.assertAccepts({**BASE, "fluid_pp(1)%eos": 2, "fluid_pp(1)%pi_inf": None, "fluid_pp(1)%qv": None})

    def test_rejects_slope_below_one(self):
        self.assertRejects({**BASE, **self.MG, "fluid_pp(1)%mg_s": 0.9}, "mg_s must be >= 1")


class TestJwlSelector(ConstraintTestCase):
    """fluid_pp(i)%eos = 'jwl' owns the six JWL parameters and nothing of the stiffened gas."""

    JWL = {
        "patch_icpp(1)%alpha_rho(1)": 1630.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "patch_icpp(1)%pres": 1.0e10,
        "fluid_pp(1)%eos": 4,
        "fluid_pp(1)%gamma": None,
        "fluid_pp(1)%pi_inf": None,
        "fluid_pp(1)%qv": None,
        "fluid_pp(1)%jwl_a": 3.712e11,
        "fluid_pp(1)%jwl_b": 3.231e9,
        "fluid_pp(1)%jwl_r1": 4.15,
        "fluid_pp(1)%jwl_r2": 0.95,
        "fluid_pp(1)%jwl_omega": 0.3,
        "fluid_pp(1)%jwl_rho0": 1630.0,
    }

    def test_accepts_complete_set(self):
        self.assertAccepts({**BASE, **self.JWL})

    def test_requires_all_six(self):
        p = {**BASE, **self.JWL}
        del p["fluid_pp(1)%jwl_omega"]
        self.assertRejects(p, "requires fluid_pp(1)%jwl_{a, b, r1, r2, omega, rho0}")

    def test_rejects_stiffened_gas_and_mg_parameters(self):
        self.assertRejects({**BASE, **self.JWL, "fluid_pp(1)%gamma": 2.5}, "fluid_pp(1)%gamma is not read with eos = 'jwl'")
        self.assertRejects({**BASE, **self.JWL, "fluid_pp(1)%pi_inf": 0.0}, "fluid_pp(1)%pi_inf is not read with eos = 'jwl'")
        # a sonic point: at ten times the reference density the JWL isentrope has dp/drho < 0 for these parameters
        self.assertRejects({**BASE, **self.JWL, "patch_icpp(1)%alpha_rho(1)": 16300.0, "patch_icpp(1)%pres": 1.0}, "outside its equation of state")
        self.assertRejects({**BASE, **self.JWL, "fluid_pp(1)%mg_c0": 1.0}, "fluid_pp(1)%mg_* are only read when fluid_pp(1)%eos = 'mie_gruneisen'")

    def test_requires_r1_above_r2(self):
        self.assertRejects({**BASE, **self.JWL, "fluid_pp(1)%jwl_r2": 5.0}, "jwl_r1 > jwl_r2 > 0")


class TestVinetSelector(ConstraintTestCase):
    """fluid_pp(i)%eos = 'vinet' owns the cold-curve parameters."""

    VINET = {
        "patch_icpp(1)%alpha_rho(1)": 8930.0,
        "patch_icpp(1)%alpha(1)": 1.0,
        "patch_icpp(1)%pres": 1.0e5,
        "fluid_pp(1)%eos": 5,
        "fluid_pp(1)%gamma": None,
        "fluid_pp(1)%pi_inf": None,
        "fluid_pp(1)%qv": None,
        "fluid_pp(1)%vinet_k0": 1.4e11,
        "fluid_pp(1)%vinet_k0p": 5.0,
        "fluid_pp(1)%vinet_rho0": 8930.0,
        "fluid_pp(1)%vinet_gruneisen": 2.0,
    }

    def test_accepts_and_requires(self):
        self.assertAccepts({**BASE, **self.VINET, "fluid_pp(1)%vinet_gruneisen_a": 0.5})
        p = {**BASE, **self.VINET}
        del p["fluid_pp(1)%vinet_k0p"]
        self.assertRejects(p, "requires fluid_pp(1)%vinet_{k0, k0p, rho0, gruneisen}")
        self.assertRejects({**BASE, **self.VINET, "fluid_pp(1)%vinet_k0p": 1.0}, "vinet_k0p must exceed 1")
        self.assertRejects({**BASE, **self.VINET, "fluid_pp(1)%mg_s2": 0.1}, "fluid_pp(1)%mg_* are only read when")
        for k in ("gamma", "pi_inf"):
            self.assertRejects({**BASE, **self.VINET, f"fluid_pp(1)%{k}": 1.0}, f"fluid_pp(1)%{k} is not read with eos = 'vinet'")

    def test_variable_gruneisen_is_read_by_the_initial_state_check(self):
        """vinet_gruneisen_a must reach _check_initial_states_inside_eos, not just eos.vinet_coefficients.

        At rho = rho0 (mu = 0, as test_accepts_and_requires uses) gruneisen_a has no effect by
        construction, so that test cannot catch a dropped gruneisen_a in the validator's dispatch.
        Here mu = 0.2 != 0 and the Gamma_G = gruneisen0 + gruneisen_a*mu term flips the verdict:
        with gruneisen_a wired in this state is accepted; with it dropped (gruneisen_a treated as 0,
        the pre-fix behaviour) rho e goes negative and the case is rejected.
        """
        case = {**BASE, **self.VINET, "patch_icpp(1)%alpha_rho(1)": 1.2 * self.VINET["fluid_pp(1)%vinet_rho0"], "fluid_pp(1)%vinet_gruneisen_a": -20.0}
        self.assertAccepts(case)


class TestGrcbcOutflowTargets(ConstraintTestCase):
    """grcbc_out and grcbc_vel_out relax toward targets that must actually be given.

    m_cbc.fpp computes L(adv%end) = c*(1 - Ma)*(pres - pres_out(dir))/Del_out(dir), on the beg and
    end sides alike, and adds only the NORMAL velocity, vel_out(dir, dir_idx(1)), where dir_idx(1)
    is 1 for x, 2 for y and 3 for z. Left unset, the relaxation pulls toward an undefined target and
    the boundary cell walks away: the failure surfaces tens of steps later as an ICFL abort with
    nothing naming the BC.
    """

    # grcbc_in is deliberately off: it is an independent switch that now demands the full inflow state
    # (#1854), and these tests exercise the outflow branch alone. A -7 boundary without grcbc_in is a
    # plain subsonic inflow, which is all the fixture needs on the far side.
    OUT = {"bc_x%beg": -7, "bc_x%end": -8, "bc_x%grcbc_out": "T"}

    def test_grcbc_out_requires_pres_out(self):
        self.assertRejects({**BASE_2D, **self.OUT}, "bc_x%pres_out must be specified")
        self.assertAccepts({**BASE_2D, **self.OUT, "bc_x%pres_out": 1.0})

    def test_grcbc_vel_out_requires_the_normal_component(self):
        p = {**BASE_2D, **self.OUT, "bc_x%pres_out": 1.0, "bc_x%grcbc_vel_out": "T"}
        self.assertRejects(p, "bc_x%vel_out(1) must be specified")
        self.assertAccepts({**p, "bc_x%vel_out(1)": 1.0})

    def test_transverse_components_are_not_required(self):
        """vel_out(2) is transverse at an x boundary; only grcbc_in's branch reads it, so demanding
        it here would reject a case that runs correctly."""
        p = {**BASE_2D, **self.OUT, "bc_x%pres_out": 1.0, "bc_x%grcbc_vel_out": "T", "bc_x%vel_out(1)": 1.0}
        self.assertAccepts(p)
        self.assertAccepts(
            {**p, "p": 50, "bc_z%beg": -1, "bc_z%end": -1, "z_domain%beg": 0.0, "z_domain%end": 1.0, "patch_icpp(1)%z_centroid": 0.5, "patch_icpp(1)%length_z": 1.0, "patch_icpp(1)%vel(3)": 0.0}
        )

    def test_the_required_component_follows_the_direction(self):
        """dir_idx(1) is 2 at a y boundary, so it is vel_out(2) that must be given, not vel_out(1)."""
        y = {**BASE_2D, "bc_y%beg": -7, "bc_y%end": -8, "bc_y%grcbc_out": "T", "bc_y%pres_out": 1.0, "bc_y%grcbc_vel_out": "T"}
        self.assertRejects(y, "bc_y%vel_out(2) must be specified")
        self.assertAccepts({**y, "bc_y%vel_out(2)": 0.0})


class TestImmersedBoundarySurfaceChemistry(ConstraintTestCase):
    """patch_ib surface injection, thermal condition and heterogeneous reaction.

    These used to live in m_checker.fpp. They are relations between case-file parameters, so
    they belong here: the Fortran copy could not be unit tested, and a constraint that is only
    exercised by running a full simulation is one that drifts. Only inj_species <= num_species
    stays in Fortran, because Cantera populates num_species at run time.
    """

    IB = {"ib": "T", "num_ibs": 1, "fd_order": 2, "patch_ib(1)%geometry": 2, "patch_ib(1)%x_centroid": 0.5, "patch_ib(1)%y_centroid": 0.5, "patch_ib(1)%radius": 0.1}

    def case(self, **patch):
        p = {**BASE_2D, **self.IB}
        p.update({f"patch_ib(1)%{k}": v for k, v in patch.items()})
        if patch.get("inj_radius", 0) > 0:
            p.setdefault("patch_ib(1)%inj_center(1)", 0.1)  # a port needs an axis
        return p

    def test_ranges_are_enforced(self):
        self.assertRejects(self.case(thermal_bc=4), "thermal_bc must be 0, 1, 2 or 3")
        self.assertRejects(self.case(surface_reaction=2), "surface_reaction must be 0 or 1")
        self.assertRejects(self.case(inj_species=-1), "inj_species must be >= 0")

    def test_an_isothermal_wall_needs_a_conduction_path(self):
        conducting = {"fluid_pp(1)%k_therm": 1.0e-3, "fluid_pp(1)%cv": 1.0}
        self.assertRejects(self.case(thermal_bc=1, Twall=1200.0), "requires chemistry = T or fluid_pp(1)%k_therm > 0")
        self.assertAccepts({**self.case(thermal_bc=1, Twall=1200.0), "chemistry": "T"})
        self.assertAccepts({**self.case(thermal_bc=1, Twall=50.0), **conducting})
        self.assertRejects({**self.case(thermal_bc=1, Twall=0.0), **conducting}, "Twall must be positive")
        self.assertRejects({**self.case(thermal_bc=1, Twall=1.0), **conducting, "num_fluids": 2}, "requires num_fluids = 1")
        self.assertRejects({**self.case(thermal_bc=2), **conducting}, "thermal_bc = 2 requires chemistry = T")

    def test_an_injected_fluid_needs_a_blowing_5eq_or_6eq_surface(self):
        """inj_fluid fills the port's ghost cells with that fluid at inj_rho, so it needs blowing, a density and the 5-eq model."""
        two = {"num_fluids": 2, "model_eqns": 2}
        ok = self.case(v_blow=1.0, inj_fluid=2, inj_rho=1000.0)
        self.assertAccepts({**ok, **two})
        self.assertAccepts({**ok, **two, "patch_ib(1)%slip": "T", "patch_ib(1)%inj_radius": 0.05, "patch_ib(1)%inj_center(1)": 0.1})
        self.assertRejects({**ok, **two, "patch_ib(1)%inj_fluid": 3}, "inj_fluid must be in [1, num_fluids]")
        self.assertRejects({**ok, **two, "patch_ib(1)%v_blow": 0.0}, "inj_fluid requires v_blow > 0")
        self.assertRejects({**ok, **two, "patch_ib(1)%inj_rho": 0.0}, "inj_fluid requires inj_rho > 0")
        self.assertAccepts({**ok, **two, "model_eqns": 3})
        self.assertRejects({**ok, **two, "model_eqns": 1}, "inj_fluid requires model_eqns = 2 or 3")
        self.assertRejects({**ok, **two, "chemistry": "T"}, "inj_fluid is not supported with chemistry")
        self.assertRejects({**ok, **two, "surface_tension": "T"}, "not supported with bubbles_euler, surface_tension")

    def test_an_injection_port_needs_blowing(self):
        self.assertRejects(self.case(inj_radius=-1.0), "inj_radius must be >= 0")
        self.assertRejects(self.case(inj_radius=0.05), "inj_radius > 0 requires v_blow > 0")
        self.assertAccepts(self.case(inj_radius=0.05, v_blow=1.0))
        self.assertRejects({**self.case(inj_radius=0.05, v_blow=1.0), "patch_ib(1)%inj_center(1)": 0.0}, "requires a nonzero inj_center")

    def test_a_port_profile_or_swirl_needs_a_port(self):
        port = self.case(inj_radius=0.05, v_blow=1.0)
        self.assertAccepts({**port, "patch_ib(1)%inj_profile": 1})
        self.assertRejects({**port, "patch_ib(1)%inj_profile": 3}, "inj_profile must be 0, 1 or 2")
        self.assertRejects({**self.case(v_blow=1.0), "patch_ib(1)%inj_profile": 2}, "inj_profile requires inj_radius > 0")
        self.assertRejects({**self.case(v_blow=1.0), "patch_ib(1)%inj_swirl": 1.0}, "inj_swirl requires inj_radius > 0")
        self.assertRejects({**port, "patch_ib(1)%inj_swirl": 1.0}, "inj_swirl requires a 3D case")

    def test_a_thermal_condition_on_an_injecting_surface_is_refused(self):
        """An injecting surface bypasses the reconstruction entirely, so the two cannot combine."""
        self.assertRejects(
            {**self.case(thermal_bc=1, Twall=1200.0, inj_species=1), "chemistry": "T"},
            "thermal_bc /= 0 cannot be combined with inj_species > 0",
        )

    def test_twall_must_lie_in_the_tabulated_range(self):
        """Not merely positive: outside the NASA fit range the thermodynamic evaluation is
        extrapolating, and the ghost reconstruction can only hand such a value straight back."""
        self.assertRejects({**self.case(thermal_bc=1, Twall=50.0), "chemistry": "T"}, "Twall must be within")
        self.assertRejects({**self.case(thermal_bc=1, Twall=9000.0), "chemistry": "T"}, "Twall must be within")
        self.assertAccepts({**self.case(thermal_bc=1, Twall=210.0), "chemistry": "T"})

    def test_a_thermal_layer_needs_a_thermal_wall_on_a_circle_or_sphere(self):
        hot = {**self.case(thermal_bc=1, Twall=1200.0, thermal_layer=1.0e-3), "chemistry": "T"}
        self.assertAccepts(hot)
        self.assertRejects({**self.case(thermal_layer=1.0e-3), "chemistry": "T"}, "thermal_layer > 0 requires thermal_bc = 1, 2 or 3")
        lumped = {**self.case(thermal_bc=3, Twall=300.0, rho_solid=1800.0, cp_solid=700.0, thermal_layer=1.0e-3), "chemistry": "T"}
        self.assertAccepts(lumped)
        conducting = {"fluid_pp(1)%k_therm": 1.0e-3, "fluid_pp(1)%cv": 1.0}
        self.assertRejects({**self.case(thermal_bc=1, Twall=300.0, thermal_layer=1.0e-3), **conducting}, "thermal_layer > 0 requires chemistry = T")
        self.assertRejects({**hot, "patch_ib(1)%geometry": 3, "patch_ib(1)%length_x": 0.1, "patch_ib(1)%length_y": 0.1}, "requires a circle (geometry 2) or sphere")
        self.assertRejects({**hot, "patch_ib(1)%thermal_layer": -1.0}, "thermal_layer must be >= 0")

    def test_a_bc2_thermal_layer_needs_a_valid_reference_temperature(self):
        circle = {**self.case(thermal_bc=2, surface_reaction=1), "chemistry": "T", "cantera_file": "h2o2.yaml", "surface_cantera_file": "s.yaml", "surface_phase": "surf"}
        sphere = {**circle, **TestCylinderAxis.BASE_3D, "patch_icpp(1)%geometry": 9, "patch_ib(1)%geometry": 8, "patch_ib(1)%z_centroid": 0.5}
        for stage in ("pre_process", "simulation"):
            for body in (circle, sphere):
                for twall in (200.0, 1200.0, 5000.0):
                    with self.subTest(stage=stage, geometry=body["patch_ib(1)%geometry"], twall=twall):
                        validate_case_constraints({**body, "patch_ib(1)%thermal_layer": 1.0e-3, "patch_ib(1)%Twall": twall}, stage)
            layer = {**circle, "patch_ib(1)%thermal_layer": 1.0e-3}
            for twall in (None, 0.0, 199.0, 5001.0, math.nan, math.inf, -math.inf):
                with self.subTest(stage=stage, twall=twall), self.assertRaisesRegex(CaseConstraintError, "Twall must be finite and within"):
                    validate_case_constraints(layer if twall is None else {**layer, "patch_ib(1)%Twall": twall}, stage)
            zero_layer = {**circle, "patch_ib(1)%thermal_layer": 0.0}
            validate_case_constraints(zero_layer, stage)
            validate_case_constraints({**zero_layer, "patch_ib(1)%Twall": 100.0}, stage)
            with self.assertRaisesRegex(CaseConstraintError, "thermal_bc = 2 requires surface_reaction = 1"):
                validate_case_constraints({**layer, "patch_ib(1)%Twall": 1200.0, "patch_ib(1)%surface_reaction": 0}, stage)

    def test_surface_output_needs_chemistry(self):
        self.assertRejects({**self.case(thermal_bc=1, Twall=1200.0), "ib_surface_wrt": "T"}, "ib_surface_wrt requires ib and chemistry")
        self.assertAccepts({**self.case(thermal_bc=1, Twall=1200.0), "chemistry": "T", "ib_surface_wrt": "T"})

    def test_heat_output_needs_chemistry_and_face_fluxes(self):
        body = {**self.case(thermal_bc=1, Twall=1200.0), "chemistry": "T", "ib_heat_wrt": "T"}
        self.assertAccepts(body)
        self.assertRejects({**body, "chemistry": "F"}, "ib_heat_wrt requires ib and chemistry")
        self.assertRejects({**body, "igr": "T"}, "IGR does not support the immersed boundary method")
        self.assertRejects({**body, "cyl_coord": "T"}, "require Cartesian coordinates")
        self.assertAccepts({**body, "patch_ib(1)%moving_ibm": 1})
        self.assertRejects({**body, "patch_ib(1)%moving_ibm": 1, "amr": "T"}, "ib_heat_wrt and ib_surface_wrt with a moving immersed boundary are not supported with amr")

    def test_uncover_fill_needs_hllc_cartesian_two_equation(self):
        body = {**self.case(), "ib_uncover_fill": "T", "patch_ib(1)%moving_ibm": 1}
        self.assertAccepts(body)
        self.assertRejects({**body, "riemann_solver": 1}, "ib_uncover_fill requires riemann_solver = 2")

    def test_ib_forces_are_accepted_with_dual_pass_hypoelastic_hlld(self):
        """Its two anchored flux sets are both read by the IB force, so state output and moving bodies are legal."""
        hypo = {**self.case(), "hypoelasticity": "T", "riemann_solver": 4, "num_fluids": 2, "ib_state_wrt": "T"}
        self.assertAccepts(hypo)
        self.assertAccepts({**hypo, "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 1.0})

    def test_a_lumped_cylinder_cannot_be_longer_than_the_domain(self):
        """The lumped mass is rho_solid times the body's volume, which a cylinder longer than the domain does not have inside it."""
        body = {
            **self.case(thermal_bc=3, Twall=1200.0, rho_solid=1800.0, cp_solid=700.0),
            "chemistry": "T",
            "patch_ib(1)%geometry": 10,
            "patch_ib(1)%length_z": 0.5,
            "z_domain%beg": 0.0,
            "z_domain%end": 1.0,
        }
        self.assertRejects({**body, "patch_ib(1)%length_z": 1.5}, "length_z must not exceed the domain")

    def test_a_lumped_body_needs_its_heat_capacity_and_shape(self):
        body = {**self.case(thermal_bc=3, Twall=1200.0, rho_solid=1800.0, cp_solid=700.0), "chemistry": "T"}
        self.assertAccepts(body)
        self.assertRejects({**body, "patch_ib(1)%cp_solid": 0.0}, "cp_solid must be > 0 when thermal_bc = 3")
        self.assertRejects({**body, "patch_ib(1)%rho_solid": 0.0}, "rho_solid must be > 0 when thermal_bc = 3")
        self.assertRejects({**body, "patch_ib(1)%Twall": 50.0}, "Twall must be within")
        self.assertRejects({**body, "patch_ib(1)%geometry": 3, "patch_ib(1)%length_x": 0.1, "patch_ib(1)%length_y": 0.1}, "requires a circle (2), sphere (8) or cylinder (10)")
        self.assertRejects({**body, "chemistry": "F"}, "thermal_bc = 3 requires chemistry = T")
        self.assertRejects({**body, "igr": "T"}, "IGR does not support the immersed boundary method")
        self.assertRejects({**body, "patch_ib(1)%moving_ibm": 1}, "thermal_bc = 3 requires moving_ibm = 0")

    def test_a_lumped_body_radiates_only_with_a_sink_temperature(self):
        body = {**self.case(thermal_bc=3, Twall=1200.0, rho_solid=1800.0, cp_solid=700.0), "chemistry": "T"}
        self.assertRejects({**body, "patch_ib(1)%emissivity": 0.9}, "T_rad must be > 0 when emissivity > 0")
        self.assertRejects({**body, "patch_ib(1)%emissivity": 1.5, "patch_ib(1)%T_rad": 300.0}, "emissivity must be in [0, 1]")
        self.assertAccepts({**body, "patch_ib(1)%emissivity": 0.9, "patch_ib(1)%T_rad": 300.0, "patch_ib(1)%heat_power": 5.0})
        self.assertRejects({**body, "patch_ib(1)%emissivity": 0.9, "patch_ib(1)%T_rad": 1e10}, "T_rad**4 must fit in single precision")

    def test_a_reacting_surface_radiates_only_with_valid_inputs(self):
        body = {**self.case(thermal_bc=2, surface_reaction=1), "chemistry": "T", "surface_cantera_file": "surface.yaml", "surface_phase": "surface"}
        emissivity, bath = "patch_ib(1)%emissivity", "patch_ib(1)%T_rad"
        self.assertAccepts(body)
        self.assertAccepts({**body, emissivity: 0.8, bath: 300.0})
        for invalid in (-0.1, 1.1, float("nan"), float("inf")):
            self.assertRejects({**body, emissivity: invalid, bath: 300.0}, "emissivity must be in [0, 1]")
        for invalid in (0.0, -1.0, float("nan"), float("inf")):
            self.assertRejects({**body, emissivity: 0.8, bath: invalid}, "T_rad must be > 0")
        self.assertRejects({**body, emissivity: 0.8, bath: 1e10}, "T_rad**4 must fit in single precision")

    def test_a_wall_column_needs_a_fixed_inert_isothermal_circle_or_sphere(self):
        col = {
            **self.case(thermal_bc=1, Twall=300.0, wall_column="T", wall_column_len=1.0e-3),
            "chemistry": "T",
            "chem_params%diffusion": "T",
            "cfl_adap_dt": "T",
        }
        self.assertAccepts(col)
        self.assertRejects({**col, "patch_ib(1)%thermal_bc": 3, "patch_ib(1)%rho_solid": 1.0, "patch_ib(1)%cp_solid": 1.0}, "wall_column requires thermal_bc = 1")
        self.assertRejects({**col, "patch_ib(1)%surface_reaction": 1, "surface_cantera_file": "s.yaml", "surface_phase": "surf"}, "requires surface_reaction = 0")
        self.assertRejects({**col, "patch_ib(1)%moving_ibm": 2}, "requires every immersed boundary to be fixed")
        self.assertRejects({**col, "chem_params%diffusion": "F"}, "requires chemistry = T and chem_params%diffusion = T")
        self.assertRejects({**col, "chem_params%transport_model": 2}, "requires chem_params%transport_model = 1")
        self.assertRejects({**col, "cfl_adap_dt": "F"}, "requires cfl_adap_dt or cfl_const_dt")
        self.assertRejects({**col, "wall_column_dt_frac": 2.0}, "wall_column_dt_frac must be in (0, 1]")
        self.assertRejects({**col, "wall_column_dt_frac": 0.0}, "wall_column_dt_frac must be in (0, 1]")
        self.assertRejects({**col, "patch_ib(1)%wall_column_len": -1.0}, "wall_column_len must be >= 0")

    def test_the_energy_balance_needs_a_reacting_surface(self):
        self.assertRejects({**self.case(thermal_bc=2), "chemistry": "T"}, "thermal_bc = 2 requires surface_reaction = 1")
        self.assertAccepts({**self.case(thermal_bc=2, surface_reaction=1), "chemistry": "T", "surface_cantera_file": "s.yaml", "surface_phase": "surf"})

    def test_a_reacting_surface_needs_chemistry_and_no_injection(self):
        self.assertRejects(self.case(surface_reaction=1), "surface_reaction = 1 requires chemistry = T")
        self.assertRejects({**self.case(surface_reaction=1), "chemistry": "F"}, "surface_reaction = 1 requires chemistry = T")
        self.assertRejects(
            {**self.case(surface_reaction=1, inj_species=1), "chemistry": "T"},
            "surface_reaction = 1 cannot be combined with inj_species > 0",
        )

    def test_a_reacting_surface_needs_a_surface_mechanism(self):
        """Without one the generated surface module returns zero rates, a silently inert wall."""
        reacting = {**self.case(surface_reaction=1), "chemistry": "T"}
        self.assertRejects(reacting, "requires surface_cantera_file and surface_phase")
        self.assertRejects({**reacting, "surface_cantera_file": "s.yaml"}, "requires surface_cantera_file and surface_phase")
        self.assertAccepts({**reacting, "surface_cantera_file": "s.yaml", "surface_phase": "surf"})

    def test_slip_ccst_needs_a_plain_five_equation_flow(self):
        """ib_slip_ccst holds the total enthalpy of a gamma-law or stiffened-gas gas across a slip wall (not at its blowing ghosts)."""
        ccst = {**self.case(slip="T"), "ib_slip_ccst": "T"}
        self.assertAccepts(ccst)
        self.assertRejects({**self.case(slip="T"), "ib": "F", "ib_slip_ccst": "T"}, "ib_slip_ccst requires ib to be enabled")
        self.assertRejects({**ccst, "model_eqns": 3}, "ib_slip_ccst requires model_eqns = 2")
        self.assertRejects({**ccst, "chemistry": "T"}, "ib_slip_ccst is not supported with chemistry")
        self.assertRejects({**ccst, "bubbles_euler": "T"}, "ib_slip_ccst is not supported with bubbles_euler")
        self.assertRejects({**ccst, "ib_second_order_vel": "T"}, "does not combine with ib_second_order_vel")
        self.assertAccepts({**ccst, "patch_ib(1)%v_blow": 1.0, "patch_ib(1)%inj_radius": 0.05, "patch_ib(1)%inj_center(1)": 0.1})

    def test_a_flux_wall_needs_a_fixed_non_blowing_reacting_or_no_slip_surface(self):
        """ib_flux_wall replaces the face fluxes of fixed, non-blowing reacting bodies by the surface solve's rates, and those of
        fixed, no-slip, non-blowing inert bodies by none."""
        mech = {"chemistry": "T", "surface_cantera_file": "s.yaml", "surface_phase": "surf", "ib_flux_wall": "T"}
        flux = {**self.case(surface_reaction=1), **mech}
        self.assertAccepts(flux)
        self.assertRejects({**flux, "ib": "F"}, "ib_flux_wall requires ib")
        self.assertRejects({**flux, "igr": "T"}, "ib_flux_wall is not supported with igr")
        self.assertRejects({**flux, "model_eqns": 3}, "ib_flux_wall requires model_eqns = 2")
        self.assertRejects({**flux, "num_fluids": 2}, "ib_flux_wall with chemistry requires num_fluids = 1")
        self.assertRejects({**flux, "riemann_solver": 1}, "ib_flux_wall requires riemann_solver = 2 (HLLC)")
        self.assertRejects({**flux, "cyl_coord": "T"}, "ib_flux_wall requires Cartesian coordinates")
        self.assertRejects({**flux, "num_particle_clouds": 1}, "ib_flux_wall is not supported with particle clouds")
        self.assertAccepts({**self.case(), **mech})
        self.assertRejects({**self.case(slip="T"), **mech}, "ib_flux_wall requires a patch_ib with surface_reaction = 1, a no-slip one not blowing over its whole surface, or one with inj_fluid")
        self.assertRejects({**self.case(v_blow=1.0), **mech}, "ib_flux_wall requires a patch_ib with surface_reaction = 1, a no-slip one not blowing over its whole surface, or one with inj_fluid")
        self.assertAccepts({**self.case(v_blow=1.0, inj_radius=0.05), **mech})
        self.assertRejects({**flux, "patch_ib(1)%moving_ibm": 1}, "ib_flux_wall requires every immersed boundary to be fixed")
        self.assertRejects({**flux, "hypoelasticity": "T"}, "ib_flux_wall is not supported with hypoelasticity")
        second = {**flux, "num_ibs": 2, **{k.replace("patch_ib(1)", "patch_ib(2)"): v for k, v in flux.items() if k.startswith("patch_ib(1)%") and "surface_reaction" not in k}}
        self.assertAccepts(second)
        self.assertRejects({**second, "patch_ib(2)%moving_ibm": 1}, "ib_flux_wall requires every immersed boundary to be fixed")
        self.assertRejects({**flux, "patch_ib(1)%v_blow": 1.0}, "reacting patch_ib(1) cannot also blow")

    def test_a_flux_wall_carries_an_injected_fluid_without_chemistry(self):
        """Without chemistry, ib_flux_wall sets an inj_fluid port's faces to the injected fluid's fluxes (any number of fluids)."""
        inj = {**self.case(v_blow=1.0, inj_fluid=2, inj_rho=1000.0, inj_radius=0.05), "num_fluids": 2, "ib_flux_wall": "T"}
        self.assertAccepts(inj)
        self.assertAccepts({**inj, "patch_ib(1)%slip": "T"})
        self.assertRejects(
            {**inj, "patch_ib(1)%inj_fluid": 0, "patch_ib(1)%slip": "T"},
            "ib_flux_wall requires a patch_ib with surface_reaction = 1, a no-slip one not blowing over its whole surface, or one with inj_fluid",
        )
        self.assertRejects({**inj, "surface_tension": "T"}, "ib_flux_wall is not supported with bubbles_euler, surface_tension or mhd")
        self.assertRejects({**inj, "riemann_solver": 1}, "ib_flux_wall requires riemann_solver = 2 (HLLC)")

    def test_a_port_flow_control_needs_a_flux_wall_port(self):
        """inj_tau scales a flux-wall port's blowing speed to hold its mass flow, so it needs that port."""
        inj = {**self.case(v_blow=1.0, inj_fluid=2, inj_rho=1000.0, inj_radius=0.05), "num_fluids": 2, "ib_flux_wall": "T"}
        self.assertAccepts({**inj, "patch_ib(1)%inj_tau": 1.0e-6})
        self.assertRejects({**inj, "patch_ib(1)%inj_tau": -1.0}, "inj_tau must be >= 0")
        self.assertRejects({**inj, "ib_flux_wall": "F", "patch_ib(1)%inj_tau": 1.0e-6}, "inj_tau requires ib_flux_wall")
        self.assertRejects({**inj, "patch_ib(1)%inj_fluid": 0, "patch_ib(1)%inj_tau": 1.0e-6}, "inj_tau requires inj_fluid > 0")

    def test_the_twall_window_is_read_from_m_constants(self):
        """The bound must track the Fortran parameter the solver actually clamps to, or the two
        drift and a case the validator accepts is one the reconstruction cannot represent."""
        from mfc.params.namelist_parser import get_fortran_real_constants

        window = get_fortran_real_constants()
        self.assertEqual(window.get("T_surface_min"), 200.0)
        self.assertEqual(window.get("T_surface_max"), 5000.0)


class TestHeatConduction(ConstraintTestCase):
    """Fourier heat conduction input rules. MFC is run through ./mfc.sh, so these live only here --
    there is no Fortran-side duplicate. fluid_pp(i)%k_therm must be non-negative, a positive value
    needs cv > 0, a supported EOS and model_eqns 2 or 3, and heat_conduction (derived as any
    k_therm > 0, not itself a case parameter) is incompatible with igr and with chemistry."""

    GOOD = {**BASE, "fluid_pp(1)%k_therm": 1.0, "fluid_pp(1)%cv": 1.0}

    def test_rejects_negative_k_therm(self):
        self.assertRejects({**BASE, "fluid_pp(1)%k_therm": -1.0}, "fluid_pp(1)%k_therm must be non-negative")

    def test_accepts_zero_k_therm_without_cv(self):
        """k_therm = 0 is the default (heat conduction off); it must not demand cv."""
        self.assertAccepts({**BASE, "fluid_pp(1)%k_therm": 0.0})

    def test_rejects_missing_cv(self):
        self.assertRejects({**BASE, "fluid_pp(1)%k_therm": 1.0}, "fluid_pp(1)%cv must be positive when fluid_pp(1)%k_therm is set")

    def test_rejects_zero_cv(self):
        self.assertRejects({**self.GOOD, "fluid_pp(1)%cv": 0.0}, "fluid_pp(1)%cv must be positive when fluid_pp(1)%k_therm is set")

    def test_rejects_mie_gruneisen_eos(self):
        self.assertRejects({**self.GOOD, "fluid_pp(1)%eos": 3}, "heat conduction supports only the stiffened-gas and ideal-gas equations of state")

    def test_accepts_ideal_gas_eos(self):
        self.assertAccepts({**self.GOOD, "fluid_pp(1)%eos": 2, "fluid_pp(1)%pi_inf": None})

    def test_rejects_gamma_law(self):
        self.assertRejects({**self.GOOD, "model_eqns": 1}, "heat conduction requires model_eqns = 2 (5-equation) or model_eqns = 3 (6-equation)")

    def test_rejects_with_igr(self):
        self.assertRejects({**self.GOOD, "igr": "T"}, "heat conduction is not supported with igr")

    def test_rejects_with_chemistry(self):
        self.assertRejects({**CHEMISTRY, "fluid_pp(1)%k_therm": 1.0, "fluid_pp(1)%cv": 1.0}, "heat conduction is not supported with chemistry")

    def test_accepts_valid_configuration(self):
        self.assertAccepts(self.GOOD)

    def test_accepts_isothermal_wall_with_conduction(self):
        """Isothermal walls need a heat-conduction path; Fourier conduction is one, so this must not
        demand chemistry. Regression for a gate that made the wall flux unreachable via ./mfc.sh."""
        self.assertAccepts({**self.GOOD, "bc_x%beg": -16, "bc_x%end": -16, "bc_x%isothermal_in": "T", "bc_x%Twall_in": 300.0})

    def test_rejects_isothermal_wall_without_any_heat_path(self):
        """No conduction and no chemistry means there is nothing to evaluate the wall flux with."""
        self.assertRejects(
            {**BASE, "bc_x%beg": -16, "bc_x%end": -16, "bc_x%isothermal_in": "T", "bc_x%Twall_in": 300.0},
            "requires a heat-conduction path",
        )


class TestSimData(ConstraintTestCase):
    """sim_data's interface and energy writers assume a 3D two-fluid 5- or 6-equation case."""

    GOOD = {
        **BASE_2D,
        **{k: v for k, v in TWO_FLUID.items() if k not in BASE},
        "num_fluids": 2,
        "p": 50,
        "bc_z%beg": -1,
        "bc_z%end": -1,
        "z_domain%beg": 0.0,
        "z_domain%end": 1.0,
        "patch_icpp(1)%z_centroid": 0.5,
        "patch_icpp(1)%length_z": 1.0,
        "patch_icpp(1)%vel(3)": 0.0,
        "rho_wrt": "T",
        "sim_data": "T",
    }

    def errors_for(self, params) -> str:
        """Validate at the post_process stage, where sim_data is read."""
        validator = CaseValidator(dict(params))
        try:
            validator.validate("post_process")
        except CaseConstraintError as exc:
            return str(exc)
        return ""

    def test_accepts_3d_two_fluid(self):
        self.assertAccepts(self.GOOD)

    def test_accepts_six_equation(self):
        self.assertAccepts({**self.GOOD, "model_eqns": 3})

    def test_rejects_2d(self):
        self.assertRejects({**self.GOOD, "p": 0}, "sim_data requires p > 0 (3D)")

    def test_rejects_one_fluid(self):
        self.assertRejects({**self.GOOD, "num_fluids": 1}, "sim_data requires num_fluids = 2")

    def test_rejects_gamma_law(self):
        self.assertRejects({**self.GOOD, "model_eqns": 1}, "sim_data requires model_eqns = 2 or 3")

    def test_accepts_amr(self):
        """With amr both writers read level 0, the fine solution restricted into it."""
        self.assertAccepts({**self.GOOD, "amr": "T"})

    def test_not_tripped_when_disabled(self):
        self.assertAccepts({**BASE_2D, "rho_wrt": "T", "sim_data": "F"})


# A minimal 2D Lagrangian particle case satisfying every particle constraint.
PARTICLES = {
    **BASE_2D,
    "bc_x%beg": -3,
    "bc_x%end": -3,
    "bc_y%beg": -3,
    "bc_y%end": -3,
    "parallel_io": "T",
    "fd_order": 2,
    "particles_lagrange": "T",
    "particle_params%coupling": 2,
    "particle_params%nparticles_glb": 10,
    "particle_params%interpolation_order": 2,
    "particle_params%charwidth": 0.01,
    "particle_params%valmaxvoid": 0.9,
    "particle_params%qs_force": 3,
    "particle_params%added_mass_force": 1,
    "particle_params%pressure_gradient_force": "T",
    "particle_params%mu_ref(1)": 1.8e-5,
    "particle_pp%rho0ref_particle": 2500.0,
}


class TestBubblesLagrange(ConstraintTestCase):
    def test_restart_requires_parallel_io(self):
        self.assertRejects({**BASE_2D, "bubbles_lagrange": "T", "parallel_io": "F", "t_step_start": 10}, "bubbles_lagrange restarts require parallel_io = T")


class TestParticlesLagrange(ConstraintTestCase):
    def test_valid_case_accepted(self):
        self.assertAccepts(PARTICLES)

    def test_not_with_bubbles_lagrange(self):
        self.assertRejects({**PARTICLES, "bubbles_lagrange": "T"}, "cannot both be enabled")

    def test_requires_2d(self):
        self.assertRejects({**PARTICLES, "n": 0}, "requires at least 2D")

    def test_not_with_igr(self):
        self.assertRejects({**PARTICLES, "igr": "T"}, "not compatible with igr")

    def test_requires_5eq(self):
        self.assertRejects({**PARTICLES, "model_eqns": 3}, "requires model_eqns = 2")

    def test_serial_io_accepted(self):
        self.assertAccepts({**PARTICLES, "parallel_io": "F"})

    def test_restart_with_serial_io_accepted(self):
        self.assertAccepts({**PARTICLES, "parallel_io": "F", "t_step_start": 10})

    def test_lag_db_wrt_requires_parallel_io(self):
        self.assertRejects({**PARTICLES, "parallel_io": "F", "lag_db_wrt": "T"}, "lag_db_wrt requires parallel_io = T")

    def test_coupling(self):
        self.assertRejects({**PARTICLES, "particle_params%coupling": 3}, "coupling must be one_way")

    def test_qs_force_range(self):
        self.assertRejects({**PARTICLES, "particle_params%qs_force": 4}, "qs_force must be 0")

    def test_added_mass_force_range(self):
        self.assertRejects({**PARTICLES, "particle_params%added_mass_force": 2}, "added_mass_force must be 0")

    def test_nparticles_glb_positive(self):
        self.assertRejects({**PARTICLES, "particle_params%nparticles_glb": 0}, "nparticles_glb must be positive")

    def test_interpolation_order_even(self):
        self.assertRejects({**PARTICLES, "particle_params%interpolation_order": 3}, "positive even integer")

    def test_cyl_coord_rejected(self):
        self.assertRejects({**PARTICLES, "cyl_coord": "T"}, "does not support cyl_coord")

    def test_added_mass_needs_two_way(self):
        self.assertRejects({**PARTICLES, "particle_params%coupling": 1}, "added_mass_force requires coupling = two_way")
        self.assertAccepts({**PARTICLES, "particle_params%coupling": 1, "particle_params%added_mass_force": 0})

    def test_qs_fluct_needs_qs_force(self):
        self.assertRejects({**PARTICLES, "particle_params%qs_fluct_force": "T", "particle_params%qs_force": 0}, "qs_fluct_force requires qs_force > 0")
        self.assertAccepts({**PARTICLES, "particle_params%qs_fluct_force": "T"})

    def test_two_way_needs_pressure_gradient_force(self):
        self.assertRejects({**PARTICLES, "particle_params%pressure_gradient_force": "F", "particle_params%added_mass_force": 0}, "requires particle_params%pressure_gradient_force = T")

    def test_not_with_bubbles_euler_or_ib(self):
        self.assertRejects({**PARTICLES, "bubbles_euler": "T"}, "not supported with bubbles_euler = T")
        self.assertRejects({**PARTICLES, "ib": "T"}, "not supported with ib = T")

    def test_no_body_forces(self):
        self.assertRejects({**PARTICLES, "bf_y": "T"}, "does not support body forces")

    def test_load_balance(self):
        balanced = {**PARTICLES, "parallel_io": "T", "particle_params%load_balance": "T"}
        self.assertAccepts(balanced)
        self.assertRejects({**balanced, "particles_lagrange": "F"}, "load_balance requires particles_lagrange = T")
        self.assertRejects({**balanced, "parallel_io": "F"}, "load_balance requires parallel_io = T")
        for flag in ("amr", "proj_method", "file_per_process"):
            self.assertRejects({**balanced, flag: "T"}, f"load_balance is not supported with {flag} = T")
        self.assertRejects({**balanced, "num_bc_patches": 1}, "not supported with boundary patches")
        self.assertRejects({**balanced, "bc_x%beg": -17}, "not supported with boundary patches")

    def test_no_bubble_outputs(self):
        for flag in ("lag_rvel_wrt", "lag_mg_wrt", "lag_betaT_wrt", "lag_betaC_wrt"):
            self.assertRejects({**PARTICLES, flag: "T"}, f"{flag} is a bubble output")
        self.assertAccepts({**PARTICLES, "lag_rad_wrt": "T", "lag_vel_wrt": "T", "lag_voidfrac_wrt": "T"})

    def test_particle_heat_transfer(self):
        params = {**PARTICLES, "particle_pp%cp_particle": 840.0, "particle_pp%T0_particle": 296.4, "fluid_pp(1)%cv": 717.5, "particle_params%qs_force": 0}
        params.pop("fluid_pp(1)%pi_inf")
        params["fluid_pp(1)%eos"] = CONSTRAINTS["fluid_pp(1)%eos"]["names"]["ideal_gas"]
        for model in range(1, 6):
            params["particle_params%heat_transfer"] = model
            self.assertAccepts(params)
        for key in ("particle_pp%cp_particle", "particle_pp%T0_particle", "fluid_pp(1)%cv", "particle_params%Pr", "particle_params%mu_ref(1)"):
            self.assertRejects({**params, key: 0.0}, "must be positive")
        self.assertRejects({**params, "particle_params%heat_transfer": 6}, "heat_transfer must be")
        self.assertRejects({**params, "num_fluids": 2}, "one nonreacting ideal gas")

    def test_particle_temperature_output(self):
        params = {**PARTICLES, "rho_wrt": "T", "lag_temp_wrt": "T", "particle_params%heat_transfer": 1}
        CaseValidator(params).validate("post_process")
        for invalid in ({"particles_lagrange": "F"}, {"particle_params%heat_transfer": 0}, {"particle_params%heat_transfer": 6}):
            with self.subTest(invalid=invalid), self.assertRaisesRegex(CaseConstraintError, "lag_temp_wrt requires"):
                CaseValidator({**params, **invalid}).validate("post_process")
        self.assertRejects({**PARTICLES, "lag_temp_wrt": "T"}, "lag_temp_wrt requires")

    def test_rho0ref_particle_positive(self):
        params = {k: v for k, v in PARTICLES.items() if k != "particle_pp%rho0ref_particle"}
        self.assertRejects(params, "rho0ref_particle must be positive")
        self.assertRejects({**PARTICLES, "particle_pp%rho0ref_particle": 0.0}, "rho0ref_particle must be positive")

    def test_lag_voidfrac_wrt_needs_particles(self):
        self.assertRejects({**BASE_2D, "lag_voidfrac_wrt": "T"}, "lag_voidfrac_wrt requires particles_lagrange")

    def test_fd_order_required(self):
        params = {k: v for k, v in PARTICLES.items() if k != "fd_order"}
        self.assertRejects(params, "requires fd_order = 2 or 4")

    def test_fd_order_1_rejected(self):
        self.assertRejects({**PARTICLES, "fd_order": 1}, "requires fd_order = 2 or 4")

    def test_fd_order_4_accepted(self):
        self.assertAccepts({**PARTICLES, "fd_order": 4})

    # Interpolation stencil vs valid ghost layers (checked against 1-rank vs 2-rank runs)
    def test_interpolation_order_6_with_gradient_forces(self):
        self.assertAccepts({**PARTICLES, "particle_params%interpolation_order": 6})

    def test_interpolation_order_8_with_gradient_forces_rejected(self):
        self.assertRejects({**PARTICLES, "particle_params%interpolation_order": 8}, "use interpolation_order <= 6")

    def test_interpolation_order_8_without_gradient_forces(self):
        no_grad = {**PARTICLES, "particle_params%coupling": 1, "particle_params%pressure_gradient_force": "F", "particle_params%added_mass_force": 0}
        self.assertAccepts({**no_grad, "particle_params%interpolation_order": 8})
        self.assertRejects({**no_grad, "particle_params%interpolation_order": 10}, "use interpolation_order <= 8")

    def test_interpolation_order_8_with_fd_order_4(self):
        self.assertAccepts({**PARTICLES, "fd_order": 4, "particle_params%interpolation_order": 8})
        self.assertRejects({**PARTICLES, "fd_order": 4, "particle_params%interpolation_order": 10}, "use interpolation_order <= 8")

    def test_charwidth_in_2d(self):
        self.assertRejects({**PARTICLES, "particle_params%charwidth": 0.0}, "charwidth must be positive")

    def test_valmaxvoid_range(self):
        self.assertRejects({**PARTICLES, "particle_params%valmaxvoid": 1.0}, "valmaxvoid must be in (0, 1)")

    def test_mu_ref_required_for_inviscid_drag(self):
        params = {k: v for k, v in PARTICLES.items() if k != "particle_params%mu_ref(1)"}
        self.assertRejects(params, "mu_ref(1) must be positive")

    def test_suth_positive_if_given(self):
        self.assertRejects({**PARTICLES, "particle_params%suth(1)": -1.0}, "suth(1) must be positive")

    def test_suth_needs_cv(self):
        self.assertRejects({**PARTICLES, "particle_params%suth(1)": 110.4}, "needs fluid_pp(1)%cv > 0")
        self.assertAccepts({**PARTICLES, "particle_params%suth(1)": 110.4, "fluid_pp(1)%cv": 717.5})

    def test_periodic_boundaries(self):
        self.assertAccepts({**PARTICLES, "bc_y%beg": -1, "bc_y%end": -1})

    def test_reflective_boundaries(self):
        self.assertAccepts({**PARTICLES, "bc_x%beg": -2})

    def test_mu_ref_not_needed_without_drag(self):
        params = {k: v for k, v in PARTICLES.items() if k != "particle_params%mu_ref(1)"}
        self.assertAccepts({**params, "particle_params%qs_force": 0})


class TestMusclCharacteristicBcs(ConstraintTestCase):
    """s_cbc sizes its boundary stencils by the MUSCL order too, so a CBC works with MUSCL (it once ran WENO stencils only)."""

    MUSCL = {**{k: v for k, v in BASE.items() if not k.startswith("weno")}, "recon_type": 2, "muscl_order": 2, "muscl_lim": 1}

    def test_accepts_cbc_with_muscl(self):
        for order in (1, 2):
            for bc in (-5, -6, -7, -8):
                self.assertAccepts({**self.MUSCL, "muscl_order": order, "bc_x%beg": bc, "bc_x%end": -6})

    def test_accepts_non_characteristic_bc_with_muscl(self):
        self.assertAccepts({**self.MUSCL, "bc_x%beg": -3, "bc_x%end": -3})

    def test_accepts_cbc_with_weno(self):
        self.assertAccepts({**BASE, "bc_x%beg": -6, "bc_x%end": -6})


class TestMusclChar(ConstraintTestCase):
    """muscl_char limits in characteristic variables of the 5-equation model's stiffened-gas mixture: second-order MUSCL only."""

    MUSCL = TestMusclCharacteristicBcs.MUSCL

    def test_accepts_muscl_char(self):
        for bc in (-3, -6):
            self.assertAccepts({**self.MUSCL, "muscl_char": "T", "bc_x%beg": bc, "bc_x%end": bc})

    def test_rejects_muscl_char_with_weno(self):
        self.assertRejects({**BASE, "muscl_char": "T"}, "muscl_char requires recon_type = 2 and muscl_order = 2")

    def test_rejects_muscl_char_first_order(self):
        self.assertRejects({**self.MUSCL, "muscl_order": 1, "muscl_char": "T"}, "muscl_char requires recon_type = 2 and muscl_order = 2")

    def test_rejects_muscl_char_other_models(self):
        self.assertRejects({**self.MUSCL, "muscl_char": "T", "model_eqns": 3}, "muscl_char requires model_eqns = 2")

    def test_rejects_muscl_char_surface_tension(self):
        # surface tension splits the MUSCL call around the energy, and the pass needs the whole primitive vector
        self.assertRejects({**self.MUSCL, "muscl_char": "T", "surface_tension": "T"}, "muscl_char does not support surface_tension")

    def test_rejects_muscl_char_3d_cylindrical(self):
        # the azimuthal sweep reconstructs a Cartesian remainder of the velocity pair, not the normal velocity
        self.assertRejects({**self.MUSCL, "muscl_char": "T", "cyl_coord": "T", "p": 8}, "muscl_char does not support 3D cylindrical coordinates")


class TestCylinderAxis(ConstraintTestCase):
    MSG = "length_x must be > 0 for a cylinder"
    BASE_3D = {
        **BASE_2D,
        "p": 50,
        "bc_z%beg": -1,
        "bc_z%end": -1,
        "z_domain%beg": 0.0,
        "z_domain%end": 1.0,
        "patch_icpp(1)%z_centroid": 0.5,
        "patch_icpp(1)%length_z": 1.0,
        "patch_icpp(1)%vel(3)": 0.0,
    }
    CYLINDER = {
        "ib": "T",
        "num_ibs": 1,
        "fd_order": 2,
        "patch_ib(1)%geometry": 10,
        "patch_ib(1)%x_centroid": 0.5,
        "patch_ib(1)%y_centroid": 0.5,
        "patch_ib(1)%z_centroid": 0.5,
        "patch_ib(1)%radius": 0.1,
    }

    def case(self, **patch):
        return {**self.BASE_3D, **self.CYLINDER, **{f"patch_ib(1)%{k}": v for k, v in patch.items()}}

    def test_accepts_an_axial_length_and_an_angle(self):
        self.assertAccepts(self.case(length_x=0.2, **{"angles(2)": 1.5707963267948966}))

    def test_rejects_a_missing_axial_length(self):
        self.assertRejects(self.case(), self.MSG)

    def test_a_lone_length_z_does_not_define_the_axis(self):
        self.assertRejects(self.case(length_z=0.2), self.MSG)


class TestCylindricalPatchBc(unittest.TestCase):
    """A patch_bc on the r = 0 face of a cylindrical grid would overwrite the axis treatment (pre_process stage)."""

    @staticmethod
    def errors(params) -> str:
        try:
            CaseValidator(dict(params)).validate("pre_process")
        except CaseConstraintError as exc:
            return str(exc)
        return ""

    def patch(self, base, loc, **extra):
        return {**base, "bc_x%beg": -3, "bc_x%end": -3, "num_bc_patches": 1, "patch_bc(1)%dir": 2, "patch_bc(1)%loc": loc, "patch_bc(1)%type": -16, **extra}

    def test_3d_circle_on_the_wall_is_accepted_but_on_the_axis_is_not(self):
        circle = {"patch_bc(1)%geometry": 2, "patch_bc(1)%radius": 0.2, "patch_bc(1)%centroid(1)": 0.5, "patch_bc(1)%centroid(3)": 1.0}
        self.assertNotIn("axis", self.errors(self.patch(CYL_3D, 1, **circle)))
        self.assertIn("cannot be on the axis", self.errors(self.patch(CYL_3D, -1, **circle)))

    def test_2d_axisymmetric_line_on_the_axis(self):
        line = {"patch_bc(1)%geometry": 1, "patch_bc(1)%centroid(1)": 0.5, "patch_bc(1)%length(1)": 0.2}
        self.assertIn("cannot be on the axis", self.errors(self.patch(CYL_2D, -1, **line)))
        self.assertNotIn("axis", self.errors(self.patch(CYL_2D, 1, **line)))
        self.assertNotIn("axis", self.errors(self.patch({**CYL_2D, "cyl_coord": "F"}, -1, **line)))


class TestCylindricalRejections(ConstraintTestCase):
    """Combinations that run but give wrong answers in cylindrical coordinates are refused (#2590-#2600)."""

    AXISYM = CYL_2D
    CYL_3D = CYL_3D

    def test_fixtures_are_valid(self):
        self.assertAccepts(self.AXISYM)
        self.assertAccepts(self.CYL_3D)

    def test_3d_theta_must_be_a_full_periodic_turn(self):
        self.assertRejects({**self.CYL_3D, "z_domain%beg": -math.pi, "z_domain%end": math.pi}, "z_domain must be [0, 2*pi]")
        self.assertRejects({**self.CYL_3D, "z_domain%end": math.pi}, "z_domain must be [0, 2*pi]")
        self.assertRejects({**self.CYL_3D, "bc_z%beg": -2, "bc_z%end": -2}, "must be -1 (periodic)")

    def test_3d_annulus_is_rejected_but_2d_annulus_is_not(self):
        self.assertRejects({**self.CYL_3D, "y_domain%beg": 0.5}, "y_domain%beg must be 0")
        self.assertAccepts({**self.AXISYM, "y_domain%beg": 0.5, "patch_icpp(1)%y_centroid": 0.75, "patch_icpp(1)%length_y": 0.5})

    def test_mhd(self):
        self.assertRejects({**self.AXISYM, "mhd": "T"}, "MHD does not support cylindrical coordinates")

    def test_ib(self):
        ib = {k: v for k, v in CYLINDER.items() if k.startswith(("ib", "num_ibs", "fd_order", "patch_ib"))}
        self.assertAccepts({**self.AXISYM, **ib})
        self.assertAccepts({**self.AXISYM, **ib, "ib_force_wrt": "F"})

    def test_ib_3d_cylindrical(self):
        # 3D cylindrical: fixed bodies of the analytic shapes, placed in Cartesian space, with TSC image points (#2592)
        ib = {k: v for k, v in CYLINDER.items() if k.startswith(("ib", "num_ibs", "fd_order", "patch_ib"))}
        sphere = {**self.CYL_3D, **ib, "patch_ib(1)%geometry": 8, "patch_ib(1)%radius": 0.2, "patch_ib(1)%z_centroid": 0.5, "ib_force_wrt": "T"}
        self.assertAccepts(sphere)
        for geometry in (9, 10, 13):
            self.assertAccepts({**sphere, "patch_ib(1)%geometry": geometry, "patch_ib(1)%length_x": 0.2, "patch_ib(1)%length_y": 0.2, "patch_ib(1)%length_z": 0.2})
        for geometry in (11, 12):
            self.assertRejects({**sphere, "patch_ib(1)%geometry": geometry}, "patch_ib(1)%geometry must be 8, 9, 10 or 13")
        for moving in (1, 2):
            self.assertAccepts({**sphere, "patch_ib(1)%moving_ibm": moving, "patch_ib(1)%mass": 1.0, "patch_ib(1)%vel(2)": 0.1})
        self.assertRejects({**sphere, "patch_ib(1)%moving_ibm": 2, "patch_ib(1)%mass": 1.0, "collision_model": 1}, "IB collisions (collision_model) are not supported")
        self.assertRejects({**sphere, "patch_ib(1)%moving_ibm": 1, "patch_ib(1)%kin_model": 1, "patch_ib(1)%kin_freq": 1.0}, "kin_model is not supported in 3D cylindrical")
        self.assertRejects({**sphere, "ib_ip_interp": 1}, "3D cylindrical immersed boundaries require TSC image points")
        self.assertRejects({**sphere, "ib_second_order_vel": "T"}, "3D cylindrical immersed boundaries require TSC image points")

    def test_ib_axisymmetric_forces_and_axial_motion(self):
        # 2D axisymmetric: r-weighted force sums, and bodies that translate along the axis (#2592)
        ib = {k: v for k, v in CYLINDER.items() if k.startswith(("ib", "num_ibs", "fd_order", "patch_ib"))}
        self.assertAccepts({**self.AXISYM, **ib, "ib_force_wrt": "T"})
        for moving in (1, 2):
            body = {**self.AXISYM, **ib, "patch_ib(1)%moving_ibm": moving, "patch_ib(1)%mass": 1.0, "patch_ib(1)%vel(1)": 0.1}
            self.assertAccepts(body)
            self.assertRejects({**body, "patch_ib(1)%vel(2)": 0.1}, "patch_ib(1)%vel(2) must be 0 in 2D axisymmetric coordinates")
            for j in (1, 2, 3):
                self.assertRejects({**body, f"patch_ib(1)%angular_vel({j})": 0.1}, "patch_ib(1)%angular_vel must be 0 in 2D axisymmetric coordinates")
        # a fixed body keeps whatever velocity it is given (unused)
        self.assertAccepts({**self.AXISYM, **ib, "patch_ib(1)%vel(2)": 0.1})
        # the uncovered-cell fill averages intensive states: 2D axisymmetric yes, 3D cylindrical (no moving bodies) no
        fill = {**ib, "ib_uncover_fill": "T", "patch_ib(1)%moving_ibm": 1, "patch_ib(1)%vel(1)": 0.1}
        self.assertAccepts({**self.AXISYM, **fill})
        self.assertRejects({**self.CYL_3D, **fill, "patch_ib(1)%geometry": 8}, "ib_uncover_fill does not support 3D cylindrical coordinates")

    def test_bubbles_lagrange_in_3d(self):
        self.assertRejects({**self.CYL_3D, "bubbles_lagrange": "T"}, "bubbles_lagrange does not support 3D cylindrical coordinates")
        self.assertNotIn("3D cylindrical", self.errors_for({**self.AXISYM, "bubbles_lagrange": "T"}))

    def test_bubbles_lagrange_two_way_coupling_is_allowed_in_2d(self):
        two_way = CONSTRAINTS["lag_params%coupling"]["names"]["two_way"]
        self.assertNotIn("cylindrical", self.errors_for({**self.AXISYM, "bubbles_lagrange": "T", "lag_params%coupling": two_way}))

    def test_post_process_outputs(self):
        def post_errors(params):
            try:
                CaseValidator(dict(params)).validate("post_process")
            except CaseConstraintError as exc:
                return str(exc)
            return ""

        for flag in ("qm_wrt", "liutex_wrt"):
            self.assertIn(f"{flag} requires Cartesian coordinates", post_errors({**self.CYL_3D, flag: "T"}))
            self.assertIn(f"{flag} requires p > 0 (3D)", post_errors({**BASE_2D, flag: "T"}))
        self.assertIn("sim_data requires Cartesian coordinates", post_errors({**self.CYL_3D, "sim_data": "T"}))

    def test_synthetic_turbulence(self):
        self.assertRejects({**self.AXISYM, "synthetic_turbulence": "T", "num_turbulent_sources": 1}, "synthetic_turbulence requires Cartesian coordinates")

    @staticmethod
    def pre_errors(params) -> str:
        try:
            CaseValidator(dict(params)).validate("pre_process")
        except CaseConstraintError as exc:
            return str(exc)
        return ""

    def test_body_forces_only_axial(self):
        def bf(d):
            return {f"bf_{d}": "T", f"k_{d}": 0.0, f"w_{d}": 0.0, f"p_{d}": 0.0, f"g_{d}": 9.8}

        self.assertAccepts({**self.AXISYM, **bf("x")})
        self.assertAccepts({**self.CYL_3D, **bf("x")})
        self.assertRejects({**self.AXISYM, **bf("y")}, "bf_y requires Cartesian coordinates")
        self.assertRejects({**self.CYL_3D, **bf("z")}, "bf_z requires Cartesian coordinates")
        self.assertAccepts({**BASE_2D, **bf("y")})

    def test_muscl_in_2d_axisymmetric(self):
        def muscl(case):
            return {**{k: v for k, v in case.items() if not k.startswith("weno")}, "recon_type": 2, "muscl_order": 2, "muscl_lim": 1}

        self.assertRejects(muscl(self.AXISYM), "recon_type = 2 (MUSCL) does not support 2D axisymmetric")
        self.assertAccepts(muscl(BASE_2D))
        self.assertAccepts(muscl(self.CYL_3D))

    def test_simplex_perturb_in_3d(self):
        self.assertIn("simplex_perturb does not support 3D cylindrical", self.pre_errors({**self.CYL_3D, "simplex_perturb": "T"}))
        self.assertNotIn("simplex_perturb", self.pre_errors({**self.AXISYM, "simplex_perturb": "T"}))

    def test_mixlayer(self):
        for flag, case in (("mixlayer_vel_profile", self.AXISYM), ("mixlayer_perturb", self.CYL_3D)):
            self.assertIn(f"{flag} requires Cartesian coordinates", self.pre_errors({**case, flag: "T"}))
            self.assertNotIn(f"{flag} requires Cartesian", self.pre_errors({**case, "cyl_coord": "F", flag: "T"}))


class TestAmrVettedFlags(unittest.TestCase):
    """AMR fails closed: a logical switch nobody has checked against the grid swap is rejected."""

    def test_unknown_switch_is_rejected(self):
        self.assertEqual(amr_unvetted_flags({"amr": "T", "new_physics": "T"}, {"amr", "new_physics"}), ["new_physics"])

    def test_vetted_false_and_output_switches_pass(self):
        params = {"amr": "T", "viscous": "T", "new_physics": "F", "prim_vars_wrt": "T", "patch_icpp(2)%smoothen": "T"}
        self.assertEqual(amr_unvetted_flags(params, {"amr", "viscous", "new_physics", "patch_icpp(2)%smoothen"}), [])


class TestTwoWayBodyMass(ConstraintTestCase):
    MSG = "mass must be > 0 for a two-way body"
    IB = {"ib": "T", "num_ibs": 1, "fd_order": 2, "patch_ib(1)%geometry": 2, "patch_ib(1)%x_centroid": 0.5, "patch_ib(1)%y_centroid": 0.5, "patch_ib(1)%radius": 0.1}

    def case(self, **patch):
        return {**BASE_2D, **self.IB, **{f"patch_ib(1)%{k}": v for k, v in patch.items()}}

    def test_rejects_a_two_way_body_without_a_mass(self):
        self.assertRejects(self.case(moving_ibm=2), self.MSG)

    def test_rejects_a_two_way_body_with_a_nonpositive_mass(self):
        self.assertRejects(self.case(moving_ibm=2, mass=0.0), self.MSG)

    def test_accepts_a_two_way_body_with_a_mass(self):
        self.assertAccepts(self.case(moving_ibm=2, mass=1.0))

    def test_a_fixed_or_prescribed_body_needs_no_mass(self):
        self.assertAccepts(self.case(moving_ibm=0))
        self.assertAccepts(self.case(moving_ibm=1))


class TestDownSample(unittest.TestCase):
    """down_sample is rejected with bubbles_euler: its output branch ignores the downsampled buffer (#1680)."""

    GOOD = {"parallel_io": "T", "file_per_process": "T", "down_sample": "T", "igr": "T", "m": 29, "n": 29, "p": 29}

    def errors(self, params):
        validator = CaseValidator(dict(params))
        validator.check_parallel_io_pre_process()
        return validator.errors

    def test_accepts_igr_down_sample(self):
        self.assertEqual(self.errors(self.GOOD), [])

    def test_rejects_bubbles_euler(self):
        self.assertTrue(any("not supported with bubbles_euler" in e for e in self.errors({**self.GOOD, "bubbles_euler": "T"})))
        self.assertTrue(any("not supported with bubbles_euler" in e for e in self.errors({**self.GOOD, "bubbles_euler": "T", "qbmm": "T"})))

    def test_bubbles_euler_without_down_sample_is_fine(self):
        self.assertEqual(self.errors({"parallel_io": "T", "bubbles_euler": "T"}), [])
