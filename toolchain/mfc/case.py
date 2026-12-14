import copy
import dataclasses
import difflib
import json
import math
import re

import fastjsonschema

from . import common
from .analytic_expr import AnalyticExprError, fortranize_expr
from .params.eos_families import EOS_FAMILIES
from .params.errors import unknown_param_error
from .printer import cons
from .run import case_dicts
from .state import ARG


def _suggest_similar_params(unknown_key: str, valid_keys: list, n: int = 3) -> list:
    """Find similar parameter names for typo suggestions."""
    return difflib.get_close_matches(unknown_key, valid_keys, n=n, cutoff=0.6)


QPVF_IDX_VARS = {
    "alpha_rho": "eqn_idx%cont%beg",
    "vel": "eqn_idx%mom%beg",
    "pres": "eqn_idx%E",
    "alpha": "eqn_idx%adv%beg",
    "tau_e": "eqn_idx%stress%beg",
    "Y": "eqn_idx%species%beg",
    "cf_val": "eqn_idx%c",
    "Bx": "eqn_idx%B%beg",
    "By": "eqn_idx%B%end-1",
    "Bz": "eqn_idx%B%end",
}

# fluid_pp(i)%eos values whose coefficients depend on the local state; derived so a new
# family never leaves any_state_dependent_eos stale (see EOS_FAMILIES).
EOS_STATE_DEPENDENT_VALUES = frozenset(f.value for f in EOS_FAMILIES if f.state_dependent)

MIBM_ANALYTIC_VARS = ["vel(1)", "vel(2)", "vel(3)", "angular_vel(1)", "angular_vel(2)", "angular_vel(3)"]
# "eqn_idx%B%end - 1" not "eqn_idx%B%beg + 1" must be used because 1D does not have Bx


@dataclasses.dataclass(init=False)
class Case:
    params: dict

    def __init__(self, params: dict) -> None:
        self.params = copy.deepcopy(params)
        for key, val in self.params.items():
            self.params[key] = self.__normalize_named_value(key, val)

    @staticmethod
    def __normalize_named_value(key: str, val):
        """Convert a named enumerated value (e.g. "hllc") to its integer code."""
        from .params.errors import constraint_error
        from .params.registry import REGISTRY

        if not isinstance(val, str) or common.is_number(val):
            return val
        param_def = REGISTRY.get_param_def(key)
        if param_def is None or not param_def.constraints:
            return val
        names = param_def.constraints.get("names")
        if not names:
            return val
        if val.lower() in names:
            return names[val.lower()]
        shown = ", ".join(f"{v} ({n})" for n, v in sorted(names.items(), key=lambda kv: kv[1]))
        raise common.MFCException(constraint_error(key, "choices", shown, val))

    def get_parameters(self) -> dict:
        return self.params

    def get_cell_count(self) -> int:
        return math.prod([max(1, int(self.params.get(dir, 0))) for dir in ["m", "n", "p"]])

    def has_parameter(self, key: str) -> bool:
        return key in self.params.keys()

    def gen_json_dict_str(self) -> str:
        return json.dumps(self.params, indent=4)

    def get_inp(self, _target) -> str:
        from . import build

        target = build.get_target(_target)

        cons.print(f"Generating [magenta]{target.name}.inp[/magenta]:")
        cons.indent()

        MASTER_KEYS = case_dicts.get_input_dict_keys(target.name)

        ignored = []

        # Create Fortran-style input file content string
        dict_str = ""
        for key, val in self.params.items():
            if key in MASTER_KEYS and key not in case_dicts.IGNORE:
                if self.__is_ic_analytical(key, val) or self.__is_mib_analytical(key, val) or self.__is_cloud_pdf_analytical(key, val):
                    dict_str += f"{key} = 0d0\n"
                    ignored.append(key)
                    continue

                if not isinstance(val, str) or len(val) == 1:
                    dict_str += f"{key} = {val}\n"
                else:
                    dict_str += f"{key} = '{val}'\n"
            else:
                ignored.append(key)

            if key not in case_dicts.ALL:
                suggestions = _suggest_similar_params(key, list(case_dicts.ALL.keys()))
                raise common.MFCException(unknown_param_error(key, suggestions))

        cons.print(f"[yellow]INFO:[/yellow] Forwarded {len(self.params) - len(ignored)}/{len(self.params)} parameters.")
        cons.unindent()

        return f"&user_inputs\n{dict_str}&end/\n"

    def validate_params(self, origin_txt: str = None):
        """Validates parameters read from case file:
        1. Type checking via JSON schema
        2. Constraint validation (valid values, ranges)
        3. Dependency checking (required/recommended params)
        """
        # Unknown names first, so they get suggestions instead of a bare schema error
        from .params.validate import check_unknown_params

        unknown = check_unknown_params(self.params)
        if unknown:
            error_msg = "\n".join(f"  - {e}" for e in unknown)
            raise common.MFCException(f"{origin_txt}:\n{error_msg}" if origin_txt else f"Validation errors:\n{error_msg}")

        # Type checking
        try:
            case_dicts.get_validator()(self.params)
        except fastjsonschema.JsonSchemaException as e:
            if origin_txt:
                raise common.MFCException(f"{origin_txt}: {e}")
            raise common.MFCException(f"{e}")

        # Constraint and dependency validation
        from .params.validate import validate_case

        errors, warnings = validate_case(self.params)

        # Show warnings (non-fatal)
        if warnings:
            cons.print()
            for w in warnings:
                cons.print(f"[yellow]Warning:[/yellow] {w}")

        # Raise errors (fatal)
        if errors:
            error_msg = "\n".join(f"  - {e}" for e in errors)
            if origin_txt:
                raise common.MFCException(f"{origin_txt}:\n{error_msg}")
            raise common.MFCException(f"Validation errors:\n{error_msg}")

    def __get_ndims(self) -> int:
        return 1 + min(int(self.params.get("n", 0)), 1) + min(int(self.params.get("p", 0)), 1)

    def __is_ic_analytical(self, key: str, val: str) -> bool:
        """Is this initial condition analytical?
        More precisely, is this an arbitrary expression or a string representing a number?"""
        if common.is_number(val) or not isinstance(val, str):
            return False

        for array in QPVF_IDX_VARS:
            if re.match(rf"^patch_icpp\([0-9]+\)%{array}", key):
                return True

        return False

    def __is_mib_analytical(self, key: str, val: str) -> bool:
        """Is this initial condition analytical?
        More precisely, is this an arbitrary expression or a string representing a number?"""
        if common.is_number(val) or not isinstance(val, str):
            return False

        for variable in MIBM_ANALYTIC_VARS:
            if re.match(rf"^patch_ib\([0-9]+\)%{re.escape(variable)}", key):
                return True

        return False

    def __is_cloud_pdf_analytical(self, key: str, val: str) -> bool:
        """Is this a particle cloud's placement PDF given as an expression?"""
        if common.is_number(val) or not isinstance(val, str):
            return False

        return re.match(r"^particle_cloud\([0-9]+\)%pdf$", key) is not None

    def __get_analytic_cloud_pdf_fpp(self, print: bool) -> str:
        """Fypp macro for s_cloud_pdf with each analytic particle-cloud pdf; empty when no cloud has one."""
        pdf_cases = []
        for key, val in self.params.items():
            if not self.__is_cloud_pdf_analytical(key, val):
                continue

            cloud_index = re.search(r"[0-9]+", key).group(0)
            prefix = f"particle_cloud({cloud_index})%"
            var_map = {"x": "x", "y": "y", "z": "z", "r": f"{prefix}radius", "ri": f"{prefix}shell_inner_radius", "ro": f"{prefix}shell_outer_radius"}
            for axis in ("x", "y", "z"):
                var_map[f"{axis}c"] = f"{prefix}{axis}_centroid"
                var_map[f"l{axis}"] = f"{prefix}length_{axis}"

            if print:
                cons.print(f"* Codegen: {key} = {val}")
            try:
                pdf_expression = fortranize_expr(val, var_map)
            except AnalyticExprError as err:
                raise common.MFCException(f"{key}: {err}") from err

            pdf_cases.append(f"""\
    case ({cloud_index})
        has_pdf = .true.
        pdf = {pdf_expression}""")

        if not pdf_cases:
            return ""

        return f"""
! Analytic particle-cloud placement PDFs, one case per cloud that defines particle_cloud(i)%pdf.
#:def particle_cloud_pdf()
    select case (cloud_idx)
{chr(10).join(pdf_cases)}
    end select
#:enddef
"""

    def __get_analytic_ic_fpp(self, print: bool) -> str:
        # generates the content of an FFP file that will hold the functions for
        # some initial condition
        DATA = {
            1: {"ptypes": [1, 15, 16], "sf_idx": "i, 0, 0"},
            2: {"ptypes": [2, 3, 4, 5, 6, 7, 13, 17, 18, 21], "sf_idx": "i, j, 0"},
            3: {"ptypes": [8, 9, 10, 11, 12, 14, 19, 21], "sf_idx": "i, j, k"},
        }[self.__get_ndims()]

        patches = {}

        # iterates over the parameters and checks if they are defined as an
        # analytical function. If so, append it to the `patches`` object
        for key, val in self.params.items():
            if not self.__is_ic_analytical(key, val):
                continue

            patch_id = re.search(r"[0-9]+", key).group(0)

            if patch_id not in patches:
                patches[patch_id] = []

            patches[patch_id].append((key, val))

        srcs = []

        # for each analytical patch that is required to be added, generate
        # the string that contains that function.
        for pid, items in patches.items():
            ptype = self.params[f"patch_icpp({pid})%geometry"]

            if ptype not in DATA["ptypes"]:
                raise common.MFCException(f"Patch #{pid} of type {ptype} cannot be analytically defined.")

            var_map = {
                "x": "x_cc(i)",
                "y": "y_cc(j)",
                "z": "z_cc(k)",
                "dx": "g%dx_cell",
                "dy": "g%dy_cell",
                "dz": "g%dz_cell",
                "xc": f"patch_icpp({pid})%x_centroid",
                "yc": f"patch_icpp({pid})%y_centroid",
                "zc": f"patch_icpp({pid})%z_centroid",
                "lx": f"patch_icpp({pid})%length_x",
                "ly": f"patch_icpp({pid})%length_y",
                "lz": f"patch_icpp({pid})%length_z",
                "r": f"patch_icpp({pid})%radius",
                "eps": f"patch_icpp({pid})%epsilon",
                "beta": f"patch_icpp({pid})%beta",
                "tau_e": f"patch_icpp({pid})%tau_e",
                "radii": f"patch_icpp({pid})%radii",
            }

            lines = []
            # translate each analytic expression to Fortran and emit an assignment
            for attribute, expr in items:
                if print:
                    cons.print(f"* Codegen: {attribute} = {expr}")

                varname = re.findall(r"[a-zA-Z][a-zA-Z0-9_]*", attribute)[1]
                qpvf_idx = QPVF_IDX_VARS[varname][:]

                if len(re.findall(r"[0-9]+", attribute)) == 2:
                    idx = int(re.findall(r"[0-9]+", attribute)[1]) - 1
                    qpvf_idx = f"{qpvf_idx} + {idx}"

                lhs = f"q_prim_vf({qpvf_idx})%sf({DATA['sf_idx']})"
                try:
                    rhs = fortranize_expr(expr, var_map)
                except AnalyticExprError as err:
                    raise common.MFCException(f"{attribute}: {err}") from err

                lines.append(f"        {lhs} = {rhs}")

            # concatenates all of the analytic lines into a single string with
            # each element separated by new line characters. Then write those
            # new lines as a fully concatenated string with fortran syntax
            srcs.append(f"""\
    if (patch_id == {pid}) then
{f"{chr(10)}".join(lines)}
    end if\
""")

        content = f"""\
! This file was generated by MFC. It is only used when analytical patches are
! present in the input file. It is used to define the analytical patches with
! expressions that are evaluated at runtime from the input file.

#:def analytical()
{f"{chr(10)}{chr(10)}".join(srcs)}
#:enddef
"""
        return content

    # gets the analytic description of a moving IB's velocity and rotation rate
    def __get_analytic_mib_fpp(self, print: bool) -> str:
        # iterates over the parameters and checks if they are defined as an
        # analytical function. If so, append it to the `patches`` object
        ib_patches = {}

        for key, val in self.params.items():
            if not self.__is_mib_analytical(key, val):
                continue

            patch_id = re.search(r"[0-9]+", key).group(0)

            if patch_id not in ib_patches:
                ib_patches[patch_id] = []

            ib_patches[patch_id].append((key, val))

        srcs = []

        # for each analytical patch that is required to be added, generate
        # the string that contains that function.
        for pid, items in ib_patches.items():
            var_map = {
                "x": "x_cc(i)",
                "y": "y_cc(j)",
                "z": "z_cc(k)",
                "t": "t_stage",  # time of the IB state set: s_advance_ib_pose, s_ibm_setup
                "r": f"patch_ib({pid})%radius",
            }

            lines = []
            # translate each analytic expression to Fortran and emit an assignment
            for attribute, expr in items:
                if print:
                    cons.print(f"* Codegen: {attribute} = {expr}")

                lhs = attribute
                try:
                    rhs = fortranize_expr(expr, var_map)
                except AnalyticExprError as err:
                    raise common.MFCException(f"{attribute}: {err}") from err

                lines.append(f"        {lhs} = {rhs}")

            # concatenates all of the analytic lines into a single string with
            # each element separated by new line characters. Then write those
            # new lines as a fully concatenated string with fortran syntax
            srcs.append(f"""\
    if (gbl_id == {pid}) then
{f"{chr(10)}".join(lines)}
    end if\
""")

        content = f"""\
! This file was generated by MFC. It is only used when we analytically
! parameterize the velocity and rotation rate of a moving IB.

#:def mib_analytical()
gbl_id = patch_ib(i)%gbl_patch_id
{f"{chr(10)}{chr(10)}".join(srcs)}
#:enddef
"""
        return content

    def __get_sim_fpp(self, print: bool) -> str:
        if ARG("case_optimization"):
            if print:
                cons.print("Case optimization is enabled.")

            nterms = 1

            bubble_model = int(self.params.get("bubble_model", "-100"))

            if bubble_model == 2:
                nterms = 32
            elif bubble_model == 3:
                nterms = 7

            mapped_weno = 1 if self.params.get("mapped_weno", "F") == "T" else 0
            wenoz = 1 if self.params.get("wenoz", "F") == "T" else 0
            teno = 1 if self.params.get("teno", "F") == "T" else 0
            wenojs = 0 if (mapped_weno or wenoz or teno) else 1
            recon_type = self.params.get("recon_type", 1)

            # This fixes a bug on Frontier to do with allocating 0:0 arrays
            weno_order = int(self.params.get("weno_order", 0))
            if recon_type == 1:
                weno_polyn = int((weno_order - 1) / 2)
            else:
                weno_polyn = 1

            if self.params.get("igr", "F") == "T":
                weno_order = 5
                weno_polyn = 3

            if teno:
                weno_num_stencils = weno_order - 3
            else:
                weno_num_stencils = weno_polyn

            num_dims = 1 + min(int(self.params.get("n", 0)), 1) + min(int(self.params.get("p", 0)), 1)
            if self.params.get("mhd", "F") == "T":
                num_vels = 3
            else:
                num_vels = num_dims

            mhd = 1 if self.params.get("mhd", "F") == "T" else 0
            relativity = 1 if self.params.get("relativity", "F") == "T" else 0
            viscous = 1 if self.params.get("viscous", "F") == "T" else 0

            # Case optimization compiles only the selected Riemann solver; -1 (unpinned) compiles all (see m_riemann_solvers).
            riemann_solver = int(self.params.get("riemann_solver", -1))
            igr = 1 if self.params.get("igr", "F") == "T" else 0
            igr_pres_lim = 1 if self.params.get("igr_pres_lim", "F") == "T" else 0

            # Throw error if wenoz_q is required but not set
            out = f"""\
#:set MFC_CASE_OPTIMIZATION = {ARG("case_optimization")}
#:set recon_type            = {recon_type}
#:set weno_order            = {weno_order}
#:set weno_polyn            = {weno_polyn}
#:set muscl_order           = {int(self.params.get("muscl_order", 1))}
#:set muscl_polyn           = {int(self.params.get("muscl_order", 1))}
#:set muscl_lim             = {int(self.params.get("muscl_lim", 1))}
#:set weno_num_stencils     = {weno_num_stencils}
#:set nb                    = {int(self.params.get("nb", 1))}
#:set num_dims              = {num_dims}
#:set num_vels              = {num_vels}
#:set nterms                = {nterms}
#:set num_fluids            = {int(self.params.get("num_fluids", 1))}
#:set wenojs                = {wenojs}
#:set mapped_weno           = {mapped_weno}
#:set wenoz                 = {wenoz}
#:set teno                  = {teno}
#:set wenoz_q               = {self.params.get("wenoz_q", -1)}
#:set mhd                   = {mhd}
#:set relativity            = {relativity}
#:set igr                   = {igr}
#:set igr_iter_solver       = {self.params.get("igr_iter_solver", 1)}
#:set igr_pres_lim          = {igr_pres_lim}
#:set igr_order             = {self.params.get("igr_order", 3)}
#:set viscous               = {viscous}
#:set riemann_solver        = {riemann_solver}
"""

        else:
            out = ""

        out = out + self.__get_analytic_mib_fpp(print)

        # common subroutines need @:analytical; the pre_process-only cloud pdf stays out of the simulation build
        return out + f"\n{self.__get_analytic_ic_fpp(print)}"

    def __get_pre_fpp(self, print: bool) -> str:
        out = self.__get_analytic_ic_fpp(print) + self.__get_analytic_cloud_pdf_fpp(print)
        return out

    def get_fpp(self, target, print=True) -> str:
        from . import build

        def _prepend() -> str:
            # Like chemistry, a compile-time constant in every build: as a runtime flag the state-dependent EOS chain stays in every
            # conversion and Riemann kernel's call graph, costing registers. The empty case bakes False; a runtime mismatch trips the
            # PROHIBIT in s_initialize_eos_module (m_eos.fpp).
            num_fluids_case = int(self.params.get("num_fluids", 1))
            any_eos = any(int(self.params.get(f"fluid_pp({f})%eos", 1)) in EOS_STATE_DEPENDENT_VALUES for f in range(1, num_fluids_case + 1))
            return f"""\
#:set chemistry             = {self.params.get("chemistry", "F") == "T"}
#:set eos_state_dependent   = {any_eos}
"""

        def _default(_) -> str:
            return "! This file is purposefully empty."

        result = {
            "pre_process": self.__get_pre_fpp,
            "simulation": self.__get_sim_fpp,
        }.get(build.get_target(target).name, _default)(print)

        return _prepend() + result

    def __getitem__(self, key: str) -> str:
        return self.params[key]

    def __setitem__(self, key: str, val: str):
        self.params[key] = self.__normalize_named_value(key, val)
