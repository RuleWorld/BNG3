import ctypes
import math
import numbers
import numpy as np

from .bngsimulator import BNGSimulator
from bionetgen.core.exc import (
    BNGCompileError,
    BNGFormatError,
    BNGSimError,
    BNGSimulatorError,
)
from bionetgen.core.utils.logging import BNGLogger


def _new_ccompiler():
    try:
        from setuptools._distutils import ccompiler
    except ImportError as exc:
        raise BNGCompileError(
            None,
            "CSimulator requires setuptools to provide the distutils ccompiler API.",
        ) from exc
    return ccompiler.new_compiler()


logger = BNGLogger()


class RESULT(ctypes.Structure):
    _fields_ = [
        ("status", ctypes.c_int),
        ("n_observables", ctypes.c_int),
        ("n_species", ctypes.c_int),
        ("n_tpts", ctypes.c_int),
        ("obs_name_len", ctypes.c_int),
        ("spcs_name_len", ctypes.c_int),
        ("observables", ctypes.POINTER(ctypes.c_double)),
        ("species", ctypes.POINTER(ctypes.c_double)),
        ("obs_names", ctypes.POINTER(ctypes.c_char)),
        ("spcs_names", ctypes.POINTER(ctypes.c_char)),
    ]


class CSimWrapper:
    def __init__(self, lib_path, num_params=None, num_spec_init=None):
        self.logger = BNGLogger()
        self.return_struct = RESULT
        self.lib = ctypes.CDLL(lib_path)
        self.lib.simulate.restype = ctypes.c_void_p
        self.num_params = num_params
        self.num_spec_init = num_spec_init

    def set_species_init(self, arr):
        if len(arr) != self.num_spec_init:
            raise BNGSimulatorError(
                f"Expected {self.num_spec_init} initial species, but got {len(arr)}"
            )
        self.species_init = np.array(arr, dtype=np.float64)

    def set_parameters(self, arr):
        if len(arr) != self.num_params:
            raise BNGSimulatorError(
                f"Expected {self.num_params} parameters, but got {len(arr)}"
            )
        self.parameters = np.array(arr, dtype=np.float64)

    def simulate(self, t_start=0, t_end=100, n_steps=100):
        if isinstance(t_start, bool) or isinstance(t_end, bool):
            raise BNGSimulatorError(
                f"t_start ({t_start!r}) and t_end ({t_end!r}) must be finite numbers"
            )
        try:
            t_start_f = float(t_start)
            t_end_f = float(t_end)
        except (TypeError, ValueError) as exc:
            raise BNGSimulatorError(
                f"t_start ({t_start!r}) and t_end ({t_end!r}) must be finite numbers"
            ) from exc
        if not (math.isfinite(t_start_f) and math.isfinite(t_end_f)):
            raise BNGSimulatorError(
                f"t_start ({t_start}) and t_end ({t_end}) must be finite numbers"
            )
        if t_end_f < t_start_f:
            raise BNGSimulatorError(
                f"t_end ({t_end}) must be greater than or equal to t_start ({t_start})"
            )
        if (
            isinstance(n_steps, bool)
            or not isinstance(n_steps, numbers.Integral)
            or int(n_steps) < 1
        ):
            raise BNGSimulatorError(
                f"n_steps must be a positive integer, got {n_steps!r}"
            )
        n_steps_i = int(n_steps)
        timepoints = np.linspace(t_start_f, t_end_f, n_steps_i + 1, dtype=np.float64)
        ntpts = len(timepoints)
        self.result = self.return_struct.from_address(
            self.lib.simulate(
                ntpts,
                ctypes.c_void_p(timepoints.ctypes.data),
                self.num_spec_init,
                ctypes.c_void_p(self.species_init.ctypes.data),
                self.num_params,
                ctypes.c_void_p(self.parameters.ctypes.data),
            )
        )
        obs_names = ctypes.cast(
            self.result.obs_names,
            ctypes.POINTER(ctypes.c_char * self.result.obs_name_len),
        )[0].value.decode()
        obs_names = obs_names.split("/")[:-1]
        spcs_names = ctypes.cast(
            self.result.spcs_names,
            ctypes.POINTER(ctypes.c_char * self.result.spcs_name_len),
        )[0].value.decode()
        spcs_names = spcs_names.split("/")[:-1]
        buffer_as_ctypes_arr_obs = ctypes.cast(
            self.result.observables,
            ctypes.POINTER(ctypes.c_double * ntpts * self.result.n_observables),
        )[0]
        observables = np.frombuffer(buffer_as_ctypes_arr_obs, np.float64)
        fmt = ["f8"] * len(obs_names)
        obs_all = np.reshape(observables, (self.result.n_observables, ntpts))
        obs_all = np.core.records.fromarrays(obs_all, names=obs_names, formats=fmt)
        buffer_as_ctypes_arr_spc = ctypes.cast(
            self.result.species,
            ctypes.POINTER(ctypes.c_double * ntpts * self.result.n_species),
        )[0]
        species = np.frombuffer(buffer_as_ctypes_arr_spc, np.float64)
        fmt = ["f8"] * len(spcs_names)
        spcs_all = np.reshape(species, (self.result.n_species, ntpts))
        spcs_all = np.core.records.fromarrays(spcs_all, names=spcs_names, formats=fmt)
        self.lib.free_result(ctypes.byref(self.result))
        del self.result
        return (timepoints, obs_all, spcs_all)


class CSimulator(BNGSimulator):
    def __init__(self, model_file, generate_network=False):
        try:
            import bionetgen
            from bionetgen.core.defaults import BNGDefaults
        except Exception as exc:
            raise BNGCompileError(
                None, f"CSimulator unavailable in this environment: {exc}"
            ) from exc
        try:
            conf = BNGDefaults().config.get("bionetgen", {})
        except Exception:
            conf = {}
        if isinstance(model_file, str):
            self.model = bionetgen.bngmodel(
                model_file, generate_network=generate_network
            )
        elif isinstance(model_file, bionetgen.bngmodel):
            raise BNGCompileError(
                model_file,
                "CSimulator compilation is not supported in BNG3's native environment",
            )
        else:
            raise BNGFormatError(
                message=f"CSimulator model input must be a BNGL path or bngmodel instance, got {type(model_file).__name__}"
            )
        self.compiler = _new_ccompiler()
        cvode_include = conf.get("cvode_include") if hasattr(conf, "get") else None
        cvode_lib = conf.get("cvode_lib") if hasattr(conf, "get") else None
        if cvode_include:
            self.compiler.add_include_dir(cvode_include)
        if cvode_lib:
            self.compiler.add_library_dir(cvode_lib)
        self.compile_shared_lib()
        self.simulator = self.lib_file

    def compile_shared_lib(self):
        raise BNGCompileError(
            self.model,
            "CSimulator compilation is not supported in BNG3's native environment",
        )

    @property
    def simulator(self):
        return self._simulator

    @simulator.setter
    def simulator(self, lib_file):
        raise BNGCompileError(
            self.model, "CSimulator is not supported in BNG3's native environment"
        )

    def simulate(self, t_start=0, t_end=10, n_steps=10):
        raise BNGSimError(
            "CSimulator simulation is not supported in BNG3's native environment"
        )
