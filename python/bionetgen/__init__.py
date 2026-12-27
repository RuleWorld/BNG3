"""BioNetGen: Rule-based modeling of biochemical systems.

This package provides a unified Python interface to the BioNetGen modeling
platform, backed by a compiled C++ engine for parsing, network generation,
and simulation.
"""

import os as _os

_USE_LEGACY = _os.environ.get("BIONETGEN_USE_PERL", "").lower() in ("1", "true", "yes")

if _USE_LEGACY:
    from bionetgen.compat.legacy_runner import load, run
    from bionetgen.compat.legacy_runner import LegacyModel as BioNetGenModel
else:
    from bionetgen.model import (
        BioNetGenModel,
        CRNComplex,
        CRNRateLaw,
        CRNReaction,
        CRNSpecies,
        _cpp as _native_cpp,
        load,
        run as _modern_run,
    )
    from bionetgen.dynamics import (
        SteadyStateResult,
        bifurcate,
        conservation_laws,
        jacobian,
        ode_rhs,
        steady_state,
    )
    from bionetgen.crnt import (
        CRNComplexProvenance,
        CRNObservableLink,
        CRNProvenance,
        CRNProvenanceError,
        CRNReactionProvenance,
        CRNRuleOrigin,
        CRNSpeciesProvenance,
        CRNTAnalysisResult,
        CRNTEligibility,
        CRNTLeanCertificate,
        CRNTLeanNetworkPayload,
        CRNTProjectionMap,
        CRNTSimulationAdvisory,
        CRNTUnsupportedSemanticsError,
        analyze_crnt_batch,
    )

    _MODERN_METHODS = frozenset({"ode", "ssa", "nf", "nfcore", "nfnext", "pla", "psa"})

    def gpu_backend_capabilities():
        """Report compiled GPU routes and whether their devices are available.

        The returned route names distinguish finite-network batch SSA from
        the currently narrower NFnext unary state-change GPU implementation.
        """
        if _native_cpp is None or not hasattr(_native_cpp, "gpu_backend_capabilities"):
            raise RuntimeError(
                "this installation does not include GPU backend metadata"
            )
        return _native_cpp.gpu_backend_capabilities()

    def gpu_backends():
        """Report finite-network batched-SSA GPU backend compilation and availability."""
        if _native_cpp is None or not hasattr(_native_cpp, "gpu_backends"):
            raise RuntimeError(
                "this installation does not include GPU backend metadata"
            )
        return _native_cpp.gpu_backends()

    def default_gpu_backend() -> str:
        """Return the default available finite-network batched-SSA GPU backend name."""
        if _native_cpp is None or not hasattr(_native_cpp, "default_gpu_backend"):
            raise RuntimeError(
                "this installation does not include GPU backend metadata"
            )
        return _native_cpp.default_gpu_backend()

    from bionetgen.bngsim_backend import (
        bngsim_available,
        bngsim_capabilities,
        bngsim_version,
    )

    _RUN_OUT_MISSING = object()
    _LEGACY_RUN_POSITIONALS = (
        "suppress",
        "timeout",
        "simulator",
        "format",
        "method",
        "t_span",
        "n_points",
    )

    class _OmittedRunArgument:
        def __repr__(self):
            return "<omitted>"

    _RUN_ARGUMENT_MISSING = _OmittedRunArgument()

    def run(
        path,
        *args,
        method=_RUN_ARGUMENT_MISSING,
        t_end=_RUN_ARGUMENT_MISSING,
        n_steps=_RUN_ARGUMENT_MISSING,
        **kwargs,
    ):
        """Run a model through the modern or PyBioNetGen-compatible API.

        Modern calls return a :class:`SimResult`; the second positional
        argument may be a supported simulation method, followed by positional
        ``t_end`` and ``n_steps`` values. A non-method path-like second
        positional argument (including explicit ``None``), or the legacy
        ``out=`` keyword, selects the PyBioNetGen file-runner contract and
        returns a :class:`BNGResult`.
        File-runner positionals after the output path follow the legacy order:
        ``suppress``, ``timeout``, ``simulator``, ``format``, ``method``,
        ``t_span``, and ``n_points``. Use ``out=`` when an output directory's
        name matches a method.
        """
        legacy_out = kwargs.pop("out", _RUN_OUT_MISSING)
        legacy_requested = legacy_out is not _RUN_OUT_MISSING
        method_was_provided = method is not _RUN_ARGUMENT_MISSING
        end_was_provided = t_end is not _RUN_ARGUMENT_MISSING
        steps_were_provided = n_steps is not _RUN_ARGUMENT_MISSING

        if args:
            second = args[0]
            if isinstance(second, str) and second.lower() in _MODERN_METHODS:
                if method_was_provided:
                    raise TypeError("run() got multiple values for argument 'method'")
                method = second
                method_was_provided = True
                remaining = args[1:]
            elif second is None or isinstance(second, (str, _os.PathLike)):
                if legacy_requested:
                    raise TypeError("run() got multiple values for argument 'out'")
                legacy_out = second
                legacy_requested = True
                remaining = args[1:]
                if len(remaining) > len(_LEGACY_RUN_POSITIONALS):
                    raise TypeError(
                        "run() accepts at most nine positional arguments in the "
                        "file-runner form"
                    )
                for name, value in zip(_LEGACY_RUN_POSITIONALS, remaining):
                    if name == "method":
                        if method_was_provided:
                            raise TypeError(
                                "run() got multiple values for argument 'method'"
                            )
                        method = value
                        method_was_provided = True
                    else:
                        if name in kwargs:
                            raise TypeError(
                                f"run() got multiple values for argument '{name}'"
                            )
                        kwargs[name] = value
            else:
                raise TypeError(
                    "the second positional argument must be a simulation method "
                    "or output path"
                )

            if isinstance(second, str) and second.lower() in _MODERN_METHODS:
                if len(remaining) > 2:
                    raise TypeError("run() accepts at most four positional arguments")
                if remaining:
                    if end_was_provided:
                        raise TypeError(
                            "run() got multiple values for argument 't_end'"
                        )
                    t_end = remaining[0]
                    end_was_provided = True
                if len(remaining) > 1:
                    if steps_were_provided:
                        raise TypeError(
                            "run() got multiple values for argument 'n_steps'"
                        )
                    n_steps = remaining[1]
                    steps_were_provided = True

        if method is _RUN_ARGUMENT_MISSING or method is None:
            method_name = "ode"
            method_override = None
        elif isinstance(method, str) and method.lower() in _MODERN_METHODS:
            method_name = method.lower()
            method_override = method_name
        else:
            raise ValueError(
                f"unsupported simulation method {method!r}; use "
                "ode, ssa, nf, nfcore, nfnext, pla, or psa"
            )

        if t_end is _RUN_ARGUMENT_MISSING:
            t_end = 100.0
        if n_steps is _RUN_ARGUMENT_MISSING:
            n_steps = 100

        if legacy_requested:
            from bionetgen.compat.runner import run as _compat_run

            options = dict(kwargs)
            options["method"] = method_override
            if end_was_provided:
                options["t_end"] = t_end
            if steps_were_provided:
                options["n_steps"] = n_steps
            return _compat_run(
                path,
                out=None if legacy_out is _RUN_OUT_MISSING else legacy_out,
                **options,
            )

        from bionetgen.compat.runner import (
            _is_bngmodel_object,
            _materialize_bngmodel,
        )

        if _is_bngmodel_object(path):
            from pathlib import Path
            from tempfile import TemporaryDirectory

            with TemporaryDirectory(prefix="bng3-model-") as model_dir:
                materialized = _materialize_bngmodel(path, Path(model_dir))
                return _modern_run(
                    materialized,
                    method=method_name,
                    t_end=t_end,
                    n_steps=n_steps,
                    **kwargs,
                )

        return _modern_run(
            path, method=method_name, t_end=t_end, n_steps=n_steps, **kwargs
        )


from bionetgen.result import GpuBatchSimResult, SimResult
from bionetgen.bngir import EqualityUndecided, from_bngir, semantic_equal, to_bngir
from bionetgen.scan import ScanResult, ScanResult2D, parameter_scan, parameter_scan_2d
from bionetgen.sensitivity import SensitivityResult, sensitivity_analysis
from bionetgen.core.exc import BNGError

from bionetgen.sbml import BioNetGenError, from_sbml, sbml_to_bngl
from bionetgen.builder import ModelBuilder

__version__ = "3.0.0a1"


def __getattr__(name):
    """Load legacy public names lazily to keep optional imports optional."""
    if name == "defaults":
        # Defer legacy defaults setup until first access. The defaults module
        # supports the optional Cement dependency; other import failures must
        # remain visible instead of turning this public export into None.
        from bionetgen.core.defaults import defaults as _defaults

        globals()["defaults"] = _defaults
        return _defaults
    if name == "bngmodel":
        from bionetgen.modelapi.model import bngmodel

        return bngmodel
    if name == "sim_getter":
        from bionetgen.simulator.simulators import sim_getter

        return sim_getter
    if name == "BNGResult":
        from bionetgen.core.tools.result import BNGResult

        return BNGResult
    if name in {"SympyOdes", "export_sympy_odes", "extract_odes_from_mexfile"}:
        try:
            from bionetgen.modelapi.sympy_odes import (
                SympyOdes,
                export_sympy_odes,
                extract_odes_from_mexfile,
            )

            value = locals()[name]
        except ImportError:

            def _missing_sympy(*args, **kwargs):
                raise ImportError(
                    "SymPy is required for SympyOdes/export_sympy_odes; "
                    "install the optional 'sympy' dependency"
                )

            class SympyOdes:  # type: ignore[no-redef]
                pass

            if name == "SympyOdes":
                value = SympyOdes
            else:
                value = _missing_sympy
        globals()[name] = value
        return value
    if name in {
        "GlobalSensitivityResult",
        "global_sensitivity",
        "global_sensitivity_callable",
    }:
        from bionetgen import gsa as _gsa_mod

        value = getattr(_gsa_mod, name)
        globals()[name] = value
        return value
    if name in {
        "GLOBALLY_IDENTIFIABLE",
        "LOCALLY_IDENTIFIABLE",
        "NON_IDENTIFIABLE",
        "StructuralIdentifiabilityResult",
        "SymbolicODESystem",
        "UnsupportedModelError",
        "extract_symbolic_ode_system",
        "structural_identifiability",
        "structural_identifiability_ode",
    }:
        from bionetgen import identifiability as _si_mod

        value = getattr(_si_mod, name)
        globals()[name] = value
        return value
    if name == "BNGSIM_AVAILABLE":
        try:
            from bionetgen.core.tools.bngsim_bridge import BNGSIM_AVAILABLE as value
        except Exception:
            value = False
        globals()["BNGSIM_AVAILABLE"] = value
        return value
    if name == "BNGSIM_VERSION":
        try:
            from bionetgen.core.tools.bngsim_bridge import BNGSIM_VERSION as value
        except Exception:
            value = None
        globals()["BNGSIM_VERSION"] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


__all__ = [
    "load",
    "run",
    "bngmodel",
    "sim_getter",
    "BNGResult",
    "SympyOdes",
    "export_sympy_odes",
    "extract_odes_from_mexfile",
    "BioNetGenModel",
    "SimResult",
    "ScanResult",
    "ScanResult2D",
    "parameter_scan",
    "parameter_scan_2d",
    "SensitivityResult",
    "sensitivity_analysis",
    "GlobalSensitivityResult",
    "global_sensitivity",
    "global_sensitivity_callable",
    "GLOBALLY_IDENTIFIABLE",
    "LOCALLY_IDENTIFIABLE",
    "NON_IDENTIFIABLE",
    "StructuralIdentifiabilityResult",
    "SymbolicODESystem",
    "UnsupportedModelError",
    "extract_symbolic_ode_system",
    "structural_identifiability",
    "structural_identifiability_ode",
    "from_sbml",
    "sbml_to_bngl",
    "ModelBuilder",
    "BioNetGenError",
    "to_bngir",
    "from_bngir",
    "semantic_equal",
    "EqualityUndecided",
    "__version__",
    "defaults",
    "BNGSIM_AVAILABLE",
    "BNGSIM_VERSION",
]

from . import petab  # noqa: E402

if not _USE_LEGACY:
    __all__.extend(
        [
            "petab",
            "CRNSpecies",
            "CRNComplex",
            "CRNRateLaw",
            "CRNReaction",
            "CRNProvenance",
            "CRNSpeciesProvenance",
            "CRNComplexProvenance",
            "CRNReactionProvenance",
            "CRNRuleOrigin",
            "CRNObservableLink",
            "CRNTEligibility",
            "CRNTProjectionMap",
            "CRNTLeanNetworkPayload",
            "CRNTAnalysisResult",
            "CRNTLeanCertificate",
            "CRNTSimulationAdvisory",
            "analyze_crnt_batch",
            "CRNProvenanceError",
            "CRNTUnsupportedSemanticsError",
            "GpuBatchSimResult",
            "bngsim_available",
            "bngsim_capabilities",
            "bngsim_version",
            "default_gpu_backend",
            "gpu_backend_capabilities",
            "gpu_backends",
            "SteadyStateResult",
            "bifurcate",
            "conservation_laws",
            "jacobian",
            "ode_rhs",
            "steady_state",
        ]
    )
