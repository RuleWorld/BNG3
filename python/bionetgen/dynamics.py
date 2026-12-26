"""Dynamical systems analysis for BioNetGen models.

Provides moiety conservation laws, instantaneous ODE right-hand side and
Jacobian evaluation, steady-state computation with reduced-Jacobian stability
eigenvalues and steady-state sensitivities, and continuation scans (bifurcate).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
import math
from typing import Any

import numpy as np


@dataclass
class SteadyStateResult:
    """Result of a steady-state calculation on a BioNetGen model."""

    converged: bool
    state: np.ndarray
    species_names: list[str]
    observables: dict[str, float]
    observable_names: list[str]
    eigenvalues: np.ndarray
    residual_norm: float
    sensitivity_params: list[str] = field(default_factory=list)
    sensitivities_species: np.ndarray | None = None
    sensitivities_observables: np.ndarray | None = None

    def to_dict(self) -> dict[str, float]:
        """Return ``{species_name: concentration}`` at the steady state."""
        return {
            name: float(val)
            for name, val in zip(self.species_names, self.state.tolist())
        }


def _rref(matrix: np.ndarray, tol: float = 1e-10) -> tuple[np.ndarray, list[int]]:
    """Compute row-reduced echelon form and pivot column indices."""
    A = np.array(matrix, dtype=float, copy=True)
    m, n = A.shape
    pivots: list[int] = []
    row = 0
    for col in range(n):
        if row >= m:
            break
        piv = row + int(np.argmax(np.abs(A[row:, col])))
        if abs(A[piv, col]) <= tol:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        A[row, :] /= A[row, col]
        for i in range(m):
            if i != row and abs(A[i, col]) > tol:
                A[i, :] -= A[i, col] * A[row, :]
        pivots.append(col)
        row += 1
    A[np.abs(A) <= tol] = 0.0
    return A, pivots


def _clean_law_row(vec: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    """Normalize a conservation-law row so its first nonzero entry is positive."""
    row = np.array(vec, dtype=float, copy=True)
    row[np.abs(row) <= tol] = 0.0
    nz = np.flatnonzero(row)
    if nz.size == 0:
        return row
    if row[nz[0]] < 0:
        row = -row
    # Scale to integers if all nonzero entries are close to small rationals.
    min_abs = float(np.min(np.abs(row[nz])))
    if min_abs > tol:
        scaled = row / min_abs
        if np.allclose(scaled, np.round(scaled), atol=1e-7):
            row = np.round(scaled)
    row[np.abs(row) <= tol] = 0.0
    return row


def _try_append_law(
    laws_list: list[np.ndarray], vec_full: np.ndarray, tol: float = 1e-10
) -> bool:
    """Append ``vec_full`` to ``laws_list`` if linearly independent."""
    v = _clean_law_row(vec_full, tol=tol)
    if not np.any(v):
        return False
    if not laws_list:
        laws_list.append(v)
        return True
    mat = np.vstack([*laws_list, v])
    if np.linalg.matrix_rank(mat, tol=tol) > len(laws_list):
        laws_list.append(v)
        return True
    return False


def _collect_molecule_laws(
    laws_list: list[np.ndarray],
    n_laws: int,
    n_sp: int,
    dyn_indices: list[int],
    N_dyn: np.ndarray,
    molecule_stoich: Sequence[dict[str, int]],
    tol: float,
) -> None:
    """Populate canonical non-negative integer molecule-moiety conservation laws."""
    mol_names: list[str] = []
    seen_mols: set[str] = set()
    for entry in molecule_stoich:
        for name in entry:
            if name not in seen_mols:
                seen_mols.add(name)
                mol_names.append(name)
    for mol_name in mol_names:
        if len(laws_list) >= n_laws:
            break
        vec = np.zeros(n_sp, dtype=float)
        for idx in dyn_indices:
            vec[idx] = float(molecule_stoich[idx].get(mol_name, 0))
        if np.any(vec) and np.all(np.abs(vec[dyn_indices] @ N_dyn) <= tol):
            _try_append_law(laws_list, vec, tol=tol)


def _conserved_subspace(
    stoich: np.ndarray,
    fixed_mask: Sequence[bool],
    molecule_stoich: Sequence[dict[str, int]] | None = None,
    tol: float = 1e-10,
) -> dict[str, Any]:
    """Build conservation laws and independent/dependent variable reduction."""
    n_sp, _ = stoich.shape
    dyn_indices = [i for i in range(n_sp) if not fixed_mask[i]]
    if not dyn_indices:
        return {
            "n_laws": 0,
            "coefficients": np.zeros((0, n_sp), dtype=float),
            "independent_indices": [],
            "dependent_indices": [],
            "L": np.zeros((n_sp, 0), dtype=float),
        }

    N_dyn = np.asarray(stoich[dyn_indices, :], dtype=float)
    _, pivots_dyn = _rref(N_dyn.T, tol=tol)
    ind_full = [dyn_indices[j] for j in pivots_dyn]
    ind_set = set(ind_full)
    dep_full = [i for i in dyn_indices if i not in ind_set]

    rank = len(pivots_dyn)
    n_laws = len(dyn_indices) - rank

    # Linear map L such that delta_y = L @ delta_x_I preserves all conservation laws
    L = np.zeros((n_sp, rank), dtype=float)
    if rank > 0:
        N_I = N_dyn[pivots_dyn, :]
        L_dyn = N_dyn @ np.linalg.pinv(N_I)
        L_dyn[np.abs(L_dyn) <= tol] = 0.0
        for local_i, full_i in enumerate(dyn_indices):
            L[full_i, :] = L_dyn[local_i, :]

    laws_list: list[np.ndarray] = []
    if n_laws > 0 and molecule_stoich is not None:
        _collect_molecule_laws(
            laws_list, n_laws, n_sp, dyn_indices, N_dyn, molecule_stoich, tol
        )

    # Complete the conservation-law basis from the left nullspace of N_dyn.
    if len(laws_list) < n_laws:
        _, _, vt_null = np.linalg.svd(N_dyn.T, full_matrices=True)
        null_basis = vt_null[rank:, :]
        if null_basis.shape[0] > 0:
            rref_null, _ = _rref(null_basis, tol=tol)
            for r_idx in range(rref_null.shape[0]):
                if len(laws_list) >= n_laws:
                    break
                vec = np.zeros(n_sp, dtype=float)
                for local_i, full_i in enumerate(dyn_indices):
                    vec[full_i] = rref_null[r_idx, local_i]
                _try_append_law(laws_list, vec, tol=tol)

    coeffs = np.vstack(laws_list) if laws_list else np.zeros((0, n_sp), dtype=float)
    return {
        "n_laws": int(coeffs.shape[0]),
        "coefficients": coeffs,
        "independent_indices": ind_full,
        "dependent_indices": dep_full,
        "L": L,
    }


def conservation_laws(model) -> dict[str, Any]:
    """Compute moiety conservation laws for a model's generated reaction network.

    Returns a dictionary with keys ``n_laws``, ``coefficients`` (2D array of
    shape ``(n_laws, n_species)``), ``constants`` (1D array of conserved
    totals for the current state), ``independent_indices``, and
    ``dependent_indices``.
    """
    network = model._get_crn_network()
    stoich = np.asarray(network.stoichiometric_matrix, dtype=float)
    fixed_mask = list(
        getattr(network, "species_is_constant", [False] * stoich.shape[0])
    )
    mol_stoich = getattr(network, "species_molecule_stoichiometry", None)
    sub = _conserved_subspace(stoich, fixed_mask, molecule_stoich=mol_stoich)
    state = model.get_state()
    constants = (
        sub["coefficients"] @ state if sub["n_laws"] > 0 else np.zeros(0, dtype=float)
    )
    return {
        "n_laws": sub["n_laws"],
        "coefficients": sub["coefficients"],
        "constants": constants,
        "independent_indices": sub["independent_indices"],
        "dependent_indices": sub["dependent_indices"],
    }


def ode_rhs(model, state: Sequence[float], time: float = 0.0) -> np.ndarray:
    """Evaluate instantaneous ODE derivatives ``dy/dt`` at ``state``."""
    from bionetgen.model import _cpp

    if _cpp is None:
        raise RuntimeError("Native C++ backend is required for ode_rhs()")
    network = model._get_crn_network()
    rhs_fn = _cpp.ode_rhs if hasattr(_cpp, "ode_rhs") else _cpp._validation_ode_rhs
    vec = [float(x) for x in state]
    deriv = rhs_fn(model._model, network, float(time), vec, model._source_path or "")
    return np.asarray(deriv, dtype=float)


def jacobian(
    model,
    state: Sequence[float],
    time: float = 0.0,
    eps: float = 1e-7,
) -> np.ndarray:
    """Compute the ODE state Jacobian ``df/dy`` at ``state`` by central differences."""
    y = np.asarray(state, dtype=float)
    n = y.size
    J = np.zeros((n, n), dtype=float)
    for j in range(n):
        h = eps * max(1.0, abs(float(y[j])))
        y_plus = y.copy()
        y_minus = y.copy()
        y_plus[j] += h
        y_minus[j] -= h
        f_plus = ode_rhs(model, y_plus, time=time)
        f_minus = ode_rhs(model, y_minus, time=time)
        J[:, j] = (f_plus - f_minus) / (2.0 * h)
    return J


def _observable_projection(model, network) -> tuple[list[str], np.ndarray]:
    """Return ``(observable_names, weight_matrix)`` with shape ``(n_obs, n_sp)``."""
    from bionetgen.model import _cpp

    raw = _cpp.observable_species_weights(model._model, network)
    n_sp = network.num_species
    names: list[str] = []
    W = np.zeros((len(raw), n_sp), dtype=float)
    for i, (obs_name, _obs_type, pairs) in enumerate(raw):
        names.append(str(obs_name))
        for sp_idx, weight in pairs:
            W[i, int(sp_idx)] = float(weight)
    return names, W


def _newton_refine(
    model,
    y_init: np.ndarray,
    ind: list[int],
    dyn_indices: list[int],
    L: np.ndarray,
    tol: float,
    max_iter: int,
) -> tuple[np.ndarray, float]:
    """Run damped reduced-space Newton refinement while preserving conserved totals."""
    y = y_init.copy()
    y_anchor = y.copy()
    x_ind = y[ind].copy()
    res_norm = float(np.max(np.abs(ode_rhs(model, y)[dyn_indices])))

    for _ in range(max_iter):
        f_full = ode_rhs(model, y)
        res_norm = float(np.max(np.abs(f_full[dyn_indices])))
        if res_norm <= tol:
            break
        J_full = jacobian(model, y)
        J_red = J_full[np.ix_(ind, range(y.size))] @ L
        f_ind = f_full[ind]
        try:
            step = np.linalg.solve(J_red, -f_ind)
        except np.linalg.LinAlgError:
            step, *_ = np.linalg.lstsq(J_red, -f_ind, rcond=None)

        alpha = 1.0
        improved = False
        while alpha >= 1e-6:
            x_try = x_ind + alpha * step
            y_try = y_anchor + L @ (x_try - y_anchor[ind])
            f_try = ode_rhs(model, y_try)
            try_norm = float(np.max(np.abs(f_try[dyn_indices])))
            if math.isfinite(try_norm) and try_norm < res_norm:
                x_ind = x_try
                y = y_try
                res_norm = try_norm
                improved = True
                break
            alpha *= 0.5
        if not improved:
            break
    return y, res_norm


def _steady_state_sensitivities(
    model,
    y: np.ndarray,
    ind: list[int],
    L: np.ndarray,
    J_red: np.ndarray,
    W: np.ndarray,
    sensitivity_params: Sequence[str],
) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Compute steady-state sensitivities ``dy*/dp`` and ``dO*/dp``."""
    sens_params_list = list(sensitivity_params)
    n_p = len(sens_params_list)
    sens_species = np.zeros((y.size, n_p), dtype=float)
    if ind and n_p > 0:
        for j, pname in enumerate(sens_params_list):
            p_orig = float(model.get_parameter(pname).value)
            h = 1e-6 * max(1.0, abs(p_orig))
            try:
                model._model.set_parameter(pname, p_orig + h)
                f_plus = ode_rhs(model, y)[ind]
                model._model.set_parameter(pname, p_orig - h)
                f_minus = ode_rhs(model, y)[ind]
            finally:
                model._model.set_parameter(pname, p_orig)
            df_dp = (f_plus - f_minus) / (2.0 * h)
            try:
                dx_ind_dp = np.linalg.solve(J_red, -df_dp)
            except np.linalg.LinAlgError:
                dx_ind_dp, *_ = np.linalg.lstsq(J_red, -df_dp, rcond=None)
            sens_species[:, j] = L @ dx_ind_dp
    return sens_params_list, sens_species, W @ sens_species


def steady_state(
    model,
    method: str = "newton",
    *,
    t_end: float = 1e4,
    rtol: float = 1e-10,
    atol: float = 1e-12,
    tol: float = 1e-10,
    max_iter: int = 50,
    sensitivity_params: Sequence[str] | None = None,
) -> SteadyStateResult:
    """Compute a steady state, its reduced-Jacobian eigenvalues, and optional sensitivities.

    Parameters
    ----------
    model : BioNetGenModel
        Model whose steady state is to be found from its current state.
    method : str
        ``"newton"`` (default: CVODE approach followed by reduced-space damped
        Newton refinement) or ``"simulate"`` (CVODE integration with
        ``steady_state=True`` only).
    t_end : float
        Maximum simulation time for the initial ODE integration phase.
    rtol, atol : float
        CVODE solver tolerances.
    tol : float
        Residual convergence tolerance for Newton refinement.
    max_iter : int
        Maximum Newton iterations.
    sensitivity_params : sequence of str, optional
        Parameter names for which steady-state sensitivities ``dy*/dp`` and
        ``dO*/dp`` are computed by differentiating the reduced steady-state
        equations (holding conserved totals fixed).
    """
    method_norm = str(method).strip().lower()
    if method_norm not in {"newton", "simulate"}:
        raise ValueError(
            f"Unsupported steady_state method '{method}'; use 'newton' or 'simulate'"
        )

    network = model._get_crn_network()
    sim_res = model.simulate(
        method="ode",
        t_end=t_end,
        n_steps=2,
        rtol=rtol,
        atol=atol,
        steady_state=True,
        steady_state_tol=tol,
    )
    if sim_res.concentrations is None or len(sim_res.concentrations) == 0:
        raise RuntimeError("ODE simulation did not return species concentrations")
    y = np.asarray(sim_res.concentrations[-1], dtype=float).copy()

    stoich = np.asarray(network.stoichiometric_matrix, dtype=float)
    fixed_mask = list(getattr(network, "species_is_constant", [False] * y.size))
    mol_stoich = getattr(network, "species_molecule_stoichiometry", None)
    sub = _conserved_subspace(stoich, fixed_mask, molecule_stoich=mol_stoich)
    ind = sub["independent_indices"]
    L = sub["L"]
    dyn_indices = [i for i in range(y.size) if not fixed_mask[i]]

    f_full = ode_rhs(model, y)
    res_norm = float(np.max(np.abs(f_full[dyn_indices]))) if dyn_indices else 0.0
    if method_norm == "newton" and ind:
        y, res_norm = _newton_refine(model, y, ind, dyn_indices, L, tol, max_iter)
    converged = res_norm <= tol

    if ind:
        J_full = jacobian(model, y)
        J_red = J_full[np.ix_(ind, range(y.size))] @ L
        eigvals = np.linalg.eigvals(J_red)
        eigvals = eigvals[np.argsort(-eigvals.real)]
    else:
        J_red = np.zeros((0, 0), dtype=float)
        eigvals = np.zeros(0, dtype=complex)

    obs_names, W = _observable_projection(model, network)
    obs_vals = W @ y
    observables = {name: float(val) for name, val in zip(obs_names, obs_vals.tolist())}

    sens_params_list: list[str] = []
    sens_species: np.ndarray | None = None
    sens_obs: np.ndarray | None = None
    if sensitivity_params is not None:
        sens_params_list, sens_species, sens_obs = _steady_state_sensitivities(
            model, y, ind, L, J_red, W, sensitivity_params
        )

    return SteadyStateResult(
        converged=converged,
        state=y,
        species_names=list(network.species_names),
        observables=observables,
        observable_names=obs_names,
        eigenvalues=eigvals,
        residual_norm=res_norm,
        sensitivity_params=sens_params_list,
        sensitivities_species=sens_species,
        sensitivities_observables=sens_obs,
    )


def bifurcate(
    model,
    parameter: str,
    values: Sequence[float],
    *,
    method: str = "ode",
    t_end: float = 1000.0,
    n_steps: int = 10,
    **kwargs,
):
    """Run a 1D continuation scan (bifurcation sweep) along ``values``.

    Unlike :func:`parameter_scan`, each parameter value starts from the final
    state of the previous value so the scan follows a branch of steady states.
    """
    from bionetgen.scan import ScanResult

    vals = [float(v) for v in values]
    if not vals:
        raise ValueError("values must be non-empty")

    orig_val = float(model.get_parameter(parameter).value)
    results = []
    try:
        for i, val in enumerate(vals):
            model.set_parameter(parameter, val)
            if (
                i > 0
                and results[-1].concentrations is not None
                and len(results[-1].concentrations) > 0
            ):
                model.set_state(results[-1].concentrations[-1])
            res = model.simulate(
                method=method,
                t_end=t_end,
                n_steps=n_steps,
                **kwargs,
            )
            results.append(res)
        if (
            results
            and results[-1].concentrations is not None
            and len(results[-1].concentrations) > 0
        ):
            model.set_state(results[-1].concentrations[-1])
    finally:
        model.set_parameter(parameter, orig_val)

    return ScanResult(
        parameter_name=parameter,
        parameter_values=np.asarray(vals, dtype=float),
        results=results,
        simulation_kwargs={
            "method": method,
            "t_end": t_end,
            "n_steps": n_steps,
            **kwargs,
        },
    )


__all__ = [
    "SteadyStateResult",
    "conservation_laws",
    "ode_rhs",
    "jacobian",
    "steady_state",
    "bifurcate",
]
