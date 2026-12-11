"""Motor-cortex (M1) source equations for the V4 upstream neural simulator.

This module contains the biological vector field and the baseline deterministic
integration harness. Spectral validation and CST projection remain separate so
each stage can be tested independently.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
import numpy as np

from .v4_core import (
    M1Config,
    V4Config,
    generate_background_drive,
    sigmoid_rate,
    validate_config,
)


def m1_rhs(state, t: float, params: M1Config, external_drive: float) -> np.ndarray:
    """Return derivatives for the baseline two-population M1 E/I model.

    The engineering baseline is a Wilson-Cowan-like neural mass:

        tau_E dE/dt = -E + S_E(w_EE E - w_EI I + g_E D)
        tau_I dI/dt = -I + S_I(w_IE E - w_II I + g_I D)

    Coupling convention is **target first, source second**:
    ``w_ee`` is E->E, ``w_ei`` is I->E, ``w_ie`` is E->I, and ``w_ii``
    is I->I. Inhibitory terms enter with an explicit minus sign.
    """
    y = np.asarray(state, dtype=float)
    if y.shape != (2,):
        raise ValueError("state must contain exactly two values: [E, I].")
    if not np.all(np.isfinite(y)):
        raise ValueError("state values must be finite.")
    if not math.isfinite(t):
        raise ValueError("t must be finite.")
    if not isinstance(params, M1Config):
        raise TypeError("params must be an M1Config instance.")
    if not math.isfinite(external_drive):
        raise ValueError("external_drive must be finite.")

    positive = {
        "tau_e_s": params.tau_e_s,
        "tau_i_s": params.tau_i_s,
        "sigmoid_gain_e": params.sigmoid_gain_e,
        "sigmoid_gain_i": params.sigmoid_gain_i,
        "max_activity_e": params.max_activity_e,
        "max_activity_i": params.max_activity_i,
    }
    for name, value in positive.items():
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"params.{name} must be finite and > 0.")

    finite = {
        "w_ee": params.w_ee,
        "w_ei": params.w_ei,
        "w_ie": params.w_ie,
        "w_ii": params.w_ii,
        "sigmoid_threshold_e": params.sigmoid_threshold_e,
        "sigmoid_threshold_i": params.sigmoid_threshold_i,
        "external_gain_e": params.external_gain_e,
        "external_gain_i": params.external_gain_i,
    }
    for name, value in finite.items():
        if not math.isfinite(value):
            raise ValueError(f"params.{name} must be finite.")
    if params.external_gain_e < 0 or params.external_gain_i < 0:
        raise ValueError("M1 external-drive gains must be >= 0.")

    e, i = float(y[0]), float(y[1])
    input_e = (
        params.w_ee * e
        - params.w_ei * i
        + params.external_gain_e * external_drive
    )
    input_i = (
        params.w_ie * e
        - params.w_ii * i
        + params.external_gain_i * external_drive
    )

    target_e = sigmoid_rate(
        input_e,
        gain=params.sigmoid_gain_e,
        threshold=params.sigmoid_threshold_e,
        max_rate=params.max_activity_e,
    )
    target_i = sigmoid_rate(
        input_i,
        gain=params.sigmoid_gain_i,
        threshold=params.sigmoid_threshold_i,
        max_rate=params.max_activity_i,
    )

    d_e = (-e + target_e) / params.tau_e_s
    d_i = (-i + target_i) / params.tau_i_s
    return np.array([d_e, d_i], dtype=float)


@dataclass(frozen=True)
class M1SimulationResult:
    """Container returned by :func:`simulate_m1_source`.

    The primary arrays contain only the analyzed recording after warm-up. The
    warm-up arrays are retained separately for diagnostics and transparency.
    Analysis time is reset to zero; warm-up time runs from ``-warmup_s`` to one
    sample before zero.
    """

    time_s: np.ndarray
    background_drive: np.ndarray
    e: np.ndarray
    i: np.ndarray
    source_output: np.ndarray
    warmup_time_s: np.ndarray
    warmup_background_drive: np.ndarray
    warmup_e: np.ndarray
    warmup_i: np.ndarray
    warmup_s: float
    integration_method: str = "rk4_fixed_step"


def _sample_count(duration_s: float, fs_hz: float, name: str) -> int:
    """Return an exact integer sample count for a duration and sampling rate."""
    n_float = duration_s * fs_hz
    n = int(round(n_float))
    if not math.isclose(n_float, n, rel_tol=0.0, abs_tol=1e-9):
        raise ValueError(f"{name} * simulation.fs_hz must be an integer number of samples.")
    return n


def _make_time_vector(duration_s: float, fs_hz: float) -> np.ndarray:
    """Return the canonical analyzed-recording time vector."""
    n_samples = _sample_count(duration_s, fs_hz, "simulation.duration_s")
    if n_samples < 2:
        raise ValueError("Analyzed simulation must contain at least two samples.")
    return np.arange(n_samples, dtype=float) / fs_hz


def simulate_m1_source(config: V4Config, rng: np.random.Generator) -> M1SimulationResult:
    """Simulate the baseline stochastic M1 E/I population model with warm-up.

    ``simulation.duration_s`` is the analyzed recording duration.
    ``simulation.warmup_s`` is simulated first and discarded from the primary
    outputs so arbitrary initial conditions do not contaminate PSDs or traces.
    Warm-up trajectories are retained separately in the result for diagnostics.

    The function deliberately does **not** tune or force beta activity. It uses
    the current parameter set exactly as specified, generates one stationary OU
    background drive across warm-up + recording, and integrates with a fixed-step
    fourth-order Runge-Kutta (RK4) scheme.
    """
    if not isinstance(config, V4Config):
        raise TypeError("config must be a V4Config instance.")
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator, e.g. make_rng(seed).")
    validate_config(config)

    fs = config.simulation.fs_hz
    n_analysis = _sample_count(config.simulation.duration_s, fs, "simulation.duration_s")
    if n_analysis < 2:
        raise ValueError("Analyzed simulation must contain at least two samples.")
    n_warmup = _sample_count(config.simulation.warmup_s, fs, "simulation.warmup_s")
    n_total = n_warmup + n_analysis

    total_time_s = np.arange(n_total, dtype=float) / fs
    p = config.m1
    drive = generate_background_drive(
        total_time_s,
        mean=p.background_mean,
        sigma=p.background_sigma,
        tau=p.background_tau_s,
        rng=rng,
    )

    states = np.empty((n_total, 2), dtype=float)
    states[0] = (p.initial_e, p.initial_i)
    dt = 1.0 / fs

    for idx in range(n_total - 1):
        state = states[idx]
        t0 = total_time_s[idx]
        d0 = float(drive[idx])
        d1 = float(drive[idx + 1])
        d_mid = 0.5 * (d0 + d1)

        k1 = m1_rhs(state, t0, p, d0)
        k2 = m1_rhs(state + 0.5 * dt * k1, t0 + 0.5 * dt, p, d_mid)
        k3 = m1_rhs(state + 0.5 * dt * k2, t0 + 0.5 * dt, p, d_mid)
        k4 = m1_rhs(state + dt * k3, total_time_s[idx + 1], p, d1)
        next_state = state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        if not np.all(np.isfinite(next_state)):
            raise FloatingPointError(
                f"M1 integration became non-finite at sample {idx + 1} "
                f"(t={total_time_s[idx + 1]:.6f} s)."
            )
        states[idx + 1] = next_state

    analysis_slice = slice(n_warmup, n_total)
    warmup_slice = slice(0, n_warmup)
    analysis_time_s = np.arange(n_analysis, dtype=float) / fs
    if n_warmup:
        warmup_time_s = (np.arange(n_warmup, dtype=float) - n_warmup) / fs
    else:
        warmup_time_s = np.empty(0, dtype=float)

    e = states[analysis_slice, 0].copy()
    i = states[analysis_slice, 1].copy()
    return M1SimulationResult(
        time_s=analysis_time_s,
        background_drive=drive[analysis_slice].copy(),
        e=e,
        i=i,
        source_output=e.copy(),
        warmup_time_s=warmup_time_s,
        warmup_background_drive=drive[warmup_slice].copy(),
        warmup_e=states[warmup_slice, 0].copy(),
        warmup_i=states[warmup_slice, 1].copy(),
        warmup_s=float(config.simulation.warmup_s),
    )


@dataclass(frozen=True)
class M1LinearModeResult:
    """Local linear dynamics evaluated at a verified M1 fixed point."""

    fixed_point: np.ndarray
    jacobian: np.ndarray
    eigenvalues: np.ndarray
    stable: bool
    oscillatory: bool
    mode_frequency_hz: float
    max_real_part_s_inv: float
    decay_time_s: float | None


def thresholds_for_fixed_point(
    e_target: float,
    i_target: float,
    params: M1Config,
    external_drive: float | None = None,
) -> tuple[float, float]:
    """Derive sigmoid thresholds that make ``(E*, I*)`` an exact fixed point.

    All couplings, time constants, gains, and maximum activities are preserved.
    Only the two sigmoid thresholds implied by the requested operating point are
    returned. This is useful for studying how the E/I operating point changes
    local resonance without injecting any oscillatory input.
    """
    if not isinstance(params, M1Config):
        raise TypeError("params must be an M1Config instance.")
    if external_drive is None:
        external_drive = params.background_mean
    if not math.isfinite(external_drive):
        raise ValueError("external_drive must be finite.")

    for name, target, maximum, gain in (
        ("e_target", e_target, params.max_activity_e, params.sigmoid_gain_e),
        ("i_target", i_target, params.max_activity_i, params.sigmoid_gain_i),
    ):
        if not math.isfinite(target):
            raise ValueError(f"{name} must be finite.")
        if not math.isfinite(maximum) or maximum <= 0:
            raise ValueError(f"maximum activity for {name} must be finite and > 0.")
        if not math.isfinite(gain) or gain <= 0:
            raise ValueError(f"sigmoid gain for {name} must be finite and > 0.")
        if not (0.0 < target < maximum):
            raise ValueError(f"{name} must lie strictly between 0 and its maximum activity.")

    input_e_without_threshold = (
        params.w_ee * e_target
        - params.w_ei * i_target
        + params.external_gain_e * external_drive
    )
    input_i_without_threshold = (
        params.w_ie * e_target
        - params.w_ii * i_target
        + params.external_gain_i * external_drive
    )

    logit_e = math.log(e_target / (params.max_activity_e - e_target))
    logit_i = math.log(i_target / (params.max_activity_i - i_target))
    threshold_e = input_e_without_threshold - logit_e / params.sigmoid_gain_e
    threshold_i = input_i_without_threshold - logit_i / params.sigmoid_gain_i
    return float(threshold_e), float(threshold_i)


def m1_jacobian(state, params: M1Config, external_drive: float) -> np.ndarray:
    """Return the analytic 2x2 Jacobian of :func:`m1_rhs` at one state."""
    y = np.asarray(state, dtype=float)
    if y.shape != (2,) or not np.all(np.isfinite(y)):
        raise ValueError("state must be a finite two-element vector [E, I].")
    if not isinstance(params, M1Config):
        raise TypeError("params must be an M1Config instance.")
    if not math.isfinite(external_drive):
        raise ValueError("external_drive must be finite.")

    e, i = float(y[0]), float(y[1])
    input_e = params.w_ee * e - params.w_ei * i + params.external_gain_e * external_drive
    input_i = params.w_ie * e - params.w_ii * i + params.external_gain_i * external_drive
    target_e = sigmoid_rate(
        input_e,
        gain=params.sigmoid_gain_e,
        threshold=params.sigmoid_threshold_e,
        max_rate=params.max_activity_e,
    )
    target_i = sigmoid_rate(
        input_i,
        gain=params.sigmoid_gain_i,
        threshold=params.sigmoid_threshold_i,
        max_rate=params.max_activity_i,
    )
    slope_e = params.sigmoid_gain_e * target_e * (1.0 - target_e / params.max_activity_e)
    slope_i = params.sigmoid_gain_i * target_i * (1.0 - target_i / params.max_activity_i)

    return np.array(
        [
            [
                (-1.0 + slope_e * params.w_ee) / params.tau_e_s,
                (-slope_e * params.w_ei) / params.tau_e_s,
            ],
            [
                (slope_i * params.w_ie) / params.tau_i_s,
                (-1.0 - slope_i * params.w_ii) / params.tau_i_s,
            ],
        ],
        dtype=float,
    )


def analyze_m1_fixed_point(
    state,
    params: M1Config,
    external_drive: float | None = None,
    atol: float = 1e-8,
) -> M1LinearModeResult:
    """Verify a fixed point and return its local eigenmode properties."""
    if external_drive is None:
        external_drive = params.background_mean
    if not math.isfinite(atol) or atol <= 0:
        raise ValueError("atol must be finite and > 0.")

    y = np.asarray(state, dtype=float)
    if y.shape != (2,) or not np.all(np.isfinite(y)):
        raise ValueError("state must be a finite two-element vector [E, I].")
    residual = m1_rhs(y, 0.0, params, float(external_drive))
    if float(np.max(np.abs(residual))) > atol:
        raise ValueError(
            "state is not a fixed point within the requested tolerance; "
            f"max |dstate/dt|={float(np.max(np.abs(residual))):.6g}."
        )

    jac = m1_jacobian(y, params, float(external_drive))
    eig = np.linalg.eigvals(jac)
    max_real = float(np.max(np.real(eig)))
    stable = bool(max_real < 0.0)
    imag_abs = np.abs(np.imag(eig))
    mode_idx = int(np.argmax(imag_abs))
    mode_frequency = float(imag_abs[mode_idx] / (2.0 * math.pi))
    oscillatory = bool(mode_frequency > 0.0)
    decay_time = float(-1.0 / max_real) if stable and max_real < 0 else None

    return M1LinearModeResult(
        fixed_point=y.copy(),
        jacobian=jac,
        eigenvalues=np.asarray(eig, dtype=complex),
        stable=stable,
        oscillatory=oscillatory,
        mode_frequency_hz=mode_frequency,
        max_real_part_s_inv=max_real,
        decay_time_s=decay_time,
    )

# -----------------------------------------------------------------------------
# Frozen engineering preset used for initial CST integration.
# -----------------------------------------------------------------------------
M1_ENGINEERING_BASELINE_V1_OPERATING_POINT = (0.18, 0.30)
M1_ENGINEERING_BASELINE_V1_THRESHOLDS = (-0.2836525106, 2.0472978604)


def apply_m1_engineering_baseline_v1(config: V4Config) -> V4Config:
    """Return a copy of ``config`` using the frozen M1 engineering baseline v1.

    The preset corresponds to the Candidate-B operating point documented in
    the V4 master specification. Only the two sigmoid thresholds are changed;
    all other M1, stochastic-drive, simulation, and downstream parameters are
    preserved. This keeps the preset explicit while still allowing controlled
    sensitivity experiments around it.

    The locked operating point is E*=0.18, I*=0.30. The stored threshold values
    are checked against the analytic fixed-point derivation so accidental drift
    in the underlying E/I equations is detected immediately.
    """
    from dataclasses import replace

    if not isinstance(config, V4Config):
        raise TypeError("config must be a V4Config instance.")

    e_target, i_target = M1_ENGINEERING_BASELINE_V1_OPERATING_POINT
    derived_e, derived_i = thresholds_for_fixed_point(e_target, i_target, config.m1)
    locked_e, locked_i = M1_ENGINEERING_BASELINE_V1_THRESHOLDS
    if not (
        math.isclose(derived_e, locked_e, rel_tol=0.0, abs_tol=5e-10)
        and math.isclose(derived_i, locked_i, rel_tol=0.0, abs_tol=5e-10)
    ):
        raise ValueError(
            "Current M1 parameters are incompatible with engineering baseline v1; "
            "the analytically derived thresholds no longer match the locked preset."
        )

    return replace(
        config,
        m1=replace(
            config.m1,
            sigmoid_threshold_e=locked_e,
            sigmoid_threshold_i=locked_i,
        ),
    )
