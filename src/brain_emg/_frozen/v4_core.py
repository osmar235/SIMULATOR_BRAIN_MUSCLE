"""Core configuration and reproducibility utilities for the V4 upstream neural simulator.

This module intentionally contains no neural simulation. It establishes the
reproducible foundation used by later M1, reticular, projection, spinal, and
analysis modules.
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Tuple
import math
import numpy as np


@dataclass
class SimulationConfig:
    duration_s: float = 20.0
    warmup_s: float = 5.0
    fs_hz: float = 1000.0
    seed: int = 64


@dataclass
class M1Config:
    tau_e_s: float = 0.010
    tau_i_s: float = 0.020
    # Coupling convention uses target population first, source second:
    # w_ee = E->E, w_ei = I->E, w_ie = E->I, w_ii = I->I.
    w_ee: float = 10.0
    w_ei: float = 12.0
    w_ie: float = 10.0
    w_ii: float = 2.0
    # Population transfer-function parameters. E and I are normalized
    # activity/rate-like states; these defaults are engineering placeholders.
    sigmoid_gain_e: float = 1.0
    sigmoid_gain_i: float = 1.0
    sigmoid_threshold_e: float = 0.0
    sigmoid_threshold_i: float = 0.0
    max_activity_e: float = 1.0
    max_activity_i: float = 1.0
    # Initial normalized population activities for deterministic integration.
    initial_e: float = 0.10
    initial_i: float = 0.10
    # One external/background signal is routed to both populations through
    # explicit gains. Separate E/I drives can be added later if required.
    external_gain_e: float = 1.0
    external_gain_i: float = 1.0
    background_mean: float = 0.0
    background_sigma: float = 0.15
    background_tau_s: float = 0.050


@dataclass
class ReticularConfig:
    enabled: bool = False
    target_band_hz: Tuple[float, float] = (6.0, 20.0)


@dataclass
class ProjectionConfig:
    delay_s: float = 0.020
    gain: float = 1.0
    delay_sd_s: float = 0.0


@dataclass
class SpinalConfig:
    cst_weight: float = 1.0
    rst_weight: float = 0.0
    normalize_weights: bool = False


@dataclass
class LegacyEMGConfig:
    enabled: bool = False
    adapter_name: str = "published_v3_adapter"


@dataclass
class AnalysisConfig:
    psd_band_hz: Tuple[float, float] = (1.0, 100.0)
    m1_beta_band_hz: Tuple[float, float] = (15.0, 30.0)
    reticular_band_hz: Tuple[float, float] = (6.0, 20.0)


@dataclass
class V4Config:
    simulation: SimulationConfig = field(default_factory=SimulationConfig)
    m1: M1Config = field(default_factory=M1Config)
    reticular: ReticularConfig = field(default_factory=ReticularConfig)
    # CST defaults now use the evidence-informed engineering prior established
    # in V4-CST v2: 6 ms mean delay with 1.5 ms delay dispersion. These remain
    # engineering priors rather than a claim of a unique physiological value.
    cst: ProjectionConfig = field(default_factory=lambda: ProjectionConfig(delay_s=0.006, gain=1.0, delay_sd_s=0.0015))
    rst: ProjectionConfig = field(default_factory=lambda: ProjectionConfig(delay_s=0.025, gain=1.0, delay_sd_s=0.0))
    spinal: SpinalConfig = field(default_factory=SpinalConfig)
    legacy_emg: LegacyEMGConfig = field(default_factory=LegacyEMGConfig)
    analysis: AnalysisConfig = field(default_factory=AnalysisConfig)


def make_default_config() -> V4Config:
    """Create and validate the canonical baseline V4 configuration."""
    cfg = V4Config()
    validate_config(cfg)
    return cfg


def _validate_band(name: str, band: Tuple[float, float], nyquist_hz: float) -> None:
    if len(band) != 2:
        raise ValueError(f"{name} must contain exactly two values: (low, high).")
    low, high = band
    if not (math.isfinite(low) and math.isfinite(high)):
        raise ValueError(f"{name} values must be finite.")
    if low < 0 or high <= low:
        raise ValueError(f"{name} must satisfy 0 <= low < high.")
    if high >= nyquist_hz:
        raise ValueError(f"{name} high edge ({high} Hz) must be below Nyquist ({nyquist_hz} Hz).")


def validate_config(config: V4Config) -> V4Config:
    """Validate physical, numerical, and reproducibility constraints.

    Returns the same object to allow ``cfg = validate_config(cfg)`` while
    raising ``ValueError`` for invalid configurations.
    """
    sim = config.simulation
    if not math.isfinite(sim.duration_s) or sim.duration_s <= 0:
        raise ValueError("simulation.duration_s must be finite and > 0.")
    if not math.isfinite(sim.warmup_s) or sim.warmup_s < 0:
        raise ValueError("simulation.warmup_s must be finite and >= 0.")
    if not math.isfinite(sim.fs_hz) or sim.fs_hz <= 0:
        raise ValueError("simulation.fs_hz must be finite and > 0.")
    if isinstance(sim.seed, bool) or not isinstance(sim.seed, (int, np.integer)) or sim.seed < 0:
        raise ValueError("simulation.seed must be a non-negative integer.")

    nyquist = sim.fs_hz / 2.0
    _validate_band("analysis.psd_band_hz", config.analysis.psd_band_hz, nyquist)
    _validate_band("analysis.m1_beta_band_hz", config.analysis.m1_beta_band_hz, nyquist)
    _validate_band("analysis.reticular_band_hz", config.analysis.reticular_band_hz, nyquist)
    _validate_band("reticular.target_band_hz", config.reticular.target_band_hz, nyquist)

    for name, tau in {
        "m1.tau_e_s": config.m1.tau_e_s,
        "m1.tau_i_s": config.m1.tau_i_s,
        "m1.background_tau_s": config.m1.background_tau_s,
    }.items():
        if not math.isfinite(tau) or tau <= 0:
            raise ValueError(f"{name} must be finite and > 0.")

    for name, value in {
        "m1.w_ee": config.m1.w_ee,
        "m1.w_ei": config.m1.w_ei,
        "m1.w_ie": config.m1.w_ie,
        "m1.w_ii": config.m1.w_ii,
        "m1.sigmoid_gain_e": config.m1.sigmoid_gain_e,
        "m1.sigmoid_gain_i": config.m1.sigmoid_gain_i,
        "m1.sigmoid_threshold_e": config.m1.sigmoid_threshold_e,
        "m1.sigmoid_threshold_i": config.m1.sigmoid_threshold_i,
        "m1.max_activity_e": config.m1.max_activity_e,
        "m1.max_activity_i": config.m1.max_activity_i,
        "m1.initial_e": config.m1.initial_e,
        "m1.initial_i": config.m1.initial_i,
        "m1.external_gain_e": config.m1.external_gain_e,
        "m1.external_gain_i": config.m1.external_gain_i,
        "m1.background_mean": config.m1.background_mean,
        "m1.background_sigma": config.m1.background_sigma,
        "cst.gain": config.cst.gain,
        "cst.delay_sd_s": config.cst.delay_sd_s,
        "rst.gain": config.rst.gain,
        "rst.delay_sd_s": config.rst.delay_sd_s,
        "spinal.cst_weight": config.spinal.cst_weight,
        "spinal.rst_weight": config.spinal.rst_weight,
    }.items():
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite.")

    if config.m1.sigmoid_gain_e <= 0 or config.m1.sigmoid_gain_i <= 0:
        raise ValueError("M1 sigmoid gains must be > 0.")
    if config.m1.max_activity_e <= 0 or config.m1.max_activity_i <= 0:
        raise ValueError("M1 maximum activities must be > 0.")
    if not (0.0 <= config.m1.initial_e <= config.m1.max_activity_e):
        raise ValueError("m1.initial_e must be within [0, max_activity_e].")
    if not (0.0 <= config.m1.initial_i <= config.m1.max_activity_i):
        raise ValueError("m1.initial_i must be within [0, max_activity_i].")
    if config.m1.external_gain_e < 0 or config.m1.external_gain_i < 0:
        raise ValueError("M1 external-drive gains must be >= 0.")
    if config.m1.background_sigma < 0:
        raise ValueError("m1.background_sigma must be >= 0.")
    if config.cst.gain < 0 or config.rst.gain < 0:
        raise ValueError("projection gains must be >= 0.")
    if config.cst.delay_sd_s < 0 or config.rst.delay_sd_s < 0:
        raise ValueError("projection delay dispersions must be >= 0.")
    if config.spinal.cst_weight < 0 or config.spinal.rst_weight < 0:
        raise ValueError("spinal source weights must be >= 0.")

    for name, delay in {"cst.delay_s": config.cst.delay_s, "rst.delay_s": config.rst.delay_s}.items():
        if not math.isfinite(delay) or delay < 0:
            raise ValueError(f"{name} must be finite and >= 0.")
        if delay >= sim.duration_s:
            raise ValueError(f"{name} must be shorter than the simulated duration.")

    for name, delay_sd in {"cst.delay_sd_s": config.cst.delay_sd_s, "rst.delay_sd_s": config.rst.delay_sd_s}.items():
        if delay_sd >= sim.duration_s:
            raise ValueError(f"{name} must be shorter than the simulated duration.")

    if config.spinal.normalize_weights:
        total = config.spinal.cst_weight + config.spinal.rst_weight
        if total <= 0:
            raise ValueError("When normalize_weights=True, CST + RST weight must be > 0.")

    return config


def make_rng(seed: int) -> np.random.Generator:
    """Return the canonical NumPy random generator for all stochastic modules."""
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("seed must be a non-negative integer.")
    return np.random.default_rng(int(seed))


def sigmoid_rate(x, gain: float, threshold: float, max_rate: float):
    """Stable logistic population transfer function.

    Parameters may be scalars; ``x`` may be a scalar or NumPy array. Output is
    constrained to [0, max_rate]. No target oscillation is injected here.
    """
    if not all(math.isfinite(v) for v in (gain, threshold, max_rate)):
        raise ValueError("gain, threshold, and max_rate must be finite.")
    if gain <= 0:
        raise ValueError("gain must be > 0.")
    if max_rate <= 0:
        raise ValueError("max_rate must be > 0.")

    x_arr = np.asarray(x, dtype=float)
    z = gain * (x_arr - threshold)
    # Stable logistic implementation avoiding overflow for large |z|.
    out = np.empty_like(z, dtype=float)
    pos = z >= 0
    out[pos] = max_rate / (1.0 + np.exp(-z[pos]))
    ez = np.exp(z[~pos])
    out[~pos] = max_rate * ez / (1.0 + ez)
    return float(out) if out.ndim == 0 else out


def generate_background_drive(time, mean: float, sigma: float, tau: float, rng: np.random.Generator):
    """Generate stationary Ornstein-Uhlenbeck colored background drive.

    The process is parameterized so that, at stationarity, ``mean`` is the
    expected value, ``sigma`` is the standard deviation, and ``tau`` is the
    exponential correlation time constant. The exact discrete-time OU
    transition is used for each interval in ``time`` rather than an Euler
    approximation, so the intended stationary variance is preserved even when
    the sampling interval changes.

    Parameters
    ----------
    time : array-like
        One-dimensional finite time vector in seconds. Values must be strictly
        increasing when more than one sample is supplied.
    mean : float
        Stationary process mean.
    sigma : float
        Stationary process standard deviation. Must be >= 0.
    tau : float
        Correlation time constant in seconds. Must be > 0.
    rng : numpy.random.Generator
        Explicit random-number generator. No hidden RNG is created.

    Returns
    -------
    numpy.ndarray
        Background-drive samples with the same length as ``time``. The first
        sample is drawn from the stationary distribution, avoiding an
        artificial startup transient.
    """
    t = np.asarray(time, dtype=float)
    if t.ndim != 1:
        raise ValueError("time must be a one-dimensional array.")
    if t.size < 1:
        raise ValueError("time must contain at least one sample.")
    if not np.all(np.isfinite(t)):
        raise ValueError("time values must be finite.")
    if t.size > 1 and np.any(np.diff(t) <= 0):
        raise ValueError("time values must be strictly increasing.")
    if not math.isfinite(mean):
        raise ValueError("mean must be finite.")
    if not math.isfinite(sigma) or sigma < 0:
        raise ValueError("sigma must be finite and >= 0.")
    if not math.isfinite(tau) or tau <= 0:
        raise ValueError("tau must be finite and > 0.")
    if not isinstance(rng, np.random.Generator):
        raise TypeError("rng must be a numpy.random.Generator, e.g. make_rng(seed).")

    # Draw exactly one standard-normal deviate per output sample. This keeps RNG
    # advancement independent of sigma and supports matched-noise comparisons.
    z = rng.normal(size=t.size)
    x = np.empty(t.size, dtype=float)
    x[0] = mean + sigma * z[0]

    for i, dt in enumerate(np.diff(t), start=1):
        alpha = math.exp(-dt / tau)
        # sqrt(1 - exp(-2*dt/tau)), evaluated stably for very small dt/tau.
        innovation_fraction = math.sqrt(-math.expm1(-2.0 * dt / tau))
        x[i] = mean + alpha * (x[i - 1] - mean) + sigma * innovation_fraction * z[i]

    return x


def config_to_dict(config: V4Config) -> dict:
    """Serialize configuration to a plain nested dictionary for logs/JSON."""
    validate_config(config)
    return asdict(config)
