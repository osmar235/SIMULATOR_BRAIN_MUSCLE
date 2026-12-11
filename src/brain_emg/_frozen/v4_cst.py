"""Controlled corticospinal-tract (CST) projection for V4.

CST projection v1 intentionally contains only two transformations:

1. a non-negative scalar gain;
2. a deterministic causal transmission delay.

No filtering, dispersion, extra noise, nonlinear transformation, or pathway
mixing is included. This makes the first CST layer analytically transparent and
lets us verify that delay changes timing/phase without altering spectral
magnitude, while gain scales power by gain**2 without moving spectral peaks.

A delayed signal needs source history from before the analyzed recording. When
``prehistory_drive`` is supplied, the initial delayed CST samples are populated
from that real pre-analysis history rather than from an artificial fill value.
This is the preferred path for M1 -> CST projection because the M1 simulator
already retains its warm-up trajectory.

Fractional-sample delays are intentionally rejected in v1. They require an
interpolation/filtering choice, which would itself alter frequency content and
belongs to a later CST version.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np


@dataclass(frozen=True)
class CSTProjectionResult:
    """Result of one deterministic CST gain+delay projection.

    ``projected_drive`` has the same length and sampling grid as ``source_drive``.

    If prehistory is available, every projected sample corresponds to a real
    delayed source sample and ``valid_start_index == 0``. Without prehistory,
    the first ``delay_samples`` values are filled with ``fill_value`` and must
    be excluded from analyses; ``valid_start_index`` marks the first valid
    projected sample.
    """

    source_drive: np.ndarray
    projected_drive: np.ndarray
    prehistory_drive: np.ndarray
    fs_hz: float
    gain: float
    requested_delay_s: float
    realized_delay_s: float
    delay_samples: int
    valid_start_index: int
    fill_value: float
    used_prehistory: bool
    method: str


def _validate_1d_signal(source_drive, name: str = "source_drive", min_size: int = 2) -> np.ndarray:
    x = np.asarray(source_drive, dtype=float)
    if x.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional.")
    if x.size < min_size:
        raise ValueError(f"{name} must contain at least {min_size} samples.")
    if not np.all(np.isfinite(x)):
        raise ValueError(f"{name} values must be finite.")
    return x


def project_cst(
    source_drive,
    fs_hz: float,
    delay_s: float,
    gain: float = 1.0,
    fill_value: float = 0.0,
    prehistory_drive=None,
) -> CSTProjectionResult:
    """Apply deterministic gain and an exact integer-sample causal delay.

    For delay ``d`` samples and analyzed source ``x``:

    Without prehistory::

        y[:d] = fill_value
        y[d:] = gain * x[:-d]

    With prehistory ``h`` containing at least ``d`` samples::

        y[:d] = gain * h[-d:]
        y[d:] = gain * x[:-d]

    Thus the prehistory-aware result is already in steady chronological
    continuity at analyzed time zero; no artificial step is introduced by the
    projection layer.

    ``delay_s * fs_hz`` must be an integer within numerical tolerance. This is a
    deliberate v1 restriction so a delay cannot silently introduce interpolation
    or filtering. Later CST versions may add fractional delay/dispersion as an
    explicit, separately validated operation.
    """
    x = _validate_1d_signal(source_drive)
    if not math.isfinite(fs_hz) or fs_hz <= 0:
        raise ValueError("fs_hz must be finite and > 0.")
    if not math.isfinite(delay_s) or delay_s < 0:
        raise ValueError("delay_s must be finite and >= 0.")
    if not math.isfinite(gain) or gain < 0:
        raise ValueError("gain must be finite and >= 0.")
    if not math.isfinite(fill_value):
        raise ValueError("fill_value must be finite.")

    delay_float = delay_s * fs_hz
    delay_samples = int(round(delay_float))
    if not math.isclose(delay_float, delay_samples, rel_tol=0.0, abs_tol=1e-9):
        raise ValueError(
            "CST v1 requires delay_s * fs_hz to be an integer number of samples; "
            "fractional-sample delay belongs to a later explicitly filtered model."
        )
    if delay_samples >= x.size:
        raise ValueError("CST delay must leave at least one source sample in the analyzed record.")

    if prehistory_drive is None:
        h = np.empty(0, dtype=float)
        used_prehistory = False
    else:
        # Empty prehistory is not useful and usually signals a wiring error.
        h = _validate_1d_signal(prehistory_drive, name="prehistory_drive", min_size=1)
        if delay_samples > 0 and h.size < delay_samples:
            raise ValueError(
                "prehistory_drive must contain at least delay_samples samples "
                "to populate the beginning of the analyzed CST record."
            )
        used_prehistory = delay_samples > 0

    y = np.full(x.shape, float(fill_value), dtype=float)
    if delay_samples == 0:
        y[:] = float(gain) * x
        valid_start_index = 0
        method = "integer_sample_causal_shift_zero_delay"
    elif used_prehistory:
        y[:delay_samples] = float(gain) * h[-delay_samples:]
        y[delay_samples:] = float(gain) * x[:-delay_samples]
        valid_start_index = 0
        method = "integer_sample_causal_shift_with_prehistory"
    else:
        y[delay_samples:] = float(gain) * x[:-delay_samples]
        valid_start_index = delay_samples
        method = "integer_sample_causal_shift_fill_initial"

    return CSTProjectionResult(
        source_drive=x.copy(),
        projected_drive=y,
        prehistory_drive=h.copy(),
        fs_hz=float(fs_hz),
        gain=float(gain),
        requested_delay_s=float(delay_s),
        realized_delay_s=float(delay_samples / fs_hz),
        delay_samples=delay_samples,
        valid_start_index=valid_start_index,
        fill_value=float(fill_value),
        used_prehistory=bool(used_prehistory),
        method=method,
    )


def aligned_cst_overlap(result: CSTProjectionResult) -> tuple[np.ndarray, np.ndarray]:
    """Return source/projected arrays aligned by biological content.

    The returned arrays satisfy ``projected == gain * source`` exactly (apart
    from floating-point multiplication) and are therefore the correct pair for
    verifying magnitude-spectrum and power-scaling invariants.

    With prehistory, the aligned source begins with the last ``d`` samples of
    prehistory because those are precisely the samples that generated the first
    ``d`` analyzed CST samples.
    """
    if not isinstance(result, CSTProjectionResult):
        raise TypeError("result must be a CSTProjectionResult.")
    d = result.delay_samples
    if d == 0:
        return result.source_drive.copy(), result.projected_drive.copy()
    if result.used_prehistory:
        source_content = np.concatenate(
            [result.prehistory_drive[-d:], result.source_drive[:-d]]
        )
        return source_content, result.projected_drive.copy()
    return result.source_drive[:-d].copy(), result.projected_drive[d:].copy()


def simultaneous_cst_overlap(result: CSTProjectionResult) -> tuple[np.ndarray, np.ndarray]:
    """Return same-clock source and CST arrays containing only valid CST data.

    These arrays retain the physiological delay and are appropriate for phase,
    cross-spectrum, and delay validation. If prehistory was supplied, the full
    analyzed record is valid from time zero. Otherwise the artificial fill
    interval is removed from both signals.
    """
    if not isinstance(result, CSTProjectionResult):
        raise TypeError("result must be a CSTProjectionResult.")
    start = result.valid_start_index
    return result.source_drive[start:].copy(), result.projected_drive[start:].copy()


def expected_delay_phase_rad(frequency_hz: float, delay_s: float) -> float:
    """Return wrapped phase of a pure delay, in radians, in [-pi, pi]."""
    if not math.isfinite(frequency_hz) or frequency_hz < 0:
        raise ValueError("frequency_hz must be finite and >= 0.")
    if not math.isfinite(delay_s) or delay_s < 0:
        raise ValueError("delay_s must be finite and >= 0.")
    phase = -2.0 * math.pi * frequency_hz * delay_s
    return float(math.atan2(math.sin(phase), math.cos(phase)))

# ---------------------------------------------------------------------------
# CST v2: distributed axonal delays / conduction dispersion
# ---------------------------------------------------------------------------

CST_ENGINEERING_BASELINE_V2_MEAN_DELAY_S = 0.006
CST_ENGINEERING_BASELINE_V2_DELAY_SD_S = 0.0015
CST_ENGINEERING_BASELINE_V2_SUPPORT_SD = 3.0


@dataclass(frozen=True)
class CSTDelayDistribution:
    """Discrete non-negative delay distribution used by CST v2.

    The distribution is represented on the simulator sampling grid. ``weights``
    sum to one, so the DC gain of the dispersion stage is exactly one before the
    explicit scalar pathway gain is applied.
    """

    delay_samples: np.ndarray
    delays_s: np.ndarray
    weights: np.ndarray
    fs_hz: float
    requested_mean_delay_s: float
    requested_sd_delay_s: float
    realized_mean_delay_s: float
    realized_sd_delay_s: float
    support_sd: float
    method: str = "truncated_discrete_gaussian_delay_distribution"


@dataclass(frozen=True)
class CSTDispersionResult:
    """Result of a CST v2 distributed-delay projection."""

    source_drive: np.ndarray
    projected_drive: np.ndarray
    prehistory_drive: np.ndarray
    distribution: CSTDelayDistribution
    gain: float
    valid_start_index: int
    fill_value: float
    used_prehistory: bool
    method: str = "weighted_integer_delay_bank"


def make_cst_delay_distribution(
    fs_hz: float,
    mean_delay_s: float,
    sd_delay_s: float,
    support_sd: float = CST_ENGINEERING_BASELINE_V2_SUPPORT_SD,
) -> CSTDelayDistribution:
    """Create a normalized discrete Gaussian-like CST delay distribution.

    ``sd_delay_s == 0`` produces a single exact integer-sample delay and is the
    limiting case that recovers CST v1. For nonzero dispersion, probability
    mass is sampled on non-negative integer delays within ``support_sd``
    standard deviations of the requested mean and renormalized after causal
    truncation at zero.
    """
    if not math.isfinite(fs_hz) or fs_hz <= 0:
        raise ValueError("fs_hz must be finite and > 0.")
    if not math.isfinite(mean_delay_s) or mean_delay_s < 0:
        raise ValueError("mean_delay_s must be finite and >= 0.")
    if not math.isfinite(sd_delay_s) or sd_delay_s < 0:
        raise ValueError("sd_delay_s must be finite and >= 0.")
    if not math.isfinite(support_sd) or support_sd <= 0:
        raise ValueError("support_sd must be finite and > 0.")

    mean_samples = mean_delay_s * fs_hz
    if sd_delay_s == 0.0:
        d = int(round(mean_samples))
        if not math.isclose(mean_samples, d, rel_tol=0.0, abs_tol=1e-9):
            raise ValueError(
                "Zero-dispersion CST v2 requires mean_delay_s * fs_hz to be an integer."
            )
        delay_samples = np.array([d], dtype=int)
        weights = np.array([1.0], dtype=float)
    else:
        sd_samples = sd_delay_s * fs_hz
        low = max(0, int(math.floor(mean_samples - support_sd * sd_samples)))
        high = max(low, int(math.ceil(mean_samples + support_sd * sd_samples)))
        delay_samples = np.arange(low, high + 1, dtype=int)
        z = (delay_samples.astype(float) - mean_samples) / sd_samples
        weights = np.exp(-0.5 * z * z)
        total = float(np.sum(weights))
        if not math.isfinite(total) or total <= 0:
            raise FloatingPointError("Failed to construct a finite CST delay distribution.")
        weights = weights / total

    delays_s = delay_samples.astype(float) / float(fs_hz)
    realized_mean = float(np.sum(weights * delays_s))
    realized_var = float(np.sum(weights * (delays_s - realized_mean) ** 2))
    realized_sd = math.sqrt(max(0.0, realized_var))

    return CSTDelayDistribution(
        delay_samples=delay_samples,
        delays_s=delays_s,
        weights=np.asarray(weights, dtype=float),
        fs_hz=float(fs_hz),
        requested_mean_delay_s=float(mean_delay_s),
        requested_sd_delay_s=float(sd_delay_s),
        realized_mean_delay_s=realized_mean,
        realized_sd_delay_s=realized_sd,
        support_sd=float(support_sd),
    )


def project_cst_dispersion(
    source_drive,
    fs_hz: float,
    mean_delay_s: float,
    sd_delay_s: float,
    gain: float = 1.0,
    support_sd: float = CST_ENGINEERING_BASELINE_V2_SUPPORT_SD,
    fill_value: float = 0.0,
    prehistory_drive=None,
) -> CSTDispersionResult:
    """Project M1 drive through a bank of parallel CST transmission delays.

    The output is

        y[t] = gain * sum_k w_k x[t - d_k]

    where non-negative ``w_k`` sum to one. This makes conduction-time
    dispersion an explicit causal FIR transformation. With adequate prehistory,
    all analyzed output samples are valid from t=0 and no artificial onset step
    is introduced.
    """
    x = _validate_1d_signal(source_drive)
    if not math.isfinite(gain) or gain < 0:
        raise ValueError("gain must be finite and >= 0.")
    if not math.isfinite(fill_value):
        raise ValueError("fill_value must be finite.")

    dist = make_cst_delay_distribution(
        fs_hz=fs_hz,
        mean_delay_s=mean_delay_s,
        sd_delay_s=sd_delay_s,
        support_sd=support_sd,
    )
    max_delay = int(np.max(dist.delay_samples))
    if max_delay >= x.size:
        raise ValueError("Maximum CST delay must be shorter than the analyzed source record.")

    if prehistory_drive is None:
        h = np.empty(0, dtype=float)
        used_prehistory = False
    else:
        h = _validate_1d_signal(prehistory_drive, name="prehistory_drive", min_size=1)
        if max_delay > 0 and h.size < max_delay:
            raise ValueError(
                "prehistory_drive must contain at least the maximum distributed-delay samples."
            )
        used_prehistory = max_delay > 0

    y = np.full(x.shape, float(fill_value), dtype=float)
    if max_delay == 0:
        y[:] = float(gain) * x
        valid_start = 0
    elif used_prehistory:
        history = np.concatenate([h[-max_delay:], x])
        base = max_delay
        y.fill(0.0)
        for d, w in zip(dist.delay_samples, dist.weights):
            start = base - int(d)
            y += float(gain) * float(w) * history[start:start + x.size]
        valid_start = 0
    else:
        # Only samples after the largest delay can be formed entirely from real
        # analyzed source history. The earlier interval is intentionally fill.
        y.fill(float(fill_value))
        if max_delay < x.size:
            valid_len = x.size - max_delay
            acc = np.zeros(valid_len, dtype=float)
            t_idx = np.arange(max_delay, x.size, dtype=int)
            for d, w in zip(dist.delay_samples, dist.weights):
                acc += float(w) * x[t_idx - int(d)]
            y[max_delay:] = float(gain) * acc
        valid_start = max_delay

    return CSTDispersionResult(
        source_drive=x.copy(),
        projected_drive=y,
        prehistory_drive=h.copy(),
        distribution=dist,
        gain=float(gain),
        valid_start_index=int(valid_start),
        fill_value=float(fill_value),
        used_prehistory=bool(used_prehistory),
    )


def cst_dispersion_frequency_response(
    distribution: CSTDelayDistribution,
    frequencies_hz,
    gain: float = 1.0,
) -> np.ndarray:
    """Return the exact complex frequency response of a CST delay distribution."""
    if not isinstance(distribution, CSTDelayDistribution):
        raise TypeError("distribution must be a CSTDelayDistribution.")
    f = np.asarray(frequencies_hz, dtype=float)
    if f.ndim != 1:
        raise ValueError("frequencies_hz must be one-dimensional.")
    if not np.all(np.isfinite(f)) or np.any(f < 0):
        raise ValueError("frequencies_hz must contain finite non-negative values.")
    if not math.isfinite(gain) or gain < 0:
        raise ValueError("gain must be finite and >= 0.")
    phase = np.exp(-1j * 2.0 * math.pi * f[:, None] * distribution.delays_s[None, :])
    return float(gain) * (phase @ distribution.weights)


def apply_cst_engineering_baseline_v2(config):
    """Return a copy of V4 config carrying the provisional CST-v2 priors.

    The current engineering prior is 6 ms mean transmission delay and 1.5 ms
    delay dispersion. It is evidence-informed but not asserted to be a unique
    physiological human CST distribution.
    """
    from dataclasses import replace
    from .v4_core import V4Config

    if not isinstance(config, V4Config):
        raise TypeError("config must be a V4Config instance.")
    return replace(
        config,
        cst=replace(
            config.cst,
            delay_s=CST_ENGINEERING_BASELINE_V2_MEAN_DELAY_S,
            delay_sd_s=CST_ENGINEERING_BASELINE_V2_DELAY_SD_S,
        ),
    )
