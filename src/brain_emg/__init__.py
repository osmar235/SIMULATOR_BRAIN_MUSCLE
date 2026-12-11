"""Explicit research presets; no human data or automatic physiological fitting."""
from .simulation import simulate, simulate_motor_units, synthesize_emg, preset
from .sources import generate_sources
from .analysis import partial_band_coherence

__version__ = '0.4.0rc2'
__all__ = ['simulate', 'simulate_motor_units', 'synthesize_emg', 'preset',
           'generate_sources', 'partial_band_coherence']

# PyCWT is imported lazily; the original simulator remains usable without it.
from .wavelet import wavelet_coherence, partial_wavelet_coherence
__all__ += ['wavelet_coherence', 'partial_wavelet_coherence']

from .configurations import configuration, list_configurations, simulate_configuration
__all__ += ['configuration', 'list_configurations', 'simulate_configuration']
