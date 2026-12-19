"""Explicit research presets; no human data or automatic physiological fitting."""
from .simulation import simulate, simulate_motor_units, synthesize_emg, preset
from .sources import generate_sources
from .analysis import partial_band_coherence

__version__ = '1.0.0'
__all__ = ['simulate', 'simulate_motor_units', 'synthesize_emg', 'preset',
           'generate_sources', 'partial_band_coherence']

# PyCWT is imported lazily; the original simulator remains usable without it.
from .wavelet import wavelet_coherence, partial_wavelet_coherence
__all__ += ['wavelet_coherence', 'partial_wavelet_coherence']

from .configurations import configuration, list_configurations, simulate_configuration
__all__ += ['configuration', 'list_configurations', 'simulate_configuration']

from .recording import record, trial, pair, raster, change_band
from .measures import fourier, compare, processing, envelope, task_scores
from .protocols import (ROOTS, article_rows, save_recording, load_recording,
                        four_pairs, attenuation, noise_grid, task_series)
from .surface import (contributions, unit_statistics, spatial_pool, electrode_bank,
                      anatomy, surface, spatial_scores)
from .tones import tone_pair, tone_scores

__all__ += ['record','trial','pair','raster','change_band','fourier','compare',
            'processing','envelope','task_scores','ROOTS','article_rows',
            'save_recording','load_recording','four_pairs','attenuation',
            'noise_grid','task_series','contributions','unit_statistics',
            'spatial_pool','electrode_bank','anatomy','surface','spatial_scores',
            'tone_pair','tone_scores']
