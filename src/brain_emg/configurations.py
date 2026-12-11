"""Explicit operating points. They select frozen inputs, without fitting."""
from copy import deepcopy
from importlib.resources import files
import json


def list_configurations():
    return tuple(_registry()['configurations'])


def _registry():
    return json.loads(files('brain_emg').joinpath('data/configurations.json').read_text(encoding='utf-8'))


def configuration(name):
    """Return a fresh mapping; tonic drive is not a human MVC percentage."""
    try:
        result = deepcopy(_registry()['configurations'][name])
    except KeyError as exc:
        raise ValueError('Choose explicitly from: ' + ', '.join(list_configurations())) from exc
    result['name'] = name
    result['force_MVC'] = 'experimental; not calibrated'
    return result


def simulate_configuration(name, *, seed=65, duration_s=30, condition='both'):
    """Explicit opt-in simulation using the unchanged native API and inputs."""
    from .simulation import simulate
    c = configuration(name)
    result = simulate(profile=c['profile'], seed=seed, duration_s=duration_s,
                      condition=condition, external_tonic=c['external_tonic'])
    result['configuration'] = c
    return result
