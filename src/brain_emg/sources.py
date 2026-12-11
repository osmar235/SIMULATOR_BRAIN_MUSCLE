"""Same source updates and delay laws, generalized only in duration."""
import numpy as np
from scipy import signal
from ._frozen.v4_core import make_default_config, make_rng
from ._frozen.v4_m1 import apply_m1_engineering_baseline_v1, simulate_m1_source
from ._frozen.v4_cst import apply_cst_engineering_baseline_v2, project_cst_dispersion
from ._frozen.v4_c6_2_pmrf_neural_mass import PMRFConfig, logistic

def generate_sources(seed=65, duration_s=30):
    """Return projected commands with one second of motor prehistory.

    M1 is centered and standardized over the analyzed portion. PMRF is
    centered, divided by the same M1 SD and weighted by 0.5. This does not
    equalize source power. Source references are not scalp EEG.
    """
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError('seed must be a nonnegative integer')
    if not np.isfinite(duration_s) or duration_s < 2 or int(duration_s) != duration_s:
        raise ValueError('duration_s must be an integer of at least 2 seconds')
    duration_s = int(duration_s)
    cfg = apply_cst_engineering_baseline_v2(apply_m1_engineering_baseline_v1(make_default_config()))
    cfg.simulation.duration_s = float(duration_s)
    cfg.simulation.seed = int(seed)
    m1 = simulate_m1_source(cfg, make_rng(int(seed)))
    def project(x, history):
        return project_cst_dispersion(x, 1000., mean_delay_s=cfg.cst.delay_s,
            sd_delay_s=cfg.cst.delay_sd_s, gain=cfg.cst.gain,
            prehistory_drive=history).projected_drive
    cst = project(m1.source_output, m1.warmup_e)
    pre = project(m1.warmup_e[-1000:], m1.warmup_e[:-1000])
    p = PMRFConfig()
    n = (duration_s + 5) * 1000
    e = np.empty(n); i = np.empty(n); e[0] = .18; i[0] = .23
    ne = 0.; ni = 0.
    rng = np.random.default_rng(np.random.SeedSequence([int(seed)+100, 6202, 1]))
    dt = .001; rho = np.exp(-dt/p.tau_noise_s); beta = np.sqrt(1-rho*rho)
    for k in range(1, n):
        ne = rho*ne + beta*rng.normal()*p.noise_std_e
        ni = rho*ni + beta*rng.normal()*p.noise_std_i
        ae = logistic(p.w_ee*e[k-1]-p.w_ei*i[k-1]+p.b_e+ne)
        ai = logistic(p.w_ie*e[k-1]-p.w_ii*i[k-1]+p.b_i+ni)
        e[k] = e[k-1]+dt/p.tau_e_s*(-e[k-1]+ae)
        i[k] = i[k-1]+dt/p.tau_i_s*(-i[k-1]+ai)
    rr = np.zeros((duration_s+1)*1000)
    level = float(e[4000:5000].mean())
    for delay, weight in [(7,.25), (10,.5), (13,.25)]:
        rr += weight*(e[4000-delay:4000+len(rr)-delay]-level)
    c = signal.resample_poly(np.r_[pre, cst], 5, 1)
    r = signal.resample_poly(rr, 5, 1)
    sd = float(c[5000:].std())
    u = (c-float(c[5000:].mean()))/sd
    v = (r-float(r[5000:].mean()))/sd
    return {'m1_5k': u, 'pmrf_5k': .5*v, 'both_5k': u+.5*v,
            'off_5k': np.zeros_like(u), 'm1_ref': u[5000::5],
            'pmrf_ref': v[5000::5], 'm1_e': m1.e, 'm1_i': m1.i,
            'pmrf_e': e[5000:], 'pmrf_i': i[5000:]}
