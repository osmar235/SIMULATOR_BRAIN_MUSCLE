"""Extracted hypothetical observer; unchanged function and parameter literals."""
import numpy as np

FS=1000.0

PARAMS={
    'C_s_F':200e-12, 'C_d_F':250e-12,
    'g_Ls_S':10e-9, 'g_Ld_S':10e-9, 'g_c_S':15e-9,
    'g_E_base_S':1e-9, 'g_I_base_S':1e-9,
    'E_L_V':-0.070, 'E_exc_V':0.000, 'E_inh_V':-0.080,
    'separation_m':300e-6,
}

SCENARIOS={
    'balanced':(20e-9,20e-9),
    'weaker_inhibition':(20e-9,5e-9),
    'stronger_inhibition':(20e-9,40e-9),
}

def two_compartment(E,I,gE_gain_S,gI_gain_S, params=None,fs=FS):
    """Passive soma/dendrite model; implicit Euler ensures numerical stability.

    C_s dVs/dt = gLs(EL-Vs) + gc(Vd-Vs) + gI(Einh-Vs)
    C_d dVd/dt = gLd(EL-Vd) + gc(Vs-Vd) + gE(Eexc-Vd)
    I_ax = gc * (Vd-Vs) [A]; q_ax = I_ax * distance [A m].

    Unknown E/I firing-rate -> conductance mapping is EXPLICITLY hypothetical.
    """
    p=PARAMS if params is None else params
    E=np.asarray(E,float);I=np.asarray(I,float)
    if E.ndim!=1 or E.shape!=I.shape or E.size<2 or not np.all(np.isfinite(E)) or not np.all(np.isfinite(I)):
        raise ValueError('Invalid E/I time series')
    if np.min(E)<0 or np.min(I)<0 or gE_gain_S<0 or gI_gain_S<0 or fs<=0:
        raise ValueError('Nonnegative population activities/conductance gains required')
    for key in ('C_s_F','C_d_F','g_Ls_S','g_Ld_S','g_c_S','separation_m'):
        if p[key]<=0 or not np.isfinite(p[key]):raise ValueError('Invalid positive SI parameter '+key)
    gE=p['g_E_base_S']+float(gE_gain_S)*E
    gI=p['g_I_base_S']+float(gI_gain_S)*I
    if np.min(gE)<0 or np.min(gI)<0:raise ValueError('Negative conductance')
    gs=p['g_Ls_S'];gd=p['g_Ld_S'];gc=p['g_c_S'];cs=p['C_s_F'];cd=p['C_d_F']
    el=p['E_L_V'];ee=p['E_exc_V'];ei=p['E_inh_V'];d=p['separation_m'];dt=1/fs
    # Exact steady-state voltages for constant initial conductances to avoid start transient.
    as0=gs+gc+gI[0];ad0=gd+gc+gE[0]
    bs0=gs*el+gI[0]*ei;bd0=gd*el+gE[0]*ee
    den=as0*ad0-gc*gc
    Vs=(bs0*ad0+gc*bd0)/den;Vd=(bd0*as0+gc*bs0)/den
    q=np.empty(E.size,float);vs=np.empty(E.size,float);vd=np.empty(E.size,float)
    for k in range(E.size):
        as_ = cs/dt+gs+gc+gI[k];ad_=cd/dt+gd+gc+gE[k]
        bs=cs/dt*Vs+gs*el+gI[k]*ei
        bd=cd/dt*Vd+gd*el+gE[k]*ee
        det=as_*ad_-gc*gc
        Vs_new=(bs*ad_+gc*bd)/det
        Vd_new=(bd*as_+gc*bs)/det
        Vs,Vd=Vs_new,Vd_new
        vs[k]=Vs;vd[k]=Vd;q[k]=gc*(Vd-Vs)*d
    return {'q_A_m_per_effective_cell':q,'V_s_V':vs,'V_d_V':vd,'gE_S':gE,'gI_S':gI}
