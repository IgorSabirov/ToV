"""Forecaster sees boundary energies, the external geometry scale and one large-hole interval."""
from math import ceil, fsum, sqrt


def shell_time(energy_excess, probe_energy, coupling, outer, panels=1024):
    mu = 4*energy_excess/3
    def rate(r):
        f = 1+r*r-mu/r**2
        b = 1+coupling*(40+72*mu**2/r**8)
        return b/sqrt(probe_energy**2-b*f)
    lo = outer/2
    h = lo/panels
    odd = fsum(rate(lo+i*h) for i in range(1,panels,2))
    even = fsum(rate(lo+i*h) for i in range(2,panels,2))
    return h*(rate(lo)+rate(outer)+4*odd+2*even)/3


def cases(cfg):
    rows = []
    for r in cfg['common_outer']:
        for branch in ('large','small'):
            rows.append(('common',branch,r,cfg['coupling']))
    # These tests keep the same electronic calibration.
    rows.append(('by_horizon','small',cfg['primary_outer']/2,cfg['coupling']))
    for branch in ('large','small'):
        rows.append(('coupling_off',branch,cfg['primary_outer'],0.))
    return rows


def forecast(cfg, calibration_stamps):
    e = cfg['probe_energy']
    r0 = cfg['primary_outer']
    model_time = shell_time(cfg['energies']['large'],e,cfg['coupling'],r0)
    calibration = calibration_stamps[1]-calibration_stamps[0]
    gain = calibration/model_time
    rows = []
    for control,branch,r,coupling in cases(cfg):
        times = [shell_time(cfg['energies'][branch],e,coupling,r/k) for k in (1,2)]
        bands = []
        for t in times:
            expected = t*gain
            margin = ceil(2+2*abs(t/model_time)+3e-8*expected)
            bands.append([round(expected)-margin,round(expected)+margin])
        rows.append(dict(control=control,branch=branch,outer=r,coupling=coupling,
                         forecast_ticks=[round(t*gain) for t in times],interval_bands=bands,
                         ratio=times[1]/times[0]))
    return dict(calibration_branch='large',calibration_outer=r0,calibration_stamps=calibration_stamps,
                calibration_large_first_ticks=calibration,rows=rows)
