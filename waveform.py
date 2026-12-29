"""The test pulse, kept apart from the rest of the study.

A negative trough with different widths before and after it, then a smaller positive lobe. The formula
is that of transfer/settings.json, completed here after the freeze.
"""
import numpy as np


def shape(t_ms, p):
    """Pulse at times t_ms (milliseconds), largest absolute sample one, sign included.

    The times must be all the samples of the support, because the scale is their largest absolute value.
    """
    t = np.asarray(t_ms, float)
    width = np.where(t < 0, p['sigma_lead_ms'], p['sigma_trail_ms'])
    g = -np.exp(-.5*(t/width)**2) + p['after_amp']*np.exp(-.5*((t-p['after_delay_ms'])/p['after_sigma_ms'])**2)
    return g/np.max(np.abs(g))
