import numpy as np
import pytest
from obspy import Stream, Trace

from seispy.geo import cosd, sind
from seispy.rfcorrect import RFStation


def make_station(bazi, coef):
    """Synthetic RFs with one Ps pulse of known harmonic coefficients at 4 s"""
    const, cos1, sin1, cos2, sin2 = coef
    amp_r = const + cos1*cosd(bazi) + sin1*sind(bazi) + cos2*cosd(2*bazi) + sin2*sind(2*bazi)
    amp_t = -cos1*sind(bazi) + sin1*cosd(bazi) - cos2*sind(2*bazi) + sin2*cosd(2*bazi)
    time = np.arange(201)*0.1 - 5
    pulse = np.exp(-((time-4)/0.3)**2)
    header = {'delta': 0.1, 'tshift': 5., 'f0': 2.}
    stream_r, stream_t = [
        Stream([Trace((a*pulse).astype('float32'), header=header) for a in amp])
        for amp in (amp_r, amp_t)
    ]
    return RFStation.read_stream(stream_r, 0.06, bazi, stream_t=stream_t)


@pytest.mark.parametrize('bazi', [
    np.arange(5., 360., 10.),
    np.delete(np.arange(5., 360., 10.), [1, 23, 32, 35]),
    np.arange(5., 95., 10.),
], ids=['all bins', 'four empty bins', 'one quadrant'])
@pytest.mark.parametrize('coef', [
    [1., 0., 0., 0., 0.],
    [1., 0.1, -0.2, 0.3, 0.15],
], ids=['isotropic', 'anisotropic'])
def test_harmonic_with_empty_bins(bazi, coef):
    harmonic, _ = make_station(bazi, coef).harmonic(-2, 10)
    # 4 s after P is sample 60 of a window starting at -2 s
    np.testing.assert_allclose(harmonic[:, 60], coef, atol=1e-3)
