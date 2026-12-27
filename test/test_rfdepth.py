import numpy as np
import pytest
from obspy.io.sac import SACTrace

from seispy.ccp3d import CCP3D
from seispy.ccppara import CCPPara
from seispy.core.depmodel import DepModel
from seispy.geo import latlon_from, rad2deg
from seispy.rf2depth_makedata import RFDepth
from seispy.rfcorrect import RFStation


def station_files(root, station, phase, comp):
    path = root / station
    path.mkdir()
    event = '2020.001.00.00.00'
    (path / 'finallist.dat').write_text(
        f'{event} {phase} 0 0 10 110 90 0.06 6.5 1.0\n'
    )
    t = np.arange(501) * 0.05 - 5
    sac = SACTrace(knetwk='XX', kstnm=station, stla=30, stlo=100,
                   delta=0.05, b=-5, ka=phase, kcmpnm=comp,
                   data=np.exp(-((t - 4) / 0.5)**2).astype(np.float32))
    sac.write(str(path / f'{event}_{phase}_{comp}.sac'))
    return path


def parameters(root, stations):
    para = CCPPara()
    para.rfpath = str(root)
    para.stalist = str(root / 'stations.lst')
    para.depthdat = str(root / 'depth.npy')
    para.depth_axis = np.arange(51.)
    with open(para.stalist, 'w') as f:
        for station in stations:
            f.write(f'{station} 30 100 0\n')
    return para


@pytest.mark.parametrize('components, phase', [('LZ', 'SKS'), ('ZL', 'SKKS'), ('RQ', 'P')])
def test_component_is_selected_per_station(tmp_path, components, phase):
    for station, comp in zip('AB', components):
        station_files(tmp_path, station, phase, comp)
    para = parameters(tmp_path, 'AB')
    depth = RFDepth(para)
    depth.makedata()
    assert [d['station'] for d in depth.rfdepth] == ['XX.A', 'XX.B']
    np.testing.assert_allclose(depth.rfdepth[0]['moveout_correct'],
                               depth.rfdepth[1]['moveout_correct'])


def test_ignore_unlisted_sac_files(tmp_path):
    path = station_files(tmp_path, 'A', 'S', 'L')
    (path / 'unrelated_P_R.sac').touch()
    depth = RFDepth(parameters(tmp_path, 'A'))
    depth.makedata()
    assert len(depth.rfdepth) == 1
    with pytest.raises(FileNotFoundError):
        RFStation(str(path), only_r=True, prime_comp='R')


@pytest.mark.parametrize('phase, comp, leg', [('S', 'L', 'P'), ('SKKS', 'Z', 'P'), ('P', 'R', 'S')])
def test_receiver_side_piercing_points(tmp_path, phase, comp, leg):
    station_files(tmp_path, 'A', phase, comp)
    para = parameters(tmp_path, 'A')
    depth = RFDepth(para)
    depth.makedata()
    result = depth.rfdepth[0]
    model = DepModel(para.depth_axis)
    offset = model.radius_s(result['rayp'][0], phase=leg, sphere=phase == 'P')
    lat, lon = latlon_from(30., 100., 90., rad2deg(offset))
    np.testing.assert_allclose(result['piercelat'][0], lat, atol=1e-6)
    np.testing.assert_allclose(result['piercelon'][0], lon, atol=1e-6)


def test_sp_zero_perturbation_and_ccp_stack(tmp_path):
    for station in 'AB':
        station_files(tmp_path, station, 'SKS', 'L')
    para = parameters(tmp_path, 'AB')
    model = DepModel(para.depth_axis)
    grid = np.ones((len(para.depth_axis), 2, 2))
    path = tmp_path / 'model.npz'
    np.savez(path, dep=para.depth_axis, lat=[29., 31.], lon=[99., 101.],
             vp=model.vp[:, None, None] * grid, vs=model.vs[:, None, None] * grid)
    one_d = RFDepth(para)
    one_d.makedata()
    three_d = RFDepth(para, velmod3d=str(path))
    three_d.makedata()
    for key in ('moveout_correct', 'piercelat', 'piercelon'):
        np.testing.assert_allclose(one_d.rfdepth[0][key], three_d.rfdepth[0][key])

    ccp = CCP3D()
    ccp.cpara = para
    para.center_bin = [30., 100., 0., 0., 0.1]
    para.stack_range = para.depth_axis
    ccp.stack_mul = 1
    ccp.initial_grid()
    ccp.stack()
    stack = ccp.stack_data[0]
    np.testing.assert_array_equal(stack['count'], np.full(51, 2))
    np.testing.assert_allclose(stack['mu'], one_d.rfdepth[0]['moveout_correct'][0])


def test_missing_first_station_is_logged_and_next_station_is_read(tmp_path, caplog):
    station_files(tmp_path, 'A', 'SKS', 'L')
    depth = RFDepth(parameters(tmp_path, ['missing', 'A']))
    depth.makedata()
    assert 'station missing' in caplog.text
    assert [d['station'] for d in depth.rfdepth] == ['XX.A']


def test_sp_velocity_perturbation(tmp_path):
    # A uniform Vs increase shortens the S path travel time. Use the
    # unperturbed ray geometry to predict the first-order correction.
    path = station_files(tmp_path, 'A', 'S', 'Z')
    para = parameters(tmp_path, 'A')
    rf = RFStation(str(path), only_r=True, prime_comp='Z')
    model = DepModel(para.depth_axis)
    grid = np.ones((len(para.depth_axis), 2, 2))
    modfile = tmp_path / 'fast_s.npz'
    np.savez(modfile, dep=para.depth_axis, lat=[29., 31.], lon=[99., 101.],
             vp=model.vp[:, None, None] * grid, vs=1.02 * model.vs[:, None, None] * grid)
    depth = RFDepth(para, velmod3d=str(modfile))
    depth.makedata()

    p = rf.rayp[0] / 6371.
    qs = np.sqrt(model.vs**-2 - p**2)
    qp = np.sqrt(model.vp**-2 - p**2)
    travel_s = model.dz / (model.vs**2 * qs)
    time = np.cumsum(model.dz * (qs - qp) + travel_s * (1 / 1.02 - 1))
    expected = np.interp(time, rf.time_axis, rf.data_prime[0])
    np.testing.assert_allclose(depth.rfdepth[0]['moveout_correct'][0], expected, atol=1e-7)


def test_missing_stations_leave_previous_output_intact(tmp_path):
    para = parameters(tmp_path, ['missing'])
    previous = tmp_path / 'depth.npy'
    previous.write_bytes(b'previous results')
    with pytest.raises(FileNotFoundError):
        RFDepth(para).makedata()
    assert previous.read_bytes() == b'previous results'


def test_explicit_component_override(tmp_path):
    path = station_files(tmp_path, 'A', 'SKS', 'Z')
    # A manually selected component takes precedence over automatic detection.
    (path / '2020.001.00.00.00_SKS_L.sac').touch()
    depth = RFDepth(parameters(tmp_path, ['A']))
    depth.prime_comp = 'Z'
    depth.makedata()
    assert len(depth.rfdepth) == 1
