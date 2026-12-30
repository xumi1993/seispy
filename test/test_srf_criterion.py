import pytest

from seispy.para import RFPara


@pytest.mark.parametrize('phase', ['S', 'SKS', 'SKKS'])
@pytest.mark.parametrize('comp', ['RTZ', 'LQT'])
def test_s_receiver_function_criterion(phase, comp):
    para = RFPara()
    para.phase = phase
    para.comp = comp
    para.criterion = 'LAB'
    assert para.criterion == 'lab'
    with pytest.raises(ValueError, match='lab'):
        para.criterion = 'crust'


def test_criterion_before_phase_in_config(tmp_path):
    cfg = tmp_path / 'srf.cfg'
    cfg.write_text('[path]\n[processing]\ncriterion = lab\nphase = SKKS\ncomp = LQT\n')
    para = RFPara.read_para(str(cfg))
    assert para.phase == 'SKKS'
    assert para.criterion == 'lab'


def test_p_criterion_unchanged():
    para = RFPara()
    para.criterion = 'crust'
    assert para.criterion == 'crust'
    with pytest.raises(ValueError, match='crust'):
        para.criterion = 'lab'
