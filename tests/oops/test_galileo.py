##########################################################################################
# tests/oops/test_galileo.py
##########################################################################################
"""Tests for the Galileo mission support, host_galileo.oops._galileo."""

from typing import Any

import cspyce
import julian
import numpy as np
import oops
import pytest
from conftest import (RIM_SECONDS, SCLK_EPOCH, FakeSpice, FakeSpiceDB, fake_sce2s,
                      fake_scs2e)
from oops.body import Body
from pdsparser import Pds3Label

from host_galileo.oops._galileo import TIMELINE, _Galileo, _label_dict

##########################################################################################
# Mission timeline
##########################################################################################


def test_timeline_times_follow_their_dates() -> None:
    assert [phase['ET'] for phase in TIMELINE] == pytest.approx(
        [julian.tdb_from_tai(julian.tai_from_iso(phase['UTC'])) for phase in TIMELINE])


def test_timeline_is_in_order() -> None:
    times = [phase['ET'] for phase in TIMELINE]
    assert times == sorted(times)


##########################################################################################
# initialize() and reset()
##########################################################################################


def test_initialize_defines_the_solar_system_and_spacecraft(
        fake_spice: FakeSpice) -> None:
    _Galileo.initialize(planets=[5], asof='2000-01-01', irregulars=False)
    assert fake_spice.solar_system == [(('1989-10-18', '2003-09-21'),
                                        {'asof': '2000-01-01', 'planets': [5],
                                         'irregulars': False})]
    assert fake_spice.spice_paths == [('GLL', 'JUPITER')]
    assert fake_spice.leap_seconds == 1


@pytest.mark.parametrize(('planets', 'passed'), [
    ([6, 7], [6, 7, 5]), (6, [6, 5]), ([5, 6], [5, 6]), (None, None), (0, 0),
    ([], [5]), (np.int64(6), [6, 5]),
], ids=['list-without-jupiter', 'one-planet', 'list-with-jupiter', 'none', 'zero',
        'empty-list', 'numpy-integer'])
def test_initialize_always_defines_jupiter(fake_spice: FakeSpice, planets: Any,
                                           passed: Any) -> None:
    _Galileo.initialize(planets=planets)
    assert fake_spice.solar_system[0][1]['planets'] == passed


def test_initialize_leaves_the_callers_planets_unchanged(fake_spice: FakeSpice) -> None:
    planets = [6, 7]
    _Galileo.initialize(planets=planets)
    assert planets == [6, 7]


def test_initialize_runs_once(fake_spice: FakeSpice) -> None:
    _Galileo.initialize()
    _Galileo.initialize()
    assert len(fake_spice.solar_system) == 1
    assert _Galileo.initialized


def test_reset_clears_state() -> None:
    _Galileo.initialize()
    _Galileo.load_sclk()
    _Galileo.loaded_instruments = ['SSI']
    _Galileo.reset()
    assert not _Galileo.initialized
    assert not _Galileo.sclk_loaded
    assert _Galileo.loaded_instruments == []

##########################################################################################
# load_kernels(), load_sclk() and tdb_from_sclk()
##########################################################################################


_MISSION = ('1989-10-18', '2003-09-21')
_CLOCK_KERNEL = [((-77,), {'types': 'SCLK', 'asof': None})]


def test_load_kernels_furnishes_the_database_sets(fake_spicedb: FakeSpiceDB) -> None:
    _Galileo.load_kernels()
    assert fake_spicedb.named('furnish_inst') == _CLOCK_KERNEL
    assert fake_spicedb.named('furnish_spk') == [
        ((-77,), {'name': 'GAL-SPK%', 'time': _MISSION, 'asof': None})]
    assert fake_spicedb.named('furnish_ck') == [
        ((-77,), {'name': 'GAL-CK-PREDICTED', 'time': _MISSION, 'asof': None}),
        ((-77,), {'name': 'GAL-CK', 'time': _MISSION, 'asof': None})]


def test_load_kernels_formats_asof(fake_spicedb: FakeSpiceDB) -> None:
    _Galileo.load_kernels(asof='2000-02-03')
    for name in ('furnish_inst', 'furnish_spk', 'furnish_ck'):
        assert fake_spicedb.named(name)[0][1]['asof'] == '2000-02-03T00:00:00'


def test_load_sclk_furnishes_the_clock_kernel_once(fake_spice: FakeSpice,
                                                   fake_spicedb: FakeSpiceDB) -> None:
    _Galileo.load_sclk()
    _Galileo.load_sclk()
    assert fake_spicedb.named('furnish_inst') == _CLOCK_KERNEL
    assert fake_spice.leap_seconds == 1


def test_tdb_from_sclk_needs_no_initializer(fake_spicedb: FakeSpiceDB) -> None:
    assert _Galileo.tdb_from_sclk('00030612.00') == fake_scs2e(-77, '30612:0:0:0')
    assert not _Galileo.initialized
    assert fake_spicedb.named('furnish_inst') == _CLOCK_KERNEL


@pytest.mark.parametrize('count', ['00030612:00:0:0', '30612.0', '30612', ' 00030612.00 ',
                                   '30612/0/0/0'],
                         ids=['spice-form', 'short-label', 'rim-only', 'padded',
                              'other-delimiter'])
def test_tdb_from_sclk_equivalent_forms(count: str) -> None:
    assert _Galileo.tdb_from_sclk(count) == _Galileo.tdb_from_sclk('00030612.00')


def test_tdb_from_sclk_passes_every_field() -> None:
    assert _Galileo.tdb_from_sclk('30612.45:3:2') == fake_scs2e(-77, '30612:45:3:2')


def test_tdb_from_sclk_fake_clock_is_linear() -> None:
    assert _Galileo.tdb_from_sclk('1') - _Galileo.tdb_from_sclk('0') == pytest.approx(
        RIM_SECONDS)
    assert _Galileo.tdb_from_sclk('0') == SCLK_EPOCH


@pytest.mark.parametrize('count', ['', 'abc.00', '1:2:3:4:5', '30612.x1'],
                         ids=['empty', 'letters', 'five-fields', 'bad-field'])
def test_tdb_from_sclk_rejects_invalid_counts(count: str) -> None:
    with pytest.raises(oops.OopsValueError,
                       match='invalid Galileo spacecraft clock count') as info:
        _Galileo.tdb_from_sclk(count)
    assert repr(count) in str(info.value)

##########################################################################################
# insert_exposure_sclk()
##########################################################################################

def clock_snapshot(tstart: float, texp: float) -> oops.observation.Snapshot:
    """A Snapshot with the given exposure and the exposure clock subfields inserted."""

    obs = oops.observation.Snapshot(('v', 'u'),
                                    cadence=oops.cadence.SnapCadence(tstart, texp),
                                    fov=oops.fov.FlatFOV((1.e-5, 1.e-5), (10, 10)),
                                    path='SSB', frame='J2000')
    _Galileo.insert_exposure_sclk(obs)
    return obs


@pytest.mark.parametrize(('name', 'expected'), [
    ('exposure_start_sclk',   '1/00030612:00:0:0'),
    ('exposure_midtime_sclk', '1/00030612:01:0:0'),
    ('exposure_end_sclk',     '1/00030612:02:0:0'),
])
def test_insert_exposure_sclk_gives_the_clock_of_each_time(name: str,
                                                           expected: str) -> None:
    obs = clock_snapshot(fake_scs2e(-77, '30612:0:0:0'), 2 * RIM_SECONDS / 91)
    assert obs.subfields[name] == expected


def test_insert_exposure_sclk_leaves_out_a_time_the_clock_does_not_cover() -> None:
    obs = clock_snapshot(SCLK_EPOCH - 1., 4.)
    assert 'exposure_start_sclk' not in obs.subfields
    assert obs.subfields['exposure_midtime_sclk'] == '1/00000000:01:5:0'
    assert obs.subfields['exposure_end_sclk'] == '1/00000000:04:5:0'


def test_insert_exposure_sclk_passes_plain_floats(
        monkeypatch: pytest.MonkeyPatch) -> None:
    times: list[Any] = []

    def sce2s(sc: int, tdb: Any) -> str:
        times.append(tdb)
        return fake_sce2s(sc, tdb)

    monkeypatch.setattr(cspyce, 'sce2s', sce2s)
    clock_snapshot(np.float64(fake_scs2e(-77, '30612:0:0:0')), 2.)
    assert [type(tdb) for tdb in times] == [float, float, float]


def test_insert_exposure_sclk_loads_the_clock_kernel(fake_spicedb: FakeSpiceDB) -> None:
    clock_snapshot(fake_scs2e(-77, '30612:0:0:0'), 2.)
    assert fake_spicedb.named('furnish_inst') == _CLOCK_KERNEL


def test_insert_exposure_sclk_without_a_clock_kernel(
        monkeypatch: pytest.MonkeyPatch) -> None:
    def sce2s(sc: int, tdb: float) -> str:
        raise KeyError('SPICE(KERNELVARNOTFOUND) -- sce2s -- Kernel variable '
                       'SCLK_DATA_TYPE_77 was not found in the kernel pool.')

    monkeypatch.setattr(cspyce, 'sce2s', sce2s)
    with pytest.raises(KeyError, match='KERNELVARNOTFOUND'):
        clock_snapshot(fake_scs2e(-77, '30612:0:0:0'), 2.)


def test_insert_exposure_sclk_leaves_out_an_uncovered_time_under_runtime(
        monkeypatch: pytest.MonkeyPatch) -> None:
    """Under cspyce's RUNTIME error action, sce2s raises RuntimeError with
    SPICE(VALUEOUTOFRANGE) for a time the clock does not cover, and the subfield is left
    out."""

    def sce2s(sclk_id: int, tdb: float) -> str:
        raise RuntimeError('SPICE(VALUEOUTOFRANGE) -- sce2s -- Invalid value of ET.')

    monkeypatch.setattr(cspyce, 'sce2s', sce2s)
    obs = clock_snapshot(fake_scs2e(-77, '30612:0:0:0'), 2.)
    assert sorted(key for key in obs.subfields if key.endswith('_sclk')
                  and key.startswith('exposure_')) == []


@pytest.mark.parametrize(('error', 'pattern'), [
    (RuntimeError('SPICE(KERNELVARNOTFOUND) -- sce2s'), r'SPICE\(KERNELVARNOTFOUND\)'),
    (ValueError('SPICE(NOTINPART) -- sce2s'), r'SPICE\(NOTINPART\)'),
])
def test_insert_exposure_sclk_raises_any_other_clock_error(
        monkeypatch: pytest.MonkeyPatch, error: Exception, pattern: str) -> None:
    """A clock error other than SPICE(VALUEOUTOFRANGE), such as a missing clock kernel
    under the RUNTIME error action, is raised."""

    def sce2s(sclk_id: int, tdb: float) -> str:
        raise error

    monkeypatch.setattr(cspyce, 'sce2s', sce2s)
    with pytest.raises(type(error), match=pattern):
        clock_snapshot(fake_scs2e(-77, '30612:0:0:0'), 2.)

##########################################################################################
# load_instruments()
##########################################################################################


def test_load_instruments_includes_ssi_on_the_first_call(
        fake_spicedb: FakeSpiceDB) -> None:
    _Galileo.load_instruments()
    expected = [((-77,), {'inst': ['SSI'], 'asof': None})]
    assert fake_spicedb.named('furnish_inst') == expected
    assert _Galileo.loaded_instruments == ['SSI']


def test_load_instruments_skips_loaded_instruments(fake_spicedb: FakeSpiceDB) -> None:
    _Galileo.load_instruments()
    _Galileo.load_instruments(['SSI'])
    assert len(fake_spicedb.named('furnish_inst')) == 1


def test_load_instruments_leaves_the_callers_list_alone() -> None:
    instruments = ['NIMS']
    _Galileo.load_instruments(instruments)
    assert instruments == ['NIMS']
    assert _Galileo.loaded_instruments == ['NIMS', 'SSI']


def test_load_instruments_formats_asof(fake_spicedb: FakeSpiceDB) -> None:
    _Galileo.load_instruments(asof='2000-02-03')
    assert fake_spicedb.named('furnish_inst')[0][1]['asof'] == '2000-02-03T00:00:00'

##########################################################################################
# spice_instrument_kernel()
##########################################################################################


def test_spice_instrument_kernel(fake_spicedb: FakeSpiceDB) -> None:
    assert _Galileo.spice_instrument_kernel('SSI') == (fake_spicedb.kernel_dict,
                                                       'gll36001.ti')
    assert fake_spicedb.named('select_inst') == [((-77,), {'types': 'IK', 'inst': 'SSI',
                                                           'asof': None})]
    assert fake_spicedb.named('furnish_kernels')[0][1] == {'fast': True}


def test_spice_instrument_kernel_formats_asof(fake_spicedb: FakeSpiceDB) -> None:
    _Galileo.spice_instrument_kernel('SSI', asof='2000-02-03')
    assert fake_spicedb.named('select_inst')[0][1]['asof'] == '2000-02-03T00:00:00'

##########################################################################################
# used_kernels()
##########################################################################################


def _used_bodies(fake_spicedb: FakeSpiceDB, iso: str, **kwargs: Any) -> list[int]:
    """The bodies that used_kernels() asks spicedb about at the given time."""

    tdb = julian.tdb_from_iso(iso)
    assert _Galileo.used_kernels((tdb, tdb + 1.), 'ssi', **kwargs) == fake_spicedb.used
    return list(fake_spicedb.named('used_basenames')[-1][1]['bodies'])


def test_used_kernels_venus_phase(fake_spicedb: FakeSpiceDB) -> None:
    assert _used_bodies(fake_spicedb, '1990-02-10T05:00:00') == [2, 299]


def test_used_kernels_earth_phase_adds_the_moon(fake_spicedb: FakeSpiceDB) -> None:
    assert _used_bodies(fake_spicedb, '1990-12-08T00:00:00') == [3, 399, 301]


def test_used_kernels_asteroid_phase(fake_spicedb: FakeSpiceDB) -> None:
    assert _used_bodies(fake_spicedb, '1993-08-28T00:00:00') == [24310, 2431010]


def test_used_kernels_sl9_phase_has_no_bodies(fake_spicedb: FakeSpiceDB) -> None:
    assert _used_bodies(fake_spicedb, '1994-07-18T00:00:00') == []


def test_used_kernels_jupiter_phase(fake_spicedb: FakeSpiceDB) -> None:
    bodies = _used_bodies(fake_spicedb, '1996-06-26T08:46:04')
    assert bodies == [5, 599, *Body.JUPITER_MOONS_LOADED]


def test_used_kernels_all_planets(fake_spicedb: FakeSpiceDB) -> None:
    bodies = _used_bodies(fake_spicedb, '1996-06-26T08:46:04', return_all_planets=True)
    assert bodies[:6] == [1, 199, 2, 299, 3, 399]
    assert 301 in bodies


def test_used_kernels_passes_the_query(fake_spicedb: FakeSpiceDB) -> None:
    tdb = julian.tdb_from_iso('1996-06-26T08:46:04')
    _Galileo.used_kernels((tdb, tdb + 1.), 'ssi')
    kwargs = fake_spicedb.named('used_basenames')[0][1]
    assert kwargs['types'] is None
    assert kwargs['inst'] == 'ssi'
    assert kwargs['sc'] == -77
    # TDB - TAI is about 32 s, so the tolerance must be far tighter than that
    assert kwargs['time'] == pytest.approx(
        (julian.tai_from_tdb(tdb), julian.tai_from_tdb(tdb + 1.)), abs=1.e-3)


def test_used_kernels_without_cks(fake_spicedb: FakeSpiceDB) -> None:
    tdb = julian.tdb_from_iso('1996-06-26T08:46:04')
    _Galileo.used_kernels((tdb, tdb + 1.), 'ssi', ck=False)
    types = fake_spicedb.named('used_basenames')[0][1]['types']
    assert 'CK' not in types
    assert 'SPK' in types


##########################################################################################
# _label_dict()
##########################################################################################


def times_as_text(*lines: str, parsed_with_sources: bool = True,
                  **options: Any) -> Any:
    """_label_dict() of a label that holds `lines`, parsed strictly with sources unless
    `parsed_with_sources` is False, under the call's PDS3 `options`."""

    text = '\n'.join(['PDS_VERSION_ID = PDS3', *lines, 'END', ''])
    label = Pds3Label(text, method='strict', sources=parsed_with_sources)
    return _label_dict(label, {'method': 'strict', **options})


@pytest.mark.parametrize(('line', 'expected'), [
    ('T = 1996-06-26T08:46:04.890Z', '1996-06-26T08:46:04.890Z'),
    ('T = 1996-178T08:46:04.89', '1996-178T08:46:04.89'),
    ('T = 1996-06-26', '1996-06-26'),
    ('T = 08:46:04', '08:46:04'),
    ('T = "1996-06-26T08:46:04Z"', '1996-06-26T08:46:04Z'),
    ('T = (1996-06-26T08:46Z, "a, (b)", 5 <S>)', ['1996-06-26T08:46Z', 'a, (b)', 5]),
    ('T = ((1996-06-26, 1), (1997-001T00:00, 2))',
     [['1996-06-26', 1], ['1997-001T00:00', 2]]),
    ('T = {1996-06-26T08:46Z}', {'1996-06-26T08:46Z'}),
    ('T = (1996-06-26, 5 <KM/(S*S)>)', ['1996-06-26', 5]),
    ('T = {1996-06-26, 5 <S>}', {'1996-06-26', (5, '<S>')}),
], ids=['date-time', 'day-of-year', 'date', 'time', 'quoted', 'sequence', '2-D', 'set',
        'unit-with-parentheses', 'set-with-a-unit'])
def test_label_time_is_its_text(line: str, expected: Any) -> None:
    assert times_as_text(line)['T'] == expected


def test_label_set_list_gives_its_times_as_texts_in_order() -> None:
    label = times_as_text('T = {1996-06-26, 1995-001}')
    assert label['T_list'] == ['1996-06-26', '1995-001']


def test_label_time_in_an_object_is_its_text() -> None:
    label = times_as_text('OBJECT = IMAGE', 'T = 1996-06-26T08:46:04Z',
                          'END_OBJECT = IMAGE')
    assert label['IMAGE']['T'] == '1996-06-26T08:46:04Z'


@pytest.mark.parametrize(('key', 'expected'), [
    ('T_fmt', '1996-06-26T08:46:04.890'), ('T_day', -1284), ('T_sec', 31564.89),
])
def test_label_time_keeps_the_parser_keys(key: str, expected: Any) -> None:
    assert times_as_text('T = 1996-06-26T08:46:04.890Z')[key] == expected


def test_label_sources_are_left_out_by_default() -> None:
    assert 'T_source' not in times_as_text('T = 1996-06-26T08:46:04.890Z')


def test_label_sources_are_kept_when_asked_for() -> None:
    label = times_as_text('T = 1996-06-26T08:46:04.890Z', sources=True)
    assert label['T_source'] == '1996-06-26T08:46:04.890Z'


def test_label_without_sources_is_parsed_again() -> None:
    label = times_as_text('T = 1996-06-26T08:46:04.890Z', parsed_with_sources=False)
    assert label['T'] == '1996-06-26T08:46:04.890Z'


def test_label_without_sources_gives_the_sources_asked_for() -> None:
    label = times_as_text('T = 1996-06-26', 'OBJECT = IMAGE', 'T = 1996-06-26T08:46:04Z',
                          'END_OBJECT = IMAGE', parsed_with_sources=False, sources=True)
    assert label['T_source'] == '1996-06-26'
    assert label['IMAGE']['T_source'] == '1996-06-26T08:46:04Z'

##########################################################################################
