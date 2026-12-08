##########################################################################################
# tests/oops/test_galileo.py
##########################################################################################
"""Tests for the Galileo mission support, host_galileo.oops._galileo."""

from typing import Any

import julian
import numpy as np
import oops
import pytest
from conftest import (RIM_SECONDS, SCLK_EPOCH, FakeKernel, FakeSpice, FakeSpiceDB,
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


def test_months_span_the_mission() -> None:
    end = _Galileo.TDB0 + _Galileo.MONTHS * _Galileo.DTDB
    assert end == pytest.approx(_Galileo.TDB1)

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


def test_initialize_marks_every_month_loaded() -> None:
    _Galileo.initialize()
    assert _Galileo.CK_LOADED.all()
    assert _Galileo.SPK_LOADED.all()
    assert all(kernels == [] for kernels in _Galileo.CK_LIST)
    assert all(kernels == [] for kernels in _Galileo.SPK_LIST)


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
    assert not _Galileo.CK_LOADED.any()
    assert not _Galileo.SPK_LOADED.any()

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


def test_load_kernels_takes_every_c_kernel_of_a_set_if_asof_selects_none(
        fake_spicedb: FakeSpiceDB) -> None:
    fake_spicedb.ck_failures = 1
    _Galileo.load_kernels(asof='1990-01-01')
    asof = '1990-01-01T00:00:00'
    assert fake_spicedb.named('furnish_ck') == [
        ((-77,), {'name': 'GAL-CK-PREDICTED', 'time': _MISSION, 'asof': asof}),
        ((-77,), {'name': 'GAL-CK-PREDICTED', 'time': _MISSION}),
        ((-77,), {'name': 'GAL-CK', 'time': _MISSION, 'asof': asof})]


def test_load_kernels_raises_without_c_kernels(fake_spicedb: FakeSpiceDB) -> None:
    fake_spicedb.ck_failures = 2
    with pytest.raises(ValueError, match='no results found matching query'):
        _Galileo.load_kernels()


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
# initialize_kernels()
##########################################################################################


def _month_start(month: float) -> str:
    """The ISO time of a fractional month of the mission, to the millisecond."""

    tdb = _Galileo.TDB0 + month * _Galileo.DTDB
    return str(julian.iso_from_tai(julian.tai_from_tdb(tdb), digits=3))


def test_initialize_kernels_assigns_months() -> None:
    kernel = FakeKernel('a.bc', _month_start(10.5), _month_start(12.5))
    lists = np.empty(_Galileo.MONTHS, dtype='object')
    _Galileo.initialize_kernels([kernel], lists)
    assert [m for m in range(_Galileo.MONTHS) if lists[m]] == [10, 11, 12, 13]


def test_initialize_kernels_clips_to_the_mission() -> None:
    kernel = FakeKernel('a.bc', '1980-01-01T00:00:00', '2010-01-01T00:00:00')
    lists = np.empty(_Galileo.MONTHS, dtype='object')
    _Galileo.initialize_kernels([kernel], lists)
    assert all(kernels == [kernel] for kernels in lists)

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
    assert kwargs['time'] == (tdb, tdb + 1.)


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
