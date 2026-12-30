##########################################################################################
# host_galileo/oops/_galileo.py
##########################################################################################
"""The Galileo mission support shared by the instrument hosts, and the label text reader.

``_Galileo`` holds the mission's SPICE kernel handling: the kernels that it selects from
the SPICE database, the spacecraft clock conversion, the instrument kernels, and the list
of kernels that apply to an observation. ``_label_dict`` and its helpers read a parsed
PDS3 label with each date and time as the label writes it.
"""

import datetime as dt
import numbers
import re

import numpy as np

import julian
import spicedb
import cspyce
import oops

from oops.body import Body
from pdsparser import Pds3Label

# Mission targets, rough time divisions
TIMELINE = [
    {'ET': 0, 'UTC': '1989-10-18T12:00:00.00', 'target': 'VENUS',   'moons': False},
    {'ET': 0, 'UTC': '1990-07-08T12:00:00.00', 'target': 'EARTH',   'moons': True},
    {'ET': 0, 'UTC': '1991-05-29T12:00:00.00', 'target': 'GASPRA',  'moons': False},
    {'ET': 0, 'UTC': '1992-07-08T12:00:00.00', 'target': 'EARTH',   'moons': True},
    {'ET': 0, 'UTC': '1993-04-28T12:00:00.00', 'target': 'IDA',     'moons': True},
    {'ET': 0, 'UTC': '1994-07-16T12:00:00.00', 'target': 'SL9',     'moons': False},
    {'ET': 0, 'UTC': '1994-07-22T12:00:00.00', 'target': 'JUPITER', 'moons': True}
]

for _phase in TIMELINE:
    _phase['ET'] = julian.tdb_from_tai(julian.tai_from_iso(_phase['UTC']))


class _Galileo:
    """An instance-free class to hold Galileo-specific parameters.

    Attributes:
        START_TIME (str): The start of the mission as an ISO date.
        STOP_TIME (str): The end of the mission as an ISO date.
        SPACECRAFT_ID (int): The NAIF ID of the Galileo spacecraft.
        loaded_instruments (list[str]): The names of the instruments whose kernels have
            been loaded.
        initialized (bool): True after :meth:`initialize` has been called.
        sclk_loaded (bool): True after the spacecraft clock kernel has been furnished.
    """

    START_TIME = '1989-10-18'
    STOP_TIME  = '2003-09-21'
    SPACECRAFT_ID = -77

    loaded_instruments = []

    initialized = False
    sclk_loaded = False

    @staticmethod
    def initialize(planets=None, asof=None, irregulars=True):
        """Initialize the Galileo mission internals.

        After the first call, later calls to this function are ignored.

        Parameters:
            planets (int | list[int], optional): The planets to define, as for
                :meth:`~oops.Body.define_solar_system`. None or 0 means all. Jupiter
                (5) is always defined, because the spacecraft path is relative to it,
                so a list without 5 gets 5 added; the list given is not changed.
            asof (str, optional): Only use SPICE kernels released on or before this date;
                None to ignore. A kind of kernel of which none was released by the date
                is selected as without a date.
            irregulars (bool, optional): True to include the irregular satellites; False
                otherwise.
        """

        if _Galileo.initialized:
            return

        # Make sure the leap seconds have been loaded
        oops.spice.load_leap_seconds()

        # The spacecraft path is relative to Jupiter, so Jupiter is always defined. Only
        # None and 0 mean all planets; an empty list selects none, so it gets 5 too.
        if planets is not None and not (isinstance(planets, numbers.Integral)
                                        and planets == 0):
            planets = ([planets] if isinstance(planets, numbers.Integral)
                       else list(planets))
            if 5 not in planets:
                planets = [*planets, 5]

        # Define some important paths and frames
        Body.define_solar_system(_Galileo.START_TIME, _Galileo.STOP_TIME, asof=asof,
                                 planets=planets, irregulars=irregulars)

        _ = oops.path.SpicePath('GLL', 'JUPITER')

        _Galileo.initialized = True

    @staticmethod
    def reset():
        """Reset the internal parameters.

        Can be useful for debugging.
        """
        _Galileo.loaded_instruments = []

        _Galileo.initialized = False
        _Galileo.sclk_loaded = False

    @staticmethod
    def load_kernels(asof=None):
        """Furnish the clock kernel and the spacecraft's SP and C kernels.

        All three come from the SPICE database, each over the whole mission: the clock
        kernel through :meth:`load_sclk`, the SP kernels of the GAL-SPK sets, and the C
        kernels of the predicted set, GAL-CK-PREDICTED, and then of the reconstructed
        set, GAL-CK. spicedb furnishes the kernels of one query in the order of their load
        priorities and release dates, and a kernel furnished later takes precedence where
        two cover the same time, so the reconstructed C kernels take precedence over the
        predicted ones, and the predicted ones give the pointing in the gaps of the
        reconstructed ones.

        Parameters:
            asof (str, optional): Only use kernels released by this date, in ISO date or
                date-time format; None for the latest. A kind of kernel of which none
                was released by the date is selected as without a date.
        """

        if asof is not None:
            (day, sec) = julian.day_sec_from_iso(asof)
            asof = julian.ymdhms_format_from_day_sec(day, sec)

        _Galileo.load_sclk(asof)

        time = (_Galileo.START_TIME, _Galileo.STOP_TIME)
        spicedb.open_db()
        spicedb.furnish_spk(_Galileo.SPACECRAFT_ID, name='GAL-SPK%', time=time, asof=asof)

        # Each C kernel set has its own query, because spicedb leaves out a kernel whose
        # whole span the higher-priority kernels of the same query cover. The spans of
        # the reconstructed kernels cover those of the predicted kernels of 1998 and
        # 2000, but the reconstructed files have gaps, such as 1998-03-29 00:38 during
        # E14, which only the predicted kernels fill.
        for name in ('GAL-CK-PREDICTED', 'GAL-CK'):
            spicedb.furnish_ck(_Galileo.SPACECRAFT_ID, name=name, time=time, asof=asof)

        spicedb.close_db()

    @staticmethod
    def load_sclk(asof=None):
        """Furnish the leap-second and Galileo spacecraft clock kernels if not yet loaded.

        Unlike :meth:`initialize`, this loads nothing else, so a clock conversion costs
        two text kernels rather than the full mission kernel set. The clock kernel is the
        latest that the SPICE database lists for the spacecraft.

        Parameters:
            asof (str, optional): Only use a clock kernel released by this date, in the
                format "yyyy-mm-ddThh:mm:ss"; None for the latest. If none was released
                by the date, spicedb uses the latest.
        """

        if _Galileo.sclk_loaded:
            return

        oops.spice.load_leap_seconds()

        spicedb.open_db()
        spicedb.furnish_inst(_Galileo.SPACECRAFT_ID, types='SCLK', asof=asof)
        spicedb.close_db()

        _Galileo.sclk_loaded = True

    @staticmethod
    def tdb_from_sclk(count):
        """Convert a Galileo spacecraft clock count to seconds TDB.

        The kernels needed are furnished on the first call through :meth:`load_sclk`, so
        no call to :meth:`initialize` is required. The result is the start of the frame
        that the count names, which is not the start of the exposure: the shutter opens
        up to 6.5 s later, depending on the frame duration, or one frame earlier for an
        extended exposure.

        Parameters:
            count (str): The clock count as one to four integer fields (RIM, mod-91,
                mod-10 and mod-8), separated by any non-alphanumeric characters, as in
                the label form "RRRRRRRR.MM" or the SPICE form "RRRRRRRR:MM:S:T".
                Missing trailing fields are taken as zero.

        Returns:
            float: The time in seconds TDB.

        Raises:
            OopsValueError: If the count has more than four fields or a field is not an
                unsigned integer.
        """

        _Galileo.load_sclk()

        fields = re.split(r'[^0-9A-Za-z]+', count.strip())
        if len(fields) > 4 or not all(field.isdigit() for field in fields):
            raise oops.OopsValueError('invalid Galileo spacecraft clock count: '
                                      f'{count!r}')

        fields += ['0'] * (4 - len(fields))
        return cspyce.scs2e(_Galileo.SPACECRAFT_ID,
                            ':'.join(str(int(field)) for field in fields))

    @staticmethod
    def insert_exposure_sclk(obs):
        """Insert the spacecraft clock readings of an observation's exposure.

        The subfields `exposure_start_sclk`, `exposure_midtime_sclk` and
        `exposure_end_sclk` are the spacecraft clock at ``obs.time[0]``, ``obs.midtime``
        and ``obs.time[1]``, the start, the middle and the end of the observation's
        exposure as built, after any `cadence` or `timeshift` override. Each is the text
        that ``cspyce.sce2s`` gives for its time with the Galileo spacecraft clock, -77,
        partition included, such as "1/03497521:54:6:4". A subfield is left out when the
        clock kernel does not cover its time, which ``cspyce.sce2s`` reports as
        SPICE(VALUEOUTOFRANGE); each of the three is decided on its own.

        Parameters:
            obs (oops.Observation): The observation, which is given the subfields.

        Raises:
            KeyError | RuntimeError: If no spacecraft clock kernel is furnished; the
                type depends on the error action of cspyce.
        """

        for (name, tdb) in (('exposure_start_sclk'  , obs.time[0]),
                            ('exposure_midtime_sclk', obs.midtime),
                            ('exposure_end_sclk'    , obs.time[1])):
            # cspyce raises ValueError or RuntimeError, depending on its error action;
            # only SPICE(VALUEOUTOFRANGE), a time outside every partition, is skipped
            try:
                sclk = cspyce.sce2s(_Galileo.SPACECRAFT_ID, float(tdb))
            except (ValueError, RuntimeError) as err:
                if 'SPICE(VALUEOUTOFRANGE)' not in str(err):
                    raise
                continue
            obs.insert_subfield(name, sclk)

    ######################################################################################
    # Routines for managing the loading other kernels
    ######################################################################################

    @staticmethod
    def load_instruments(instruments=None, asof=None):
        """Load the SPICE kernels for the Galileo mission.

        This also defines the basic paths and frames.

        It is generally only to be called once.

        Parameters:
            instruments (list[str], optional): The names of the instruments whose kernels
                to load. On the first call, 'SSI' is always included.
            asof (str, optional): Only use SPICE kernels released on or before this date,
                in ISO date or date-time format; None for the latest. A kind of kernel of
                which none was released by the date is selected as without a date.
        """

        # Copy so that the caller's list is never modified
        instruments = [] if instruments is None else list(instruments)

        # Load the default instruments on the first pass
        if _Galileo.loaded_instruments == []:
            instruments += ['SSI']

        # Skip instruments that are already loaded, and duplicates
        instruments = [inst for inst in dict.fromkeys(instruments)
                       if inst not in _Galileo.loaded_instruments]

        # On later calls, return quickly if there's nothing to do
        if instruments == []:
            return

        # Check the formatting of the "as of" date
        if asof is not None:
            (day, sec) = julian.day_sec_from_iso(asof)
            asof = julian.ymdhms_format_from_day_sec(day, sec)

        # Furnish instruments and frames; Note GLL has no frame kernel
        spicedb.open_db()
        _ = spicedb.furnish_inst(_Galileo.SPACECRAFT_ID, inst=instruments, asof=asof)
        spicedb.close_db()

        _Galileo.loaded_instruments += instruments

    ######################################################################################
    # Routines for managing text kernel information
    ######################################################################################

    @staticmethod
    def spice_instrument_kernel(inst, asof=None):
        """A dictionary containing the Instrument Kernel information.

        Also furnishes it for use by the SPICE tools.

        Parameters:
            inst (str | list | tuple): One of "SSI", etc.
            asof (str, optional): Only use a kernel released on or before this date, in
                ISO date or date-time format; None for the latest. If none was released
                by the date, the kernel is selected as without a date.

        Returns:
            tuple[dict, str]: The dictionary generated by :func:`textkernel.from_file`
            and the name of the kernel.
        """
        if asof is not None:
            (day,sec) = julian.day_sec_from_iso(asof)
            asof = julian.ymdhms_format_from_day_sec(day, sec)

        spicedb.open_db()
        kernel_info = spicedb.select_inst(_Galileo.SPACECRAFT_ID, types='IK', inst=inst,
                                          asof=asof)
        spicedb.furnish_kernels(kernel_info, fast=True)
        spicedb.close_db()

        return (spicedb.as_dict(kernel_info), spicedb.as_names(kernel_info)[0])

    @staticmethod
    def used_kernels(time, inst, return_all_planets=False, ck=True):
        """The kernels associated with a Galileo observation.

        The list covers a selected range of times.

        Parameters:
            time (tuple[float, float]): A (start, stop) tuple of times in seconds TDB.
            inst (str | list | tuple): The instrument name, e.g., 'ssi'.
            return_all_planets (bool, optional): Include kernels for all planets, not just
                the target of the mission phase containing the start time.
            ck (bool, optional): True (default) to include CK (pointing) kernels; False to
                exclude them, e.g. for an observation whose pointing came from a custom
                frame rather than SPICE, where any furnished CK is unrelated to how the
                observation was actually pointed.

        Returns:
            list[str]: The basenames of the furnished kernels that apply to the
            observation.
        """
        # Determine targets based on mission phase, or return_all_planets
        if return_all_planets:
            targets = ['MERCURY', 'VENUS', 'EARTH', 'MARS', 'JUPITER', 'SATURN', 'URANUS',
                       'NEPTUNE']
            moons = [False, False, True, True, True, True, True, True]
        else:
            times = np.array([phase['ET'] for phase in TIMELINE])
            i = np.max(np.where(time[0] >= times))
            targets = [TIMELINE[i]['target']]
            moons = [TIMELINE[i]['moons']]

        # Specify desired body ids
        bodies = []
        for target, moon in zip(targets, moons, strict=True):
            # Shoemaker-Levy 9 has no SPICE body to look up, so it adds no kernels
            if target == 'SL9':
                continue
            body = cspyce.bodn2c(target)
            barycenter = np.trunc(body/100).astype(int)
            bodies += [barycenter, body]

            # Add moons if requested. Body keeps no list of the Moon, and none for the
            # asteroids, so Earth gets the Moon and an asteroid gets nothing.
            if moon:
                if target == 'EARTH':
                    bodies += [301]
                else:
                    bodies += getattr(Body, target + '_MOONS_LOADED', [])

        types = None
        if not ck:
            types = [t for t in spicedb.KERNEL_TYPE_SORT_ORDER if t != 'CK']

        # spicedb compares times in seconds TAI
        time_tai = tuple(julian.tai_from_tdb(t) for t in time)

        # Return the relevant used kernels
        return spicedb.used_basenames(types=types, time=time_tai, inst=inst,
                                      sc=_Galileo.SPACECRAFT_ID, bodies=bodies)


# The parts of the source text of a PDS3 sequence or set: a quoted string, a delimiter,
# or the text between them, in which a unit such as <KM/(S*S)> is one part of its
# value even if it holds parentheses
_SOURCE_TOKEN = re.compile(r'"[^"]*"|\'[^\']*\'|[(){},]|(?:[^"\'(){},<]|<[^>]*>)+')


def _label_dict(label, options):
    """The content of a parsed PDS3 label, every date and time as the label writes it.

    Parameters:
        label (Pds3Label): The parsed label. If it was parsed without the source text of
            its values, its content is parsed again, with sources True and the method
            and first_suffix of `options`, for that text.
        options (dict[str, Any]): The PDS3 options of the call, with the method.

    Returns:
        dict[str, Any]: The label as a dictionary, as the parser gives it, except that
        every value that the parser gives as a :class:`datetime.date`,
        :class:`datetime.time` or :class:`datetime.datetime`, at any depth and in a list
        or a set too, is the text that the label writes for it, character for
        character, such as "1996-06-03T17:05:38.015Z". A quoted time is the text inside
        its quotes. The "_source" entries are left out unless `options` gives sources
        True, and then each value has its entry, from the label parsed again if `label`
        lacks them. The parser's "_fmt", "_day" and "_sec" entries beside a time are
        kept. A key whose value is None, such as END, is left out.
    """

    sourced = label.dict
    if not any(key.endswith('_source') for key in sourced):
        sourced = Pds3Label(label.content, method=options['method'], sources=True,
                            first_suffix=options.get('first_suffix', True)).dict
    return _with_source_times(label.as_dict(), sourced,
                              keep=options.get('sources', False))


def _with_source_times(dict_, sourced, *, keep):
    """A dictionary of a PDS3 label with its dates and times as the label writes them.

    Parameters:
        dict_ (dict[str, Any]): The dictionary, or that of one object or group of it. It
            is not modified.
        sourced (dict[str, Any]): The same part of the label, parsed with sources True.
        keep (bool): True to keep the "_source" entries, each one taken from `sourced`
            where `dict_` lacks it.

    Returns:
        dict[str, Any]: A copy of `dict_` in which each value that holds a date or a time
        has it as the text of the "_source" entry of its key, and of the key without
        "_list" for the list beside a set. In a set, only the dates and times are
        replaced. A key whose value is None is left out.
    """

    result = {}
    for (key, value) in dict_.items():
        if value is None or (key.endswith('_source') and not keep):
            continue
        if isinstance(value, dict):
            value = _with_source_times(value, sourced[key], keep=keep)
        elif _has_time(value):
            name = key[:-5] if key.endswith('_list') and isinstance(value, list) else key
            text = sourced[name + '_source']
            if isinstance(value, (list, set)):
                text = _source_items(text)
            if isinstance(value, set):
                value = _source_set(value, dict_[key + '_list'], text)
            else:
                value = _source_value(value, text)
        result[key] = value
        source_key = key + '_source'
        if keep and source_key in sourced and source_key not in dict_:
            result[source_key] = sourced[source_key]
    return result


def _has_time(value):
    """True if a value of a parsed PDS3 label is a date or a time, or holds one.

    Parameters:
        value (Any): The value.

    Returns:
        bool: True for a :class:`datetime.date`, :class:`datetime.time` or
        :class:`datetime.datetime`, or a list or set that holds one at any depth.
    """

    if isinstance(value, (list, set)):
        return any(_has_time(item) for item in value)
    return isinstance(value, (dt.date, dt.time))


def _source_items(text):
    """The source text of each element of a PDS3 sequence or set.

    Parameters:
        text (str): The source text of the sequence or set, as the parser gives it, such
            as "(2005-001T00:00:00, 2005-002T00:00:00)". A value's unit, such as
            <KM/(S*S)>, is part of the text of its element.

    Returns:
        list: The text of each element, without surrounding blanks; a list of them for
        each inner sequence of a 2-D sequence.
    """

    stack = [[]]
    for token in _SOURCE_TOKEN.findall(text):
        if token in {'(', '{'}:
            stack.append([])
        elif token in {')', '}'}:
            items = stack.pop()
            stack[-1].append(items)
        elif token != ',' and token.strip():
            stack[-1].append(token.strip())
    return stack[0][0]


def _source_set(members, listed, texts):
    """A set of a parsed PDS3 label with each date and time in it as its source text.

    Parameters:
        members (set[Any]): The set, as the parser gives it.
        listed (list[Any]): The members of the set as the parser lists them beside it,
            in the order of the label and without their units.
        texts (list[str]): The source text of each member of `listed`, as
            :func:`_source_items` gives them.

    Returns:
        set[Any]: `members` with each date and time replaced by its source text. Every
        other member, such as a number with its unit, is the member of `members`.
    """

    times = {text for (item, text) in zip(listed, texts, strict=True) if _has_time(item)}
    return {item for item in members if not _has_time(item)} | times


def _source_value(value, source):
    """A value of a parsed PDS3 label with each date and time in it as its source text.

    Parameters:
        value (Any): The value, or a list of values, at any depth.
        source (str | list): The source text of the value, or that of each element of
            the list, as :func:`_source_items` gives them.

    Returns:
        Any: The value with each date and time replaced by its source text.
    """

    if isinstance(value, list):
        return [_source_value(item, text) for (item, text) in zip(value, source,
                                                                  strict=True)]
    if isinstance(value, (dt.date, dt.time)):
        return source
    return value

##########################################################################################
