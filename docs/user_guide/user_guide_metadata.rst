=======================
Metadata and Subfields
=======================

The two labels
==============

An SSI product describes itself twice. The *PDS3 label* is the detached ``.LBL`` file
beside the image. The *VICAR header* is the label at the start of the image file
itself. The header was written first and the PDS3 label was made from it later, and the
two do not always agree; each also holds values that the other lacks.

The host takes its metadata from whichever of the two it read (see
:doc:`user_guide_files`): from the VICAR header alone when given the image file, from
the PDS3 label alone in an astrometry read of the label, and from both when given the
label otherwise.

Merging the two labels
======================

The VICAR header uses its own keywords. Where a header value has a PDS3 equivalent, the
host converts it to the PDS3 name, and to the form and type that the PDS3 label uses:

- A keyword that holds the same value under another name takes the PDS3 name: for
  example, ``EXP`` becomes ``EXPOSURE_DURATION``, ``PA`` becomes ``OBSERVATION_ID``,
  ``PICNO`` becomes ``IMAGE_ID``, ``TARGET`` becomes ``TARGET_NAME``, ``FILTER``
  becomes ``FILTER_NUMBER``, ``TLMFMT`` becomes ``TELEMETRY_FORMAT_ID``, and ``RA`` and
  ``DEC`` become ``RIGHT_ASCENSION`` and ``DECLINATION``.
- ``RIM`` and ``MOD91`` become ``SPACECRAFT_CLOCK_START_COUNT``, written as described
  below.
- The six ``SCET`` fields, from the year to the millisecond, become ``IMAGE_TIME``, and
  the six ``ERT`` fields become ``EARTH_RECEIVED_TIME``. Each is a string in the form in
  which the PDS3 label writes ``IMAGE_TIME``: the date, the time of day to the
  millisecond, and a final ``Z``. For example, the year 1996, day 155, 17 hours,
  5 minutes, 38 seconds, and 15 milliseconds become ``1996-06-03T17:05:38.015Z``. The
  fields themselves are left out.
- The code ``RATE`` becomes ``FRAME_DURATION`` in seconds, and the code ``GAIN`` becomes
  ``GAIN_MODE_ID``, such as ``400K``.
- ``FILTER_NAME`` comes from the filter number, and ``EXPOSURE_TYPE``, ``NORMAL`` or
  ``EXTENDED``, from the last of the ``MOFIBE`` flags, or of the ``FIBE`` flags in the
  headers of the images taken before the Jupiter tour.

A converted value appears in the merged metadata only under its PDS3 name, and the
original keyword stays in ``header_dict``. ``MOD10`` and ``MOD8``, the finer fields of
the clock count, keep their own names, since no PDS3 item holds them, and so do
``FIBE``, ``MOFIBE``, and every other header keyword that has no PDS3 equivalent.

Where only one label gives an item, its value is used. Where both give it, the item
always takes its value from the same label, for every image. Each choice rests on a
comparison of the two labels of every SSI product, and on checks against SPICE:

.. list-table::
   :header-rows: 1

   * - Items
     - Source
     - Why
   * - ``EXPOSURE_DURATION``
     - VICAR header
     - The exposures are fixed commanded steps, such as 4 1/6 ms and 45 5/6 ms. The
       header gives them to within a microsecond, and the label rounds them to two
       decimal places.
   * - The pointing and viewing geometry: ``CONE_ANGLE``, ``DECLINATION``,
       ``EMISSION_ANGLE``, ``ENTROPY``, ``INCIDENCE_ANGLE``,
       ``INTERCEPT_POINT_LATITUDE``, ``INTERCEPT_POINT_LINE``,
       ``INTERCEPT_POINT_LINE_SAMPLE``, ``INTERCEPT_POINT_LONGITUDE``,
       ``LOCAL_HOUR_ANGLE``, ``NORTH_AZIMUTH``, ``PHASE_ANGLE``, ``RIGHT_ASCENSION``,
       ``SUB_SOLAR_AZIMUTH``, ``SUB_SOLAR_LATITUDE``, ``SUB_SOLAR_LONGITUDE``,
       ``SUB_SPACECRAFT_AZIMUTH``, ``SUB_SPACECRAFT_LATITUDE``,
       ``SUB_SPACECRAFT_LINE``, ``SUB_SPACECRAFT_LINE_SAMPLE``,
       ``SUB_SPACECRAFT_LONGITUDE``, ``TARGET_CENTER_DISTANCE``, and ``TWIST_ANGLE``
     - VICAR header
     - The label rounds the header's values to fewer digits. Where the two differ by
       more, as in some images of the small moons of Jupiter, the header agrees with
       SPICE and the label does not.
   * - The compression ratios: ``ENCODING_COMPRESSION_RATIO``,
       ``ENCODING_MAX_COMPRESSION_RATIO``, and ``ENCODING_MIN_COMPRESSION_RATIO``
     - VICAR header
     - For the child images of an on-chip mosaic, the label copies the ratios of the
       parent image, while the header gives each image's own.
   * - ``CENTRAL_BODY_DISTANCE``
     - PDS3 label
     - The label is nearer the SPICE value for the images of the Earth flybys, and for an
       image of the Moon it gives the distance of the Earth, the planet that the Moon
       orbits, where the header gives that of the Moon itself. The header is nearer for
       the images of the Jupiter tour, where the label is off by a median of only
       64 km.
   * - ``COMPRESSION_TYPE``
     - PDS3 label
     - Where the two differ, the header says ``BARC INFORMATION PRESERVING`` and the
       label ``BARC RATE CONTROL``, and images with truncated samples, which only
       rate control produces, show the label right.
   * - ``TARGET_NAME``
     - PDS3 label
     - The labels correct the header. For example, they name the target of a ring
       image ``J RINGS`` where the header gives ``JUPITER``.

Every other item that both labels give takes the PDS3 label's value. If the chosen label
lacks a value for an item, the other label's value is used.

Missing values
==============

A value missing from every label read is left out of ``dict`` and the subfields, and
nothing takes its place, neither None nor a placeholder. These count as missing:

- the placeholders ``UNK``, ``N/A``, ``NULL``, ``UNKNOWN``, ``NOT APPLICABLE``, ``---``,
  and an empty string, compared in any case and without surrounding blanks, in either
  label;
- the value -999, which the VICAR header writes for a value that it leaves unset, such
  as ``SMRAZ``;
- the time of a header whose ``SCET`` or ``ERT`` fields give the year as -32768 or 0,
  which then gives no ``IMAGE_TIME`` or ``EARTH_RECEIVED_TIME``;
- an ``ORBIT_NUMBER`` in the PDS3 label outside 0 to 35, the orbits of the Jupiter tour.

The last rule exists because the labels of GO_0003 to GO_0009 and GO_0016 give the
images taken before the tour an ``ORBIT_NUMBER`` made of two characters of the
observation ID read as a number, such as 12613 for ``E1``. The host derives no
``ORBIT_NUMBER`` from a VICAR header, so an image file read alone has none.

The missing values stay in ``label_dict`` and ``header_dict``, which hold the labels as
they were read. These rules apply to the labels of an image file; the row of an index
is given as the tables give it (see :doc:`user_guide_index`).

The dictionaries
================

Three subfields hold the metadata:

``dict``
    The merged metadata: every item of either label read, under the PDS3 name where the
    host converts it, and under its own name otherwise, without the values that count
    as missing. A time from the PDS3 label is the text that the label writes, such as
    ``1996-06-03T17:05:38.015Z``, and a time from the VICAR header is written in the
    same form, as described above. ``CUT_OUT_WINDOW`` and ``TRUTH_WINDOW``, which the
    PDS3 label writes as sets, are lists in the order the label writes them. A header
    keyword that occurs more than once has the value of its first occurrence. The extra
    keys that the PDS3 parser adds beside a keyword, such as ``IMAGE_TIME_fmt``, are
    included.

``label_dict``
    The PDS3 label as its parser gives it, as a dictionary, present only when the label
    was read, except that each time is a string, the text that the label writes, such
    as ``1996-06-03T17:05:38.015Z``, and that a keyword whose value is None, such as
    ``END``, is left out. It includes the extra keys that the parser adds
    beside a time: ``IMAGE_TIME_fmt``, the time as the parser formats it, without the
    final ``Z``, ``IMAGE_TIME_day``, the days since January 1, 2000, and
    ``IMAGE_TIME_sec``, the seconds since the start of that day. The
    ``IMAGE_TIME_source`` keys, the text of each value, are included only if
    ``pds3_options`` asks for them with ``sources=True`` (see
    :doc:`user_guide_files`).

``header_dict``
    The VICAR header as the VICAR reader gives it, as a dictionary, present only when
    the image file was read, without a keyword whose value is None. A keyword that
    occurs more than once is keyed by its name and its occurrence, counted from 0, such
    as ``('TASK', 1)``. When the host reads the image array, the reader replaces the
    header's ``HOST`` and ``BHOST`` with those of the machine that reads the file; an
    astrometry read of the image file gives them as the file writes them.

Subfields
=========

Besides ``dict``, ``label_dict``, ``header_dict``, and ``data``, a Snapshot read from a
file has these subfields:

.. list-table::
   :header-rows: 1

   * - Subfield
     - Contents
   * - ``host``, ``instrument``
     - ``"Galileo"`` and ``"SSI"``.
   * - ``filter``, ``label_target``, ``observation_id``,
       ``spacecraft_clock_start_count``, ``spacecraft_clock_stop_count``
     - ``FILTER_NAME``, ``TARGET_NAME``, ``OBSERVATION_ID``,
       ``SPACECRAFT_CLOCK_START_COUNT``, and ``SPACECRAFT_CLOCK_STOP_COUNT`` from
       ``dict``, each present only if ``dict`` has the item.
   * - ``exposure_start_sclk``, ``exposure_midtime_sclk``, ``exposure_end_sclk``
     - The spacecraft clock at the observation's start, middle, and end, described below.
   * - ``time_from_sclk``
     - True if no label read gives ``IMAGE_TIME``, so that the time comes from the
       spacecraft clock count (see :doc:`user_guide_geometry`).
   * - ``window``, ``full_fov``
     - The cutout window and the ``full_fov`` option (see
       :doc:`user_guide_products`).
   * - ``spice_kernels``
     - The SPICE kernels of the observation, described below.
   * - ``spice_frame_name``, ``spice_frame_id``, ``spice_to_frame``
     - The SPICE frame of the scan platform, ``GLL_SCAN_PLATFORM`` (-77001), and the
       rotation from it to the camera frame, which is the identity (see
       :doc:`user_guide_geometry`).
   * - ``ck_object_id``, ``ck_sclk_id``, ``spice_frame_is_frozen``
     - -77001, -77, and False (see :doc:`user_guide_geometry`).
   * - ``filepath``, ``basename``, ``image_url``, ``image_abspath``, ``label_url``,
       ``label_abspath``
     - The image file and the PDS3 label (see :doc:`user_guide_files`).

``spice_kernels`` lists the basenames of the furnished SPICE kernels that apply to the
observation, among those that the host loaded from the SPICE database (see
:doc:`user_guide_setup`): those that cover its time, those of the spacecraft and its camera, and those of the target of the
mission phase, or of every planet with ``return_all_planets=True`` (see
:doc:`user_guide_files`). With a ``frame`` override, no C kernel is listed, because the
pointing does not come from one.

The spacecraft clock counts
===========================

``spacecraft_clock_start_count`` is the count of the spacecraft clock that names the
frame in which the image was read out. It is written as the PDS3 label writes it,
``RRRRRRRR.MM``, such as ``03496321.00``: eight digits of the RIM count and two of its
mod-91 field. The image's file name repeats the count, as in ``C0349632100R``. From the
VICAR header, the count is ``RIM`` and ``MOD91`` written in the same form; the header
also gives the finer fields, ``MOD10`` and ``MOD8``, which keep their own names in
``dict``.

The supplemental index writes the count in the form ``RRRRRRRR:MM:S:T``, with the
mod-10 and mod-8 fields as well, but the merged row of an index keeps the index's form
(see :doc:`user_guide_index`).

``spacecraft_clock_stop_count`` is the count at the end of the exposure, from
``SPACECRAFT_CLOCK_STOP_COUNT``, in the form of the source that gives it: ``RRRRRRRR.MM``
in a PDS3 label, and ``RRRRRRRR:MM:S:T`` in the supplement of an index. The VICAR
header does not give it, so an image file read alone has no such subfield.

The spacecraft clock of the exposure
====================================

``exposure_start_sclk``, ``exposure_midtime_sclk``, and ``exposure_end_sclk`` are the
spacecraft clock at the observation's start, middle, and end, at its times as built, from
its :attr:`~oops.Observation.time` and :attr:`~oops.Observation.midtime`, after any
``cadence`` or ``timeshift`` override. For the Snapshot of an image these are the start,
the middle, and the end of its one exposure. Each is the text that cspyce's ``sce2s``
gives for that time in seconds TDB with the Galileo spacecraft clock, -77, unchanged and
with its partition, such as ``1/03497521:54:6:4``. These three, not the label's counts,
mark the exposure. The label's counts do not necessarily mark it, because
``SPACECRAFT_CLOCK_START_COUNT`` names the frame in which the image was read out, not the
opening of the shutter.

A subfield is absent when the clock kernel does not cover its time, that is, when the
time falls outside every partition of the clock, and each of the three is decided on its
own. If no clock kernel is furnished, building the observation raises SPICE's
``KERNELVARNOTFOUND`` error: a :exc:`KeyError` under cspyce's default error action, or a
:exc:`RuntimeError` under its ``RUNTIME`` action. An observation from an index row has
the same three subfields, for its own exposure (see :doc:`user_guide_index`). These
subfields are optional for a caller: the host of a mission without a spacecraft clock
gives none of them.
