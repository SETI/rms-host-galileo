=============================
Time, Pointing, and Targets
=============================

Time
====

``IMAGE_TIME`` is the middle of the exposure, in UTC. The exposure lasts
``EXPOSURE_DURATION``, which the labels give in milliseconds, and the Snapshot's default
cadence covers exactly that interval, centered on ``IMAGE_TIME``. Where both labels give
the time, the PDS3 label's value is used (see :doc:`user_guide_metadata`). An exposure
of zero gives a Snapshot whose exposure is zero.

Some calibration frames of GO_0002 and GO_0003 have no time. Their label writes
``IMAGE_TIME = UNK``, and their header writes either -32768 as the year (48 frames, all
in GO_0002) or 0 for all six time fields (29 frames, 22 in GO_0002 and 7 in GO_0003).
When no label read gives ``IMAGE_TIME``, or an index row gives it as a placeholder such
as ``UNK``, the exposure starts at the time that
:meth:`~host_galileo.oops.ssi.GalileoSSI.tstart_from_sclk` derives from the spacecraft
clock count, and the ``time_from_sclk`` subfield is True.

The start time from the clock count
===================================

:meth:`~host_galileo.oops.ssi.GalileoSSI.tstart_from_sclk` takes a PDS3 label as a
dictionary, or a merged index row, and returns the start of the exposure in seconds
TDB:

.. code-block:: python

   from host_galileo import GalileoSSI

   tstart = GalileoSSI.tstart_from_sclk({'SPACECRAFT_CLOCK_START_COUNT': '03496321.00',
                                         'FRAME_DURATION': 8.667})

It needs ``SPACECRAFT_CLOCK_START_COUNT``, in the label's form ``RRRRRRRR.MM`` or the
supplement's form ``RRRRRRRR:MM:S:T``, and ``FRAME_DURATION`` in seconds. It also reads
``EXPOSURE_TYPE``, which is taken as ``NORMAL`` if it is absent. It loads only the
leap-second and spacecraft clock kernels, on its first call, and needs no call to
:meth:`~host_galileo.oops.ssi.GalileoSSI.initialize`.

The clock count names the frame in which the image was read out. The shutter opens a
fixed delay after the start of that frame, which depends on the frame duration:

.. list-table::
   :header-rows: 1

   * - ``FRAME_DURATION``
     - Delay
   * - 2.333 s
     - 0.225 s
   * - 8.667 s
     - 1.149 s
   * - 15.167 s
     - 1.150 s
   * - 30.333 s
     - 2.817 s
   * - 60.667 s
     - 6.483 s

A frame duration within 0.05 s of one of these is taken as that one; any other raises
:exc:`~oops.host.HostFormatError`. An ``EXTENDED`` exposure taken before the flight
software of the Jupiter tour was updated opens one frame earlier, in the frame before
the one that the count names. That is any frame before GO_0017 J0/OPNAV/C0346405900R,
whose clock count is 03464059.00. The result agrees with the start that ``IMAGE_TIME``
implies to within about 1/3 s for most images.

Pointing
========

The camera frame is ``GLL_SCAN_PLATFORM``, the SPICE frame of the scan platform that
carries the camera, whose orientation comes from the Galileo C kernels. The camera frame
is that SPICE frame itself, so the ``spice_to_frame`` subfield holds the identity
rotation.

The host does not check the C kernels when it builds an observation. An image whose
pointing the kernels do not hold still gives a Snapshot, and its frame raises the SPICE
error, which names the SPICE error code, when it is first used.

A caller that has better pointing can pass it with the ``frame`` override, for example
as a :class:`~oops.frame.Cmatrix`, which is used as it is given. The spacecraft's
position comes from the SPICE ephemerides, and the ``path`` override replaces it.

Three subfields describe the pointing for a caller that works with the C kernels
directly: ``ck_object_id`` is -77001, the scan platform whose orientation the C kernels
give; ``ck_sclk_id`` is -77, the spacecraft clock of those kernels; and
``spice_frame_is_frozen`` is False, because the camera frame follows the C kernels and
is never fixed to one orientation.

Targets and light sources
=========================

The target body comes from ``TARGET_NAME``, and the ``label_target`` subfield keeps the
name as the labels give it. A few names are not names of a body that OOPS knows, so the
host replaces them:

.. list-table::
   :header-rows: 1

   * - ``TARGET_NAME``
     - Target
   * - ``BLACK_SKY``, ``BLACK SKY``, ``NON_SCIENCE``, ``NON SCIENCE``, and ``STAR``
     - ``NONE``
   * - ``J RINGS``
     - ``JUPITER_RING_PLANE``
   * - ``HD151288``
     - ``HD 151288``, a star, as described below

Any other name is the target as it is, whether or not OOPS knows it. An image whose
labels give no target name has no target.

An image of a star has no target body, so its target is ``NONE``, and the star is its
light source, taken from the star catalog of OOPS. The stars are ``HD 151288``,
``PLEIADES``, ``SIRIUS``, and any name of three letters, an underscore, and three more
letters, such as ``BET_ARI``, ``DEL_PSC``, ``GAM_ORI``, or ``TAU_CET``. The catalog
lacks HD 151288, so the host adds it when it initializes. Every other image is lit by
the Sun. The ``target`` and ``lightsource`` overrides replace what the host chooses.
