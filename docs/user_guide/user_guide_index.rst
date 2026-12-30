====================
Reading a PDS3 Index
====================

:meth:`~host_galileo.oops.ssi.GalileoSSI.from_index` makes one
:class:`~oops.observation.Snapshot` for each row of a PDS3 index. It reads only the
index tables and leaves the images unopened, which makes it much faster than opening a
volume's images one at a time.

It returns an iterator, which gives the Snapshots row by row, in the order of the index.
The call itself checks the arguments and reads the PDS3 labels of the index and its
supplement, so a wrong argument or a label that cannot be read raises an error at once.
The rows are read as the iteration proceeds, 100 at a time, and each row's Snapshot is
built when the iteration reaches that row. An error in a row is raised when the
iteration reaches it, after the rows before it have been given, and the iteration ends
there. A caller that needs ``len()`` or indexing passes the iterator to ``list()``:

.. code-block:: python

   from host_galileo import GalileoSSI

   index = 'metadata/GO_0xxx/GO_0017/GO_0017_index.lbl'
   for snapshot in GalileoSSI.from_index(index):
       print(snapshot.basename, snapshot.time)

   snapshots = list(GalileoSSI.from_index(index))

The index and its supplement
============================

The metadata tree of the Ring-Moon Systems Node has, for each SSI volume, a
PDS3 index, such as ``GO_0017_index.lbl``, with one row per image, and a supplemental
index, ``GO_0017_supplemental_index.lbl``, whose rows give further values for the same
images. A cumulative index, GO_0999, lists the images of every volume in the same way.
:meth:`~host_galileo.oops.ssi.GalileoSSI.from_index` reads such a metadata index and its
supplement, and it needs both: the telemetry format and the cutout window are only in
the supplement.

The ``supplement`` argument chooses the supplemental index:

- By default, the host reads the file beside the index whose name has
  ``_supplemental_index`` in place of ``_index``, in upper or lower case. That file must
  exist, and an index whose file name lacks ``_index`` raises
  :exc:`~oops.host.HostIndexError`.
- A path or URL reads that file instead, from whatever directory it names.
- None raises :exc:`~oops.host.HostIndexError`, unless ``row_dicts`` is given.

Every SSI index lists its images in the same order as its supplement, so each index row
is paired with the supplement row in the same position. The two rows must give the same
file in their ``VOLUME_ID`` and ``FILE_SPECIFICATION_NAME``, compared without regard to
case or to the extension of the file name. No other column of the two rows is compared,
because the two tables write ``SPACECRAFT_CLOCK_START_COUNT`` in different forms:
``03496321.00`` in the index and ``03496321:00:0:0`` in the supplement. Where both
tables give a column, the merged row has the index's value, so the merged row has the
index's form of the start clock count, ``RRRRRRRR.MM``, and the supplement's form of the
stop clock count, ``RRRRRRRR:MM:S:T``, which only the supplement gives. The index's form
leaves out the mod-10 and mod-8 fields, which are zero in every start count of the
archive's supplements.

The host raises :exc:`~oops.host.HostIndexError`, naming both tables, at the first row
whose two files differ, and also when the supplement ends before the index or has rows
left over after the last row of the index.

Other arguments
===============

``label``
    The index's PDS3 label, if it has already been parsed.

``row_dicts``
    The rows themselves, one dictionary per row, each already merged with its
    supplement row, as a list or any other iterable. The host then reads neither table,
    and ``label`` and ``supplement`` are ignored. Each row is used as
    given, so its clock counts have whatever form the caller wrote.

``filter``
    A dictionary of column names and the values to keep. A row is kept when each column
    equals its value, is one of a set, list, or tuple of values, or falls in a range
    given as a tuple of two values, bounds included. The columns are those of the merged
    row, so a column of either table can be named, as in
    ``filter={'FILTER_NAME': 'VIOLET'}``.

``pds3_options``
    Options for the PDS3 label parser. The index's label is parsed with all of them, and
    the supplement's label with the method alone. The tables' labels are parsed as they
    are written, with the strict method unless the options give another.

``full_fov``, ``return_all_planets``, ``select``, and the standard overrides
    The same as for :meth:`~host_galileo.oops.ssi.GalileoSSI.from_file`, applied to
    every row. A ``fov`` override replaces the field of view that each row's telemetry
    format and cutout window would give.

Any other keyword raises :exc:`TypeError`, so that a misspelled argument is not silently
ignored.

What one row gives
==================

Each row gives a :class:`~oops.observation.Snapshot` without ``data``, built from the
row's values as the tables give them, with no check:

- The exposure lasts ``EXPOSURE_DURATION`` and is centered on ``IMAGE_TIME``. Where
  ``IMAGE_TIME`` is a placeholder such as ``UNK``, the exposure starts at the time that
  the spacecraft clock count gives (see :doc:`user_guide_geometry`). A row whose
  exposure is zero gives a Snapshot whose exposure is zero.
- The field of view is that of ``TELEMETRY_FORMAT_ID``, trimmed to ``CUT_OUT_WINDOW``
  unless ``full_fov`` is True, after the window is clipped to the format's field of
  view as for an image. A ``CUT_OUT_WINDOW`` of ``-1, -1, -1, -1`` means that the
  image has no cutout window (see :doc:`user_guide_products`).
- The target comes from ``TARGET_NAME`` as for an image (see
  :doc:`user_guide_geometry`).
- The pointing comes from the C kernels and the position from the SPICE ephemerides,
  and the ``frame`` and ``path`` overrides replace them. As for an image, a row whose
  pointing the C kernels do not hold still gives a Snapshot, and its frame raises the
  SPICE error when it is used, so one image without pointing does not stop the rest of
  the index.
- There is no calibration, unless the ``calibrations`` override gives one.

Its subfields are:

``dict``
    The merged row exactly as the tables give it, null values included, with the
    ``_mask`` entry that the table reader gives beside each column, which is True where
    the value is a declared null or could not be read.

``filepath`` and ``basename``
    The row's ``VOLUME_ID`` and ``FILE_SPECIFICATION_NAME`` joined by a slash, as the
    index gives them, such as ``GO_0017/G1/GANYMEDE/C0349632100R.LBL``, and the last
    part of that path. It is the path of the product's label, relative to the directory
    of the volumes; a caller that wants a file joins it with its own copy or URL of that
    directory. Reading an index opens no image or label file, so a row has
    no ``image_url``, ``image_abspath``, ``label_url``, or ``label_abspath``, and no
    ``label_dict`` or ``header_dict``.

``filter``, ``label_target``, ``observation_id``, and ``spacecraft_clock_start_count``
    The row's ``FILTER_NAME``, ``TARGET_NAME``, ``OBSERVATION_ID``, and
    ``SPACECRAFT_CLOCK_START_COUNT``, as the tables give them. The clock count has the
    index's form.

``spacecraft_clock_stop_count``
    The row's ``SPACECRAFT_CLOCK_STOP_COUNT``, as the supplement gives it, in the form
    ``RRRRRRRR:MM:S:T``.

``exposure_start_sclk``, ``exposure_midtime_sclk``, and ``exposure_end_sclk``
    The spacecraft clock at the start, the middle, and the end of the row's own
    exposure, as for a file (see :doc:`user_guide_metadata`).

``host``, ``instrument``, ``time_from_sclk``, ``window``, and ``full_fov``
    The same as for an image (see :doc:`user_guide_metadata`). ``time_from_sclk`` is
    True where the row's ``IMAGE_TIME`` is a placeholder.

``spice_kernels``, ``spice_frame_name``, ``spice_frame_id``, and ``spice_to_frame``
    The same as for an image (see :doc:`user_guide_metadata`).

``ck_object_id``, ``ck_sclk_id``, and ``spice_frame_is_frozen``
    The same as for an image (see :doc:`user_guide_geometry`).

Reading an index through oops.Host
==================================

:meth:`oops.host.Host.from_index` recognizes an SSI index from its label, whose
``INSTRUMENT_HOST_NAME`` begins with ``GALILEO`` and whose ``INSTRUMENT_ID`` is
``SSI``. It passes the index, with every other argument, to
:meth:`~host_galileo.oops.ssi.GalileoSSI.from_index`, which reads the index and its
supplement itself. The two calls give the same Snapshots.
