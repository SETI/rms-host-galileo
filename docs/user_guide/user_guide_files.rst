=====================
Reading an Image File
=====================

:meth:`~host_galileo.oops.ssi.GalileoSSI.from_file` makes one
:class:`~oops.observation.Snapshot` from one SSI image. It accepts either file of the
product, the VICAR image file or its PDS3 label:

.. code-block:: python

   from host_galileo import GalileoSSI

   snapshot = GalileoSSI.from_file('GO_0017/G1/GANYMEDE/C0349632100R.IMG')
   snapshot = GalileoSSI.from_file('GO_0017/G1/GANYMEDE/C0349632100R.LBL')

What is read
============

A path whose name ends in ``.lbl``, in any case, is read as a PDS3 label. Any other
path is read as a VICAR image file. What the host reads depends on the file it is given
and on the ``astrometry`` option. An astrometry read is for work that needs only the
image's time and geometry, so it leaves the image array unread.

.. list-table::
   :header-rows: 1

   * - Input
     - Normal read
     - With ``astrometry=True``
   * - VICAR image file
     - The image file alone: its header and its array.
     - The image file's header alone.
   * - PDS3 label
     - The label, and the whole image file beside it.
     - The label alone. The image file need not exist.

One read of the image file gives both its header and its array. The metadata come from
whatever was read, as :doc:`user_guide_metadata` describes, and the ``data`` subfield
holds the array except in an astrometry read.

The array always comes from the image file, laid out as its VICAR header describes. The
host does not use the record number in the label's ``^IMAGE`` pointer, because some
labels give it wrongly: a label may put the image one record early, or describe a
layout that its image file does not have.

The method also accepts a file that has already been read. A
:class:`~pdsparser.Pds3Label` is taken as the label. One parsed without
``sources=True`` is parsed again from its text with that option, for the text of its
times. A :class:`~vicar.VicarLabel`, the
header of an image file, is taken as the image file, which the host reads again for its
array unless the read is for astrometry. A :class:`~vicar.VicarImage`, a whole image
file, is used as it is, without reading the file again.

Finding the image file
======================

Given a PDS3 label, the host reads the image file that the label's ``^IMAGE`` pointer
names, in the label's directory. It tries the name as the pointer writes it, and then
with its name and its extension in upper case and in lower case, so the file is found in
any of these cases. An astrometry read of a label does not look for the image file, and
its file subfields name the file as the pointer writes it.

The file subfields name the image file, also when the input is the label:

``filepath`` and ``basename``
    The path of the image file and its name.

``image_url``
    The absolute path or URL of the image file.

``image_abspath``
    The path of the image file on the local disk: the file itself if it is local, or
    the copy that the read downloaded into the local cache if it is remote. It is present
    whenever the read opened the image file, which an astrometry read of a label does
    not.

``label_url`` and ``label_abspath``
    The absolute path or URL of the PDS3 label and its path on the local disk, present
    only when the input is the label.

Options
=======

These options are particular to the Galileo host:

``full_fov``
    False, the default, trims the array and the field of view to the cutout window.
    True keeps the whole array and field of view of the telemetry format (see
    :doc:`user_guide_products`).

``return_all_planets``
    Changes only the ``spice_kernels`` subfield (see :doc:`user_guide_metadata`). By
    default it lists the kernels of the target of the mission phase in which the image
    was taken: Venus, the Earth and the Moon, Gaspra, Ida, or Jupiter and its moons,
    and none in the week of July 1994 when comet Shoemaker-Levy 9 struck Jupiter. True
    lists those of all eight planets from Mercury to Neptune, with the moons of the
    planets from the Earth outward.

``pds3_options``
    Options for the PDS3 label parser. The host parses every label with the parser's
    strict method unless these options give another. An SSI label parses with the strict
    method as it is written, while the fast method misreads the ``STAR_WINDOW`` values
    of some labels. The host always parses a label with
    ``sources=True``, because it gives each time as the text that the label writes,
    but the ``_source`` keys that this option adds appear in the metadata only if
    these options give ``sources=True``, as those that OOPS passes do.

    Two cases are not supported. A set or sequence of times written with spaces
    instead of commas, which only the loose method accepts, makes the read fail.
    And a :class:`~pdsparser.Pds3Label` given without its source text is parsed
    again with these options, so one parsed with other options, such as
    ``first_suffix=False`` for a label that repeats a time keyword, can fail too.

``select``
    Chooses among the observations of the file, which holds one. None, the default, 0,
    and -1 return that observation, and a slice returns a tuple of it.

``astrometry``
    True for an astrometry read, as described above.

The standard OOPS overrides, ``target``, ``lightsource``, ``path``, ``frame``,
``cadence``, ``fov``, ``calibrations``, ``timeshift``, ``navigation``, ``tracker``, and
``parallel``, replace what the host would otherwise build. They are listed with
:meth:`~host_galileo.oops.ssi.GalileoSSI.from_file`. A ``frame`` override, such as a
:class:`~oops.frame.Cmatrix`, is used as it is given. A ``fov`` override replaces the
field of view, but the array is still trimmed to the cutout window unless ``full_fov``
is True.

To start from a pointing offset in pixels, *(du, dv)*, convert it to angles with the
field of view and pass it as ``navigation``:

.. code-block:: python

   from host_galileo import GalileoSSI

   path = 'GO_0017/G1/GANYMEDE/C0349632100R.LBL'
   (du, dv) = (3.5, -2.0)      # the offset in pixels

   obs = GalileoSSI.from_file(path)
   obs = GalileoSSI.from_file(path, navigation=obs.fov.offset_angles_from_duv((du, dv)))

Any other keyword raises :exc:`TypeError`, so that a misspelled argument is not
silently ignored.

Reading a file through oops.Host
================================

:meth:`oops.host.Host.from_file` recognizes an SSI image from its PDS3 label, whose
``SPACECRAFT_NAME`` begins with ``GALILEO`` and whose ``INSTRUMENT_NAME`` begins with
``SOLID``, or from its VICAR header, whose ``MISSION`` is ``GALILEO`` and whose
``SENSOR`` is ``SSI``. It passes the file, with every other argument, to
:meth:`~host_galileo.oops.ssi.GalileoSSI.from_file`. A label is passed as its path, and
the host parses it itself, with the strict method unless ``pds3_options`` gives
another. An image file is passed as the
content that OOPS read to recognize it, the whole image or, in an astrometry read, its
header, so the file is not read twice. The two calls give the same Snapshot.
