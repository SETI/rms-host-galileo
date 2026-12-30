======
Errors
======

The host reports each kind of failure with one exception class. The classes come from
OOPS, so code that reads images from several missions can catch them the same way.
:exc:`~oops.host.PdsHostError` and :exc:`~oops.host.VicarHostError` are kinds of
:exc:`~oops.host.HostFormatError`, so catching :exc:`~oops.host.HostFormatError`
catches all three.

Reading an image file
=====================

:meth:`~host_galileo.oops.ssi.GalileoSSI.from_file` raises:

:exc:`~oops.host.PdsHostError`
    The PDS3 label uses invalid PDS3 syntax, or the label has no ``^IMAGE`` pointer. The
    message names the label.

:exc:`~oops.host.VicarHostError`
    The image file is not a valid VICAR file, which is also the error for any other
    file whose name does not end in ``.lbl``; the image file is shorter than its header
    says; or its array has more than one band. The message names the file.

:exc:`~oops.host.HostFormatError`
    The array does not have the lines and samples that the label's ``IMAGE`` object
    gives, or the metadata cannot be used: no label read gives the exposure duration,
    the telemetry format, or a time, which is ``IMAGE_TIME`` or else the spacecraft
    clock count and the frame duration; the telemetry format is not one of SSI's;
    the time must come from the clock count and the frame duration is not one of
    SSI's; or the cutout window lies wholly outside the field of view of its telemetry
    format. The message names the label, or the image file if no label was read, except
    for a cutout window, whose message names the image by its ``IMAGE_ID``.

:exc:`~oops.host.WrongHostError`
    The label or the VICAR file, given as a path or as its parsed content, is not that
    of a Galileo SSI image. The message names the file.

:exc:`FileNotFoundError`
    The file does not exist, or the image file that a PDS3 label names does not exist,
    in a read that needs it.

:exc:`OSError`
    A file exists but cannot be read, as when access to it is denied.

:exc:`~oops.OopsIndexError`
    ``select`` is an index other than 0 or -1.

:exc:`~oops.OopsValueError`
    ``select`` is a name, which the one observation of an image does not have;
    ``pds3_options`` holds an option that the parser does not accept; or the parser
    cannot convert a value in the label.

:exc:`KeyError`
    No spacecraft clock kernel is furnished, so that the clock readings of the
    observation cannot be found (see :doc:`user_guide_metadata`). Under cspyce's
    ``RUNTIME`` error action this error is a :exc:`RuntimeError` instead.

:exc:`TypeError`
    A keyword argument is not one that the method accepts.

Missing pointing raises no error here: the Snapshot's frame raises the SPICE error when
it is used (see :doc:`user_guide_geometry`).

:meth:`oops.host.Host.from_file` reads the file itself to find the host that it belongs
to, so a file that it cannot read, or that no registered host recognizes, raises the
error that :meth:`oops.host.Host.from_file` documents. Once it has passed the file to
the Galileo host, the errors are those above.

Reading a PDS3 index
====================

:meth:`~host_galileo.oops.ssi.GalileoSSI.from_index` raises these when it is called:

:exc:`~oops.host.HostIndexError`
    ``supplement`` is None; the index's file name holds no ``_index`` from which to
    find the supplement; or a label does not describe a table.

:exc:`~oops.host.PdsHostError`
    The PDS3 label of the index or of the supplement cannot be parsed.

:exc:`FileNotFoundError`
    The PDS3 label of the index or of the supplement does not exist.

:exc:`~oops.host.WrongHostError`
    The file is not a Galileo SSI index.

:exc:`~oops.OopsValueError`
    ``pds3_options`` holds an option that the parser does not accept, or the parser
    cannot convert a value in a label.

:exc:`TypeError`
    A keyword argument is not one that the method accepts.

The iteration raises these when it reaches the row concerned, after the Snapshots of
the rows before it, and ends there:

:exc:`~oops.host.HostIndexError`
    The index row and the supplement row in the same position give different files; the
    supplement ends before the index; the supplement has rows left over after the last
    row of the index; or a table file holds a different number of rows than its label
    says.

:exc:`~oops.host.HostFormatError`
    The time of a row must come from the spacecraft clock count, and its
    ``FRAME_DURATION`` is not one of the SSI frame durations.

:exc:`KeyError`
    A row's ``TELEMETRY_FORMAT_ID`` is not one of SSI's, or the row lacks a column that
    the Snapshot needs or a column that ``filter`` names, or no spacecraft clock kernel is
    furnished. Under cspyce's ``RUNTIME`` error action the missing clock kernel is a
    :exc:`RuntimeError` instead.

:exc:`FileNotFoundError`
    A table file does not exist, which the iteration finds when it starts.

The rows are given as the tables give them, so a value that the Snapshot cannot use
raises the error of the code that reads it. Missing pointing never stops the iteration:
the Snapshot of a row without pointing raises the SPICE error only when its frame is
used.

Computing the start time
========================

:meth:`~host_galileo.oops.ssi.GalileoSSI.tstart_from_sclk` raises:

:exc:`KeyError`
    ``SPACECRAFT_CLOCK_START_COUNT`` or ``FRAME_DURATION`` is missing.

:exc:`~oops.host.HostFormatError`
    ``FRAME_DURATION`` is not within 0.05 s of one of the SSI frame durations.

:exc:`~oops.OopsValueError`
    The clock count has more than four fields, or a field that is not an unsigned
    integer. The message names the count.
