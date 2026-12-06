==================
Supported Products
==================

Instrument
==========

The Solid State Imaging (SSI) camera of Galileo has a CCD of 800 by 800 pixels, a wheel
of eight filters (``CLEAR``, ``GREEN``, ``RED``, ``VIOLET``, ``IR-7270``, ``IR-7560``,
``IR-8890``, and ``IR-9680``), four gain states, and five frame durations, from
2.333 s to 60.667 s. The host reads the SSI images of the PDS3 volumes GO_0002 to
GO_0023. They cover the cruise to Jupiter, with its flybys of Venus, the Earth, and the
asteroids Gaspra and Ida, and the orbital tour of the Jupiter system. The images taken
before the tour are in GO_0002 to GO_0016, and those of the tour in GO_0017 to GO_0023.

Products
========

Each SSI product is a VICAR image file, such as ``C0349632100R.IMG``, with a detached
PDS3 label beside it, such as ``C0349632100R.LBL``. The file name holds the image's
spacecraft clock count, here 03496321.00 (see :doc:`user_guide_metadata`). The VICAR
file holds a header of its own, so a product carries two labels.
:doc:`user_guide_metadata` describes how the host combines them.

Every image becomes an OOPS :class:`~oops.observation.Snapshot`, with the image's lines
and samples as its *v* and *u* axes. An image read from its file holds the image array
in its ``data`` subfield, cut to the size of its telemetry format and, by default,
trimmed to its cutout window, as described below. An astrometry read leaves the array
unread, and a row of an index has no ``data`` (see :doc:`user_guide_index`).

Telemetry formats and fields of view
====================================

The telemetry format of an image, its ``TELEMETRY_FORMAT_ID``, decides its field of
view. In the summed formats, ``AI8`` and ``HIS``, each pixel of the image sums a block
of 2 by 2 pixels of the CCD. A summed image is therefore 400 by 400 pixels, and so is
its field of view, whose pixels are twice as wide as the CCD's. Its image file still
holds an array of 800 by 800 pixels, of which the image fills the first 400 lines and
the first 400 samples, and the host gives only that part.

Every other format that the host knows gives the full field of view of 800 by 800
pixels: ``FULL``, ``HCA``, ``HCJ``, ``HCM``, ``HIM``, ``HMA``, ``IM4``, ``IM8``,
``XCM``, and ``NONE``. An image in any other format cannot be read (see
:doc:`user_guide_errors`).

The field of view models the barrel distortion of the camera's optics with the
coefficient that the SSI instrument kernel gives. Its scale is the kernel's pixel size
divided by its focal length, about 10.15 microradians per pixel, and the optic axis
falls on the pixel that the kernel names as the center of the field of view.

The cutout window
=================

Many SSI images hold data only inside a cutout window. ``CUT_OUT_WINDOW`` gives it as
four numbers: the first line, the first sample, the number of lines, and the number of
samples, counting lines and samples from one. By default the host trims the array to
that window, and the field of view becomes the matching part of the format's field of
view, so that its first pixel is the first pixel of the window. With ``full_fov=True``,
the host gives the whole array and field of view of the format instead. The window of a
summed image counts summed pixels.

Either way, the ``window`` subfield gives the window as zero-based limits
``[l0, s0, l1, s1]``: lines ``l0`` up to but not including ``l1``, and samples ``s0`` up
to but not including ``s1``, so that ``data[l0:l1, s0:s1]`` of the whole image is the
window. For example, the window ``2, 1, 399, 392`` of the summed image C0349632100R
becomes ``[1, 0, 400, 392]``, and its trimmed image has 399 lines and 392 samples.

Some labels give a cutout window that runs past the format's field of view, such as
``1, 1, 800, 800`` for a summed image. The host clips the window to the format's field
of view, 400 by 400 pixels for a summed format and 800 by 800 for any other, before it
trims the array and the field of view, so that the two always have the same size. The
``window`` subfield gives the clipped window, while ``CUT_OUT_WINDOW`` in the metadata
keeps the numbers that the label gives. A summed image with the window
``1, 1, 800, 800`` thus gives its whole image of 400 by 400 pixels, and its ``window``
is ``[0, 0, 400, 400]``. A window that lies wholly outside the format's field of view
leaves no image, and the read raises an error.

An image without a cutout window has a ``window`` that covers the whole image,
``[0, 0, 800, 800]``, or ``[0, 0, 400, 400]`` in a summed format. That is the case when
no label read gives ``CUT_OUT_WINDOW``, and when an index row gives it as
``-1, -1, -1, -1``. The ``full_fov`` subfield holds the value of the option.

Calibration
===========

The host attaches no calibration, so the ``calibrations`` of every observation is an
empty list. The ``calibrations`` override supplies one.
