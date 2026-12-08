=====
Setup
=====

Installation
============

The package needs Python 3.11 or later and installs from PyPI:

.. code-block:: sh

   pip install rms-host-galileo

It brings in OOPS (``rms-oops``) and the readers that the host uses for PDS3 labels,
VICAR files, and PDS3 index tables.

SPICE kernels
=============

The geometry of every image comes from the Galileo SPICE kernels. The host reads them
through ``spicedb``, which is distributed with OOPS and finds them with two environment
variables:

``SPICE_PATH``
    The directory that holds the kernels, as a local path or a URL. If it is not set,
    ``$OOPS_RESOURCES/SPICE`` is used.

``SPICE_SQLITE_DB_NAME``
    The SQLite database that lists the kernels. If it is not set, ``SPICE.db`` in the
    ``SPICE_PATH`` directory is used.

The kernels and the database are the ones that OOPS itself uses. The
`rms-oops README <https://github.com/SETI/rms-oops#environment-variables>`_ describes
these variables and the ``SPICE`` directory of ``$OOPS_RESOURCES`` that holds them.

The host chooses all of its kernels from the database, for the whole mission, from the
launch on 1989 October 18 to 2003 September 21:

- the latest leap-second kernel;
- the ephemerides of the planets and their moons;
- the spacecraft clock kernel, the frame kernel, and the SSI instrument kernel;
- the spacecraft's ephemerides, from the kernels that the database names ``GAL-SPK``;
- the C kernels of the scan platform, which carries the camera: those named ``GAL-CK``,
  reconstructed from telemetry, and those named ``GAL-CK-PREDICTED``, made in advance
  from the planned pointing.

Where two of the spacecraft's ephemeris kernels cover the same time, the host uses the
one that the database gives the higher load priority, or the later release of two with
the same priority. The reconstructed C kernels give the pointing wherever they cover
the time of an image, and the predicted ones give it elsewhere. If the database lacks
these kernels for part of the mission, images of that period have no spacecraft
position or no pointing. Importing the package loads no kernels.

Registering the host
====================

The host classes import lazily. ``import host_galileo`` gives access to
:class:`~host_galileo.oops.ssi.GalileoSSI` without importing OOPS until the class is
first used. Importing ``host_galileo.oops`` registers the host with
:class:`~oops.host.Host`, so that :meth:`oops.host.Host.from_file` recognizes an SSI
image:

.. code-block:: python

   import oops
   import host_galileo.oops

   obs = oops.Host.from_file('GO_0017/G1/GANYMEDE/C0349632100R.LBL')

Initialization
==============

The first call to :meth:`~host_galileo.oops.ssi.GalileoSSI.from_file` or
:meth:`~host_galileo.oops.ssi.GalileoSSI.from_index` defines the bodies of the solar
system in OOPS, loads the kernels, and defines the camera's fields of view. To change
how that is done, call :meth:`~host_galileo.oops.ssi.GalileoSSI.initialize` before
opening the first image. It takes three keyword arguments:

``planets``
    The planets to define, each with its moons: one planet number, from 1 for Mercury
    to 9 for Pluto, or a sequence of them. None, the default, and 0 define all nine.
    Jupiter, planet 5, is always defined, because the spacecraft's path is relative to
    it. A list without Jupiter gets it added; the list you give is not changed.

``asof``
    A date, such as ``'2010-01-01'``. Only the kernels of the database that existed
    before that date are used. If none of the kernels of one kind was released by that
    date, those kernels are chosen as if no date were given. The reconstructed and the
    predicted C kernels count as two kinds.

``irregulars``
    True, the default, to define the irregular moons of the giant planets; False to
    leave them out.

This call leaves out the irregular moons:

.. code-block:: python

   from host_galileo import GalileoSSI

   GalileoSSI.initialize(irregulars=False)

Later calls to :meth:`~host_galileo.oops.ssi.GalileoSSI.initialize` have no effect.
The first call also checks that the instrument kernel describes an image of 800 by 800
pixels, and raises :exc:`~oops.host.HostError` if it does not.

:meth:`~host_galileo.oops.ssi.GalileoSSI.tstart_from_sclk` needs none of this. It loads
only the leap-second and spacecraft clock kernels, the first time it is called (see
:doc:`user_guide_geometry`).

Image files and indexes
=======================

Each image file, PDS3 label, or index is passed by its path or URL, so no environment
variable is needed to find it. A remote file is retrieved and cached when it is read.
