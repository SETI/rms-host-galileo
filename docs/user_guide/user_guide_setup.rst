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
The Ring-Moon Systems Node publishes these resources, the kernels and ``SPICE.db``
included, at ``https://storage.googleapis.com/rms-node-oops-resources``, a URL that
``OOPS_RESOURCES`` can name directly.

The host loads its kernels in two ways. From the database, it chooses the ephemerides
of the planets and their moons for the whole mission, from the launch on 1989 October
18 to 2003 September 21, together with the instrument, frame, and clock kernels of the
spacecraft and its camera. It also reads a fixed set of files by their paths in the
``SPICE_PATH`` directory, whether or not the database lists them:

- the leap-second kernel ``General/LSK/naif0012.tls``;
- the spacecraft clock kernel ``Galileo/SCLK/mk00062a.tsc``;
- the SSI instrument kernel ``Galileo/IK/gll36001.ti`` and the frame kernel
  ``Galileo/FK/gll_v0.tf``;
- the planetary ephemerides ``de421.bsp`` and ``de432s.bsp`` and the spacecraft's
  ephemerides, in ``Galileo/SPK``;
- the C kernels of the scan platform, which carries the camera, in ``Galileo/CK``.

The fixed set is loaded after the kernels chosen from the database, so where a kernel of
each covers the same body at the same time, SPICE uses the one from the fixed set.
Importing the package loads no kernels.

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
    before that date are used. The fixed set described above is loaded whatever the
    date.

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

Each image file, PDS3 label, or index is passed by its path or URL, so the archive
itself is found without an environment variable. A remote file is retrieved and cached
when it is read.
