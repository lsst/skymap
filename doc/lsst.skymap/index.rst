.. py:currentmodule:: lsst.skymap

.. _lsst.skymap:

###########
lsst.skymap
###########

The skymap package provides tools for creating pixelizations of the sky to define tracts and patches for imaging data.

A sky map describes a pixelization of image data that covers most or all of the sky.
The imaging data is arranged as a sequence of overlapping rectangular "tracts".
Each tract is, in essence, a single large exposure.
However, tracts are typically too large to fit into memory, so tracts are subdivided into rectangular, possibly overlapping "patches".
The patch size is chosen to easily fit into memory.

.. _lsst.skymap-tracts-patches:

Tracts and patches
==================

Tracts contain an inner region described by a collection of vertices.
The inner regions exactly tile the portion of sky covered by the sky map.
All pixels beyond the inner region provide overlap with neighboring tracts.

Patches contain rectangular inner and outer regions.
The inner regions exactly tile the tract, and all patches in a tract have the same inner dimensions.
Each patch has a border around the inner region to provide some overlap with adjacent patches, but there is no border on patch edges that lie against tract boundaries.

Imaging data is saved as one file per patch, which the Butler identifies by the tract ID and the patch index.
`BaseSkyMap.findTract` finds the tract that contains a coordinate (an `lsst.geom.SpherePoint`), and returns its `TractInfo`.
`TractInfo.findPatch` finds the patch that contains a coordinate, and returns its `PatchInfo`.

These classes describe sky maps, tracts, and patches:

- `BaseSkyMap`: the abstract base class of sky maps.
  Each subclass acts as an iterable collection of `TractInfo`.
- `DodecaSkyMap`: tracts are arranged as the faces of a dodecahedron covering the whole sky.
- `EquatSkyMap`: tracts are arranged in a band described by a declination range.
- `DiscreteSkyMap`: tracts are placed at explicitly defined positions (for example, for deep fields).
- `RingsSkyMap`: square tracts are arranged in declination rings with polar caps.
- `~lsst.skymap.healpixSkyMap.HealpixSkyMap`: tracts are arranged as HEALPixels (requires the healpy package).
- `TractInfo`: information about a tract, including a bounding box, WCS, vertices describing the inner region, and a collection of `PatchInfo`.
- `PatchInfo`: information about a patch, including its index, and its inner and outer bounding boxes.

.. toctree linking to topics related to using the module's APIs.

.. .. toctree::
..    :maxdepth: 1

.. _lsst.skymap-contributing:

Contributing
============

``lsst.skymap`` is developed at https://github.com/lsst/skymap.
You can find Jira issues for this module under the `skymap <https://jira.lsstcorp.org/issues/?jql=project%20%3D%20DM%20AND%20component%20%3D%20skymap>`_ component.

.. If there are topics related to developing this module (rather than using it), link to this from a toctree placed here.

.. .. toctree::
..    :maxdepth: 1

.. _lsst.skymap-pyapi:

Python API reference
====================

.. automodapi:: lsst.skymap
   :no-main-docstr:
   :no-inheritance-diagram:
.. automodapi:: lsst.skymap.detail
   :noindex:
.. automodapi:: lsst.skymap.cachingSkyMap
.. automodapi:: lsst.skymap.healpixSkyMap
.. automodapi:: lsst.skymap.ringsSkyMap
