---
og:description: "Python utilities in TIGRE: noise simulation, TV denoising, image quality measures, phantoms, GPU selection, conversion of RTK geometries and version information."
myst:
  html_meta:
    description: "Python utilities in TIGRE: noise simulation, TV denoising, image quality measures, phantoms, GPU selection, conversion of RTK geometries and version information."
---

# Python utilities

```{eval-rst}
Simulation and test data
------------------------

.. autofunction:: tigre.utilities.CTnoise.add

.. autofunction:: tigre.utilities.sample_loader.load_head_phantom

Denoising
---------

.. autofunction:: tigre.utilities.im_3d_denoise.im3ddenoise

Image quality
-------------

.. autofunction:: tigre.utilities.Measure_Quality.Measure_Quality

Geometry conversion
-------------------

To make a TIGRE geometry from a geometry described another way. See
:ref:`geometries-from-other-software`.

To and from per-view vectors (source, detector centre, ``u``, ``v``; the layout of ASTRA's ``cone_vec``):

.. autofunction:: tigre.utilities.vector_geometry.from_vector_to_TIGRE

.. autofunction:: tigre.utilities.vector_geometry.from_TIGRE_to_vector

To and from the geometry of RTK, the Reconstruction Toolkit (see also :doc:`/user-guide/loading-data`).

.. autofunction:: tigre.utilities.rtk_geometry.rtk_geo_to_tigre_geo

.. autofunction:: tigre.utilities.rtk_geometry.tigre_geo_to_rtk_geo

GPUs
----

See also :doc:`/user-guide/gpus`.

.. autoclass:: tigre.utilities.gpu.GpuIds
   :no-members:

.. autofunction:: tigre.utilities.gpu.getGpuNames

.. autofunction:: tigre.utilities.gpu.getGpuIds

Version
-------

``tigre.__version__`` is TIGRE's version as text, for example ``"3.3.1"``.

.. autofunction:: tigre.show_versions
```
