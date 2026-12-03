---
og:description: "Python reference for TIGRE's plugins: the proton CT plugin's optimised proton radiographies and the dual-energy plugin's material decomposition."
myst:
  html_meta:
    description: "Python reference for TIGRE's plugins: the proton CT plugin's optimised proton radiographies and the dual-energy plugin's material decomposition."
---

# Python plugins

Optional parts of TIGRE; compiled plugins must be built first (see
{doc}`/user-guide/plugins`).

```{eval-rst}
Proton CT
---------

Built with ``TIGRE_PLUGINS=pct``. See :doc:`/user-guide/proton-ct`.

.. autofunction:: tigre.plugins.pct.pCTCubicSpline

Dual energy
-----------

Always installed. See :doc:`/user-guide/dual-energy`.

.. autofunction:: tigre.plugins.dual_energy.DeDecompose

.. autofunction:: tigre.plugins.dual_energy.MakeVMproj
```
