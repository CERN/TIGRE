---
og:description: "Technical notes on how parts of TIGRE work inside, such as its Siddon ray tracing."
myst:
  html_meta:
    description: "Technical notes on how parts of TIGRE work inside, such as its Siddon ray tracing."
---

# Technical notes

Short write-ups of how parts of TIGRE work inside, and of the measurements
behind changes to them. Each page here summarises a note; the full note, with
the derivations, tables and references, is a PDF you can download from its
page.

[](siddon/index.md)
: How TIGRE's Siddon forward projector traces rays on the GPU, two flaws of
  the usual implementation and how the projector avoids them, and why it is
  now faster. November 2026, revised for TIGRE 3.3.1.

```{toctree}
:hidden:

siddon/index
```
