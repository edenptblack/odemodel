# ODE Model of post-transcriptional control of T-cell cytokine production

A small ordinary differential equation model showing how a dampening RNA-binding protein (RBP) curtails the cytokine response of an activated T-cell. An in-silico knockout of the RBP quantifies how much larger and more sustained the response becomes once that post-transcriptional damping is removed.

## Description

A three-variable ODE system (cytokine mRNA, cytokine protein, and a regulatory RBP that accelerates mRNA decay) driven by a binary T-cell activation signal that can be sustained or transient. It is built in two steps: a two-variable transcription–translation model (checked against its analytical steady states), then the full model adding the RBP. An in-silico knockout is run under both sustained and pulsed (6-hour) activation, and the wild-type and knockout responses are compared on peak cytokine level and total output (area under the curve of the protein). This is a prototype: the RBP stands in for an entire regulatory network as a single linear term, and parameters are illustrative rather than calibrated to data.

## Methods

R · deSolve (numerical integration of the ODE system) · DescTools (area-under-curvequantification). Written as an R Markdown report that knits to github_document markdown, so the analysis and its figures display directly on GitHub.
