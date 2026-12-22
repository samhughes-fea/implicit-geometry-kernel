# BG-126. Root and transition skin quads

The four- and five-web pitch-axis concepts exposed a closure indexing error.
Widening the tracking tolerance and reusing the root closure indices let the
mesher finish with severely skewed elements. BG-127 replaces that workaround
with skin patches bounded by web feet. The before-and-after measurements and
regression are in the [web-bay meshing record](BG-127_bay_partition_proposal.md).
