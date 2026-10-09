"""One module per golden area.

A module is an area if it defines headerName and generate(); the driver finds it by that and by
nothing else, so a new area is a new file here plus a new header under test/support/goldens/ and no
edit to anything shared. Modules without generate() (grid, writer) are shared helpers.
"""
