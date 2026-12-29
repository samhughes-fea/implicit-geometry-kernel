# A made-up windIO blade and what WISDEM reads from it

`blade.yaml` is a windIO 2 blade of 40 m that describes no real design. It holds the cases where two
readers can differ: thicknesses that taper to zero, a web that starts late, a blunt trailing edge at the
inboard aerofoil, a panel open at one span row only, and a panel whose edges meet between two rows.

`wisdem.json` is what WISDEM 4.3.0 reads from it at rows of the file's own tables, written by
`read_with_wisdem.py`. The kernel's tests compare with the stored values and do not need WISDEM; run the
script again only when `blade.yaml` changes. The web positions are left out on purpose: WISDEM works
them out from the plane and leaves the twist out of it, where windIO gives the plane in the root's frame.

The check is `tests/validation/test_windio_against_wisdem.py` (code to code).
