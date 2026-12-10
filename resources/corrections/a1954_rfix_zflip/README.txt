a1954_rfix (radius = line number, header and z-index row removed) with every row reversed in z (2026-11-26):
value at column z = a1954 value at column 1000-z. Test of the hypothesis that the radial map is applied mirrored
(Spyral generate.py evaluates the radial component at the Spyral z without converting to the Garfield z).
All three components are flipped. Edge rows (r >= 271 mm) that were short are padded with 0 (= no correction,
what the parser returned for the missing keys before).
