a1954 LUTs with the header line and the z-index row (0..1000) removed (2026-11-26, Georgina + Claude).
AtEDistortionModel::SetBufferMap takes the radius from the line number, so in the original files the data of
physical radius r sat at key r+2 (header -> key 0, index row -> key 1, which returned correction = z).
Here line k = radius k mm, z = column (mm). Values are unchanged.
