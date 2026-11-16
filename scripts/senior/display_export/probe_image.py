"""The probe image: one small synthetic OME-TIFF of zeros.

The release tools require at least one ``*.ome.tiff`` in a data release and no real image is
small enough, so the export writes this one. It is written by hand rather than through a
library: a library stamps its version and a random identifier into the file, and the same
export must give the same bytes.
"""
from __future__ import annotations

import struct

RELATIVE_PATH = "images/range-probe.ome.tiff"
ROLE = "range-request test file, synthetic"
DESCRIPTION = "synthetic range-request test file; not tissue"
SIDE = 64

_OME = (
    '<?xml version="1.0" encoding="UTF-8"?>'
    '<OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06" '
    'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
    'xsi:schemaLocation="http://www.openmicroscopy.org/Schemas/OME/2016-06 '
    'http://www.openmicroscopy.org/Schemas/OME/2016-06/ome.xsd">'
    '<Image ID="Image:0" Name="range-probe">'
    f"<Description>{DESCRIPTION}</Description>"
    f'<Pixels ID="Pixels:0" DimensionOrder="XYCZT" Type="uint8" SizeX="{SIDE}" SizeY="{SIDE}" '
    'SizeC="1" SizeZ="1" SizeT="1" BigEndian="false">'
    '<Channel ID="Channel:0:0" Name="synthetic" SamplesPerPixel="1"/>'
    '<TiffData IFD="0" PlaneCount="1"/>'
    "</Pixels></Image></OME>"
)

_SHORT, _LONG, _RATIONAL, _ASCII = 3, 4, 5, 2


def probe_bytes() -> bytes:
    """A little-endian baseline TIFF: one uncompressed strip of zeros, the OME-XML as its
    image description."""
    description = _OME.encode("utf-8") + b"\x00"
    if len(description) % 2:
        description += b"\x00"
    pixels = bytes(SIDE * SIDE)
    count = 13
    ifd_offset = 8
    after_ifd = ifd_offset + 2 + count * 12 + 4
    description_offset = after_ifd
    rational_offset = description_offset + len(description)
    strip_offset = rational_offset + 16

    def entry(tag: int, kind: int, n: int, value: int) -> bytes:
        if kind == _SHORT and n == 1:
            return struct.pack("<HHIHH", tag, kind, n, value, 0)
        return struct.pack("<HHII", tag, kind, n, value)

    entries = [
        entry(256, _LONG, 1, SIDE),                    # ImageWidth
        entry(257, _LONG, 1, SIDE),                    # ImageLength
        entry(258, _SHORT, 1, 8),                      # BitsPerSample
        entry(259, _SHORT, 1, 1),                      # Compression: none
        entry(262, _SHORT, 1, 1),                      # Photometric: black is zero
        entry(270, _ASCII, len(_OME.encode("utf-8")) + 1, description_offset),
        entry(273, _LONG, 1, strip_offset),            # StripOffsets
        entry(277, _SHORT, 1, 1),                      # SamplesPerPixel
        entry(278, _LONG, 1, SIDE),                    # RowsPerStrip
        entry(279, _LONG, 1, len(pixels)),             # StripByteCounts
        entry(282, _RATIONAL, 1, rational_offset),     # XResolution
        entry(283, _RATIONAL, 1, rational_offset + 8),  # YResolution
        entry(296, _SHORT, 1, 1),                      # ResolutionUnit: none
    ]
    assert len(entries) == count
    out = b"II" + struct.pack("<HI", 42, ifd_offset)
    out += struct.pack("<H", count) + b"".join(entries) + struct.pack("<I", 0)
    out += description
    out += struct.pack("<IIII", 1, 1, 1, 1)
    out += pixels
    return out
