"""Make a small file for ParaView from an ExaCA result.

  python3 common/to_paraview.py validation/3_nist_case_B/runs/cell_0.625um.vtk case_B.vti
  python3 common/to_paraview.py h13_preliminary/runs/B0_10K_seed0.vtk B0_10K.vti --every 2

The ExaCA files are too large for GitHub (up to 450 MB). The .vti file is compressed and
already holds the colours. Lengths are in mm. It has three fields:
  Colour    crystal direction pointing up (red <001>, green <101>, blue <111>);
            the plate that did not melt is pale
  Region    0 gas, 1 plate, 2 melted and grown from the plate, 3 melted and new grain
  GrainID   grain number from ExaCA

In ParaView: open the file, Apply, colour by "Colour", untick "Map Scalars", add a Slice.
"""
import argparse
import base64
import struct
import zlib

import numpy as np

from exaca_files import read_field, read_grid
from orientations import exaca_orientations, ipf_colour, orientation_of

BLOCK = 2**20


def encode(array):
    """Compressed data block in the format of VTK XML files."""
    raw = array.tobytes()
    blocks = [zlib.compress(raw[i:i + BLOCK], 9) for i in range(0, len(raw), BLOCK)]
    header = struct.pack(f"<{3 + len(blocks)}Q", len(blocks), BLOCK, len(raw) % BLOCK,
                         *[len(b) for b in blocks])
    return (base64.b64encode(header) + base64.b64encode(b"".join(blocks))).decode()


p = argparse.ArgumentParser()
p.add_argument("vtk")
p.add_argument("output")
p.add_argument("--every", type=int, default=1, help="keep every 2nd, 3rd ... cell")
a = p.parse_args()

thin = (slice(None, None, a.every),) * 3
grain_id = read_field(a.vtk, "GrainID")[thin]
melted = read_field(a.vtk, "LayerID")[thin] >= 0
_, origin, cell = read_grid(a.vtk)

region = np.where(melted, np.where(grain_id < 0, 3, 2), np.where(grain_id == 0, 0, 1))
colour = orientation_of(grain_id, ipf_colour(exaca_orientations(), (0, 0, 1)))
colour[region == 1] = 0.45 * colour[region == 1] + 0.55
colour[region == 0] = 1

nz, ny, nx = grain_id.shape
extent = f"0 {nx} 0 {ny} 0 {nz}"
start = " ".join(f"{v * 1e3:.7f}" for v in origin)
size = " ".join([f"{cell * a.every * 1e3:.7f}"] * 3)
with open(a.output, "w") as f:
    f.write(f"""<?xml version="1.0"?>
<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" header_type="UInt64" compressor="vtkZLibDataCompressor">
<ImageData WholeExtent="{extent}" Origin="{start}" Spacing="{size}">
<Piece Extent="{extent}">
<CellData Scalars="Colour">
<DataArray type="UInt8" Name="Colour" NumberOfComponents="3" format="binary">
{encode(np.round(255 * colour).astype(np.uint8))}
</DataArray>
<DataArray type="UInt8" Name="Region" format="binary">
{encode(region.astype(np.uint8))}
</DataArray>
<DataArray type="Int32" Name="GrainID" format="binary">
{encode(grain_id.astype("<i4"))}
</DataArray>
</CellData>
</Piece>
</ImageData>
</VTKFile>
""")
print(f"{a.output}: {nx} x {ny} x {nz} cells")
