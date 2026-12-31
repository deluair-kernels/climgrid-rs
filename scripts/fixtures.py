"""Re-encode a small NCEP air-temperature subset for independent decoder tests.
uv run --with eccodes --with netcdf4 --with 'zarr<3' scripts/fixtures.py target/air.nc
"""
import sys
from pathlib import Path
import eccodes as ec
import netCDF4 as nc
import zarr
import numpy as np

root = Path("crates/climgrid-core/tests/data")
with nc.Dataset(sys.argv[1]) as f:
    a = np.rint(f["air"][:3, :2, :3] * 100).astype("i2").filled()
    lat = f["lat"][:2]
    lon = f["lon"][:3]
print(a,lat,lon)
with nc.Dataset(root/"air.nc", "w") as f:
    for dim, n in zip(("time", "lat", "lon"), a.shape):
        f.createDimension(dim, n)
    v = f.createVariable("air", "i2", tuple(f.dimensions), zlib=True,
                         chunksizes=(2, 2, 2), fill_value=-32768)
    v[:] = a
    v.scale_factor = 0.01
v = zarr.open_array(str(root/"air.zarr"), mode="w", dtype=">i2",
                    shape=a.shape, chunks=(2, 2, 2), fill_value=-32768)
v[:] = a
v.attrs["scale_factor"] = 0.01
with (root/"air.grib2").open("wb") as f:
    for frame in a:
        g = ec.codes_grib_new_from_samples("regular_ll_sfc_grib2")
        for key, value in dict(Ni=3, Nj=2, latitudeOfFirstGridPointInDegrees=float(lat[0]),
            latitudeOfLastGridPointInDegrees=float(lat[-1]), longitudeOfFirstGridPointInDegrees=float(lon[0]),
            longitudeOfLastGridPointInDegrees=float(lon[-1]), iDirectionIncrementInDegrees=2.5,
            jDirectionIncrementInDegrees=2.5, shortName="2t").items():
            ec.codes_set(g, key, value)
        ec.codes_set_values(g, frame.ravel().astype(float) * 0.01)
        ec.codes_write(g, f)
        ec.codes_release(g)
