# Prepare a host halo catalogue

Use one host halo per row. Put equal-length datasets in an HDF5 group and set `input.path` and `input.group` (default `/`). The in-memory API also accepts a dictionary of arrays through `run(config, source=halos)`.

| Column | Meaning |
|---|---|
| `mass` | Linear M200m = M200b in Msun/h, defined relative to the mean matter density |
| `rs` | Comoving NFW scale radius, Mpc/h by default |
| `vrms` | Three-dimensional physical peculiar velocity RMS in km/s |
| `x, y, z` | Comoving Cartesian coordinates in Mpc/h |
| `vx, vy, vz` | Physical peculiar velocities in km/s |
| `halo_id` | Optional integer halo ID. Defaults to the original zero-based row. |
| `z_cos` | Optional central cosmological redshift. Satellites use their own distances. |

Use the canonical names above or map just the columns that differ. A pair such as `[Pos, 0]` selects a zero-based component from an N × 3 array.

```yaml
input:
  path: halos.h5
  group: /hosts
  rs_unit: kpc/h
  fields:
    mass: M200m
    rs: Rs
    vrms: Vrms
    x: [Pos, 0]
    y: [Pos, 1]
    z: [Pos, 2]
    vx: [Vel, 0]
    vy: [Vel, 1]
    vz: [Vel, 2]
    halo_id: ID
observer: [100, -40, 25]
cosmology: {H0: 70.0, Om0: 0.30}
rsd: true
```

`input.start` is inclusive and `input.stop` exclusive. `source_row` records the original row before slicing and mass selection. If you supply a partial field map, explicitly map `z_cos` to use it. Without a map, the canonical column is recognized automatically.

## Geometry

Place the stationary observer in the same comoving coordinate system as the halos. For the displacement (X, Y, Z) from observer to galaxy, RA is atan2(Y, X) modulo 360° and Dec is atan2(Z, √(X² + Y²)). The catalogue retains the original Cartesian frame.

The simulation cosmology converts distance to redshift. With RSD enabled, `z_obs = z_cos + (1 + z_cos) v_los / 299792.458`, with receding velocities positive in km/s. With RSD disabled, `z_obs = z_cos`. Apparent magnitudes require positive observed redshifts. Avoid placing a galaxy at the observer.

Prepare any light cone, periodic replicas and halo selection yourself. Apply the survey footprint to the resulting galaxies. The package applies the configured halo mass and satellite stellar mass thresholds.
