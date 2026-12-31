import h5py
import os
import numpy as np


def write_table(path, cols, *, bin_index=None):
    """Write columns and an optional physical mass bin ID to a new file. Return cols."""
    with h5py.File(path, 'x') as f:
        f.attrs['complete'] = False
        if bin_index is not None:
            f.attrs['physical_mass_bin'] = int(bin_index)
        for k, v in cols.items():
            f.create_dataset(k, data=v)
        f.attrs['complete'] = True
    return cols


def check_bin(f, index):
    """Require physical mass bin index in open HDF5 file f. Raise on legacy files."""
    if 'physical_mass_bin' not in f.attrs or f.attrs['physical_mass_bin'] != index:
        raise ValueError(
            '%s: physical_mass_bin attribute missing or mismatched for requested bin %r; '
            'rebuild in a fresh workdir' % (f.filename, index)
        )


def read_table(path, keys=None, *, bin_index=None):
    """Read columns as a dict, checking the physical mass bin if supplied."""
    with h5py.File(path, 'r') as f:
        if not f.attrs.get('complete', True):
            raise RuntimeError('incomplete table: %s' % path)
        if bin_index is not None:
            check_bin(f, bin_index)
        names = f.keys() if keys is None else keys
        return {k: f[k][()] for k in names}


def available(path, *, bin_index=None):
    """Return whether the table is complete, checking the physical bin if supplied."""
    if not os.path.isfile(path):
        return False
    with h5py.File(path, 'r') as f:
        if not bool(f.attrs.get('complete', True)):
            return False
        if bin_index is not None:
            check_bin(f, bin_index)
        return True


def align(table, ids):
    """Return dict of table rows aligned to supplied gala_id order ids."""
    gid = table['gala_id']
    ids = np.asarray(ids)
    if np.array_equal(gid, np.arange(len(gid))):
        if ids.size and (ids.min() < 0 or ids.max() >= len(gid)):
            raise KeyError('missing id in range')
        idx = ids
    else:
        order = np.argsort(gid)
        sg = gid[order]
        pos = np.searchsorted(sg, ids)
        if pos.size and (pos.max() >= sg.size or not np.array_equal(sg[pos], ids)):
            raise KeyError('missing id')
        if np.any(sg[1:] == sg[:-1]):
            raise ValueError('duplicate gala_id')
        idx = order[pos]
    return {k: v[idx] for k, v in table.items()}
