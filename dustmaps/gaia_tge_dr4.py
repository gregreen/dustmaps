#!/usr/bin/env python
#
# gaia_tge_dr4.py
# Reads the Gaia DR4 TGE dust reddening maps.
#
# Adapted from gaia_tge.py.
# Copyright (C) 2022  Gregory M. Green
# Copyright (C) 2026 Douglas J. Marshall
#
# dustmaps is free software: you can redistribute it and/or modify
# it under the terms of either:
#
# - The GNU General Public License as published by the Free Software Foundation,
#   either version 2 of the License, or (at your option) any later version, or
# - The 2-Clause BSD License (also known as the Simplified BSD License).
#
# You should have received copies of the GNU General Public License
# and the BSD License along with this program.
#

from __future__ import print_function, division

import os
import numpy as np
import healpy as hp
import h5py
from astropy.table import Table
import astropy.units as units

from .std_paths import *
from .healpix_map import HEALPixQuery
from . import fetch_utils
from . import dustexceptions

MAP_LEVEL = 9


def _level(healpix_level):
    if healpix_level in ('opt', 'optimum'):
        return 'optimum'
    if isinstance(healpix_level, (int, np.integer)) and not isinstance(healpix_level, bool):
        if 6 <= healpix_level <= 11:
            return int(healpix_level)
    raise ValueError('healpix_level must be an integer from 6 to 11, or "opt".')


def _map_filename(healpix_level):
    if healpix_level == 'optimum':
        name = 'gaia_tge_dr4.h5'
    else:
        name = 'gaia_tge_dr4_level{:02d}.h5'.format(healpix_level)
    return os.path.join(data_dir(), 'gaia_tge_dr4', name)


class GaiaTGEQuery(HEALPixQuery):
    """
    Queries the Gaia Total Galactic Extinction (DR4) dust map, which contains
    estimates of monochromatic extinction, A0, in mags.
    """

    def __init__(self, map_fname=None, healpix_level='optimum'):
        """
        Args:
            map_fname (Optional[`str`]): Filename of the Gaia TGE map, in
                HDF5 format (as built by `fetch()`). Defaults to ``None``,
                meaning that the default location is used.
            healpix_level (Optional[`int` or `str`]): Which HEALPix
                level to load into the map. If "optimum" (the default), loads
                the optimum HEALPix level available at each location. If an
                `int`, instead loads the specified HEALPix level. The map
                and flags are loaded into memory.
        """

        healpix_level = _level(healpix_level)
        if map_fname is None:
            map_fname = _map_filename(healpix_level)

        if healpix_level != 'optimum':
            try:
                with h5py.File(map_fname, 'r') as f:
                    table = f['data']
                    n_pix = hp.order2npix(healpix_level)
                    if (f.attrs.get('healpix_level') != healpix_level
                            or table.shape != (n_pix,)):
                        raise ValueError('HDF5 file does not match the requested HEALPix level.')
                    pix_val = np.asarray(table['a0_median'], dtype='f4')
                    dtype = [
                        ('a0_uncertainty', 'f4'),
                        ('num_tracers_used', 'i4'),
                        ('optimum_hpx_flag', 'bool'),
                        ('status', 'i4')
                    ]
                    flags = np.empty(n_pix, dtype=dtype)
                    for key,dt in dtype:
                        flags[key] = table[key]
            except IOError as error:
                print(dustexceptions.data_missing_message(
                    'gaia_tge_dr4', 'Gaia DR4 TGE'))
                raise error
            super(GaiaTGEQuery, self).__init__(
                pix_val, True, 'icrs', flags=flags
            )
            return

        try:
            table = Table.read(map_fname, format='hdf5', path='data')
        except IOError as error:
            print(dustexceptions.data_missing_message(
                'gaia_tge_dr4', 'Gaia DR4 TGE'))
            raise error

        n_pix = hp.order2npix(MAP_LEVEL)
        ids = table['healpix_id']
        pix_val = np.full(n_pix, np.nan, dtype='f4')
        pix_val[ids] = table['a0_median']

        dtype = [
            ('a0_uncertainty', 'f4'),
            ('num_tracers_used', 'i4'),
            ('optimum_hpx_level', 'i4'),
            ('status', 'i4'),
        ]
        flags = np.empty(n_pix, dtype=dtype)
        for key,dt in dtype:
            missing = np.nan if dt == 'f4' else -1
            flags[key].fill(missing)
            flags[key][ids] = np.ma.filled(table[key], missing)

        super(GaiaTGEQuery, self).__init__(
            pix_val, True, 'icrs', flags=flags
        )

    def query(self, coords, **kwargs):
        """
        Returns a numpy array containing A0 at the specified
        location(s) on the sky. Optionally, returns a 2nd array containing
        flags at the same location(s).

        Args:
            coords (`astropy.coordinates.SkyCoord`): The coordinates to
                query.
            return_flags (Optional[`bool`]): If `True`, returns a 2nd array
                containing flags at each coordinate. Defaults to `False`.

        Returns:
            A numpy array containing A0 at the specified
            coordinates. The shape of the output is the same as the shape of
            the input coordinate array, ``coords``. If `return_flags` is
            `True`, a 2nd record array containing flags at each coordinate is
            also returned.
        """
        return super(GaiaTGEQuery, self).query(coords, **kwargs)


def parquet2h5(parquet_fname, h5_fname):
    """
    Converts the original Gaia TGE catalog (a Parquet file) to an HDF5 file,
    which contains an `astropy.table.Table` with all of the columns of the
    catalog.

    Args:
        parquet_fname (:obj:`str`): Filename of the original Parquet file.
        h5_fname (:obj:`str`): Output filename to write the resulting HDF5
            file to.
    """

    table = Table.read(parquet_fname, format='parquet')
    for name in ('a0_median', 'a0_uncertainty', 'a0_mean',
                 'a0_mean_absolute_deviation', 'a0_mode'):
        table[name].unit = units.mag

    table.write(h5_fname, path='data', serialize_meta=True, overwrite=True,
                compression=True)


def level_parquet2h5(parquet_fname, h5_fname, healpix_level):
    """
    Converts one Gaia TGE HEALPix level from a Parquet file to a chunked HDF5
    dataset, which is indexed by HEALPix ID.

    Args:
        parquet_fname (:obj:`str`): Filename of the original Parquet file.
        h5_fname (:obj:`str`): Output filename to write the resulting HDF5
            file to.
        healpix_level (int): HEALPix level stored in the Parquet file.
    """
    import pyarrow as pa
    import pyarrow.parquet as pq

    source = pq.ParquetFile(parquet_fname)
    n_pix = hp.order2npix(healpix_level)
    if source.metadata.num_rows != n_pix:
        raise ValueError('Unexpected number of rows for HEALPix level {}.'.format(healpix_level))
    schema = source.schema_arrow
    dtype = np.dtype([(field.name, field.type.to_pandas_dtype()) for field in schema])
    with h5py.File(h5_fname, 'w') as f:
        data = f.create_dataset('data', shape=(n_pix,), dtype=dtype,
                                chunks=(min(65536, n_pix),), compression='gzip', shuffle=True)
        start = 0
        for batch in source.iter_batches(batch_size=262144):
            end = start + batch.num_rows
            ids = batch.column(schema.get_field_index('healpix_id'))
            levels = batch.column(schema.get_field_index('healpix_level'))
            if (ids.null_count or levels.null_count
                    or not np.array_equal(ids.to_numpy(), np.arange(start, end))
                    or np.any(levels.to_numpy() != healpix_level)):
                raise ValueError('Unexpected HEALPix IDs or levels in the source file.')
            rows = np.empty(batch.num_rows, dtype=dtype)
            for i, field in enumerate(schema):
                column = batch.column(i)
                if column.null_count and not pa.types.is_floating(field.type):
                    raise ValueError('Unexpected null values in {}.'.format(field.name))
                rows[field.name] = column.to_numpy(zero_copy_only=False)
            data[start:end] = rows
            start = end
        if start != n_pix:
            raise ValueError('Incomplete HEALPix data.')
        f.attrs['healpix_level'] = healpix_level


def fetch(clobber=False):
    """
    Downloads the Gaia Total Galactic Extinction (TGE) dust maps, placing
    them in the default ``dustmaps`` directory. The catalogs are repacked into
    HDF5 files, which are read by `GaiaTGEQuery`.

    Args:
        clobber (Optional[:obj:`bool`]): If ``True``, any existing file will
            be overwritten, even if it appears to match. If ``False`` (the
            default), :obj:`fetch()` will attempt to determine if the dataset
            already exists. This determination is not 100% robust against data
            corruption.
    """
    dest_dir = os.path.join(data_dir(), 'gaia_tge_dr4')
    md5s = {
        6: 'ba8fdd32e9799ed5a2106f453fe467a0',
        7: 'c5985037560262fc5d242ef4574ce317',
        8: '2927ee6278355fffe35cc0f0bd0f1aa2',
        9: 'a08cbf2abdfd3e19f1856bfcc33c56d7',
        10: 'ea175b31da5ad57e9c014d21a5705693',
        11: '42e30af0c794b863ed65bc3439d288c3',
    }

    for healpix_level in ['optimum'] + list(range(6, 12)):
        if healpix_level == 'optimum':
            url = (
                'https://cdn.gea.esac.esa.int/Gaia/gdr4/Astrophysical_parameters/'
                'TotalGalacticExtinctionMapOpt/data/'
                'TotalGalacticExtinctionMapOpt_001.parquet'
            )
            md5 = '56c1cf5299582d33ed315ee9151aa6ea'
            map_level = MAP_LEVEL
        else:
            url = (
                'https://cdn.gea.esac.esa.int/Gaia/gdr4/Astrophysical_parameters/'
                'TotalGalacticExtinctionMap/data/healpix_level={:02d}/'
                'TotalGalacticExtinctionMap_{:02d}_001.parquet'
            ).format(healpix_level, healpix_level)
            md5 = md5s[healpix_level]
            map_level = healpix_level
        parquet_fname = os.path.join(dest_dir, url.rsplit('/', 1)[-1])
        h5_fname = _map_filename(healpix_level)

        # Check if file already exists
        if not clobber:
            h5_dsets = {'data': (hp.order2npix(map_level),)}
            if fetch_utils.h5_file_exists(h5_fname, dsets=h5_dsets):
                cached = True
                if healpix_level != 'optimum':
                    with h5py.File(h5_fname, 'r') as f:
                        cached = f.attrs.get('healpix_level') == healpix_level
                if cached:
                    print('File appears to exist already. Call `fetch(clobber=True)` '
                          'to force overwriting of existing file.')
                    continue

        print('Downloading {}'.format(url))
        fetch_utils.download_and_verify(url, md5, fname=parquet_fname)

        print('Repacking files...')
        if healpix_level == 'optimum':
            parquet2h5(parquet_fname, h5_fname)
        else:
            level_parquet2h5(parquet_fname, h5_fname, healpix_level)

        print('Removing original file...')
        os.remove(parquet_fname)


def main():
    from astropy.coordinates import SkyCoord
    q = GaiaTGEQuery()
    c = SkyCoord([0., 180., 0.], [0., 0., 90.], frame='galactic', unit='deg')
    print(q(c))


if __name__ == '__main__':
    main()
