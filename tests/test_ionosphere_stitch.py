"""Tests for stitching the ionosphere layers of adjacent frames.

NISAR GUNW frames abut rather than overlap, and the NISAR edge mask removes
a band of pixels on both sides of the seam, so two frames of the same pair
can have no valid pixel in common. The offset between the frames was then
NaN, and adding it erased the whole second frame: the stitched ionosphere
came out empty (issue #534).

The tests use small synthetic frames, so no data download is needed.

Usage:
  pytest tests/test_ionosphere_stitch.py -v
"""

import logging

import numpy as np
import osgeo.gdal
import pytest
import xarray as xr

import ARIAtools.util.ionosphere as ionosphere
import ARIAtools.util.stitch

STEP = 0.001                  # pixel spacing (degrees)
NORTH, WEST = 34.2, -118.0    # north-west corner of the common grid
NCOLS = 160
OFFSET = 7.5                  # phase offset of the southern frame (radians)
SHIFT = (0.25, 0.4)           # southern grid shift (pixels, rows and columns)
GAP = 10                      # pixels masked on each side of the seam

NORTH_ROWS = (0, 120)         # rows of the common grid covered by each frame
SOUTH_ROWS = (80, 200)


def seam_row(col):
    """Tilted seam between the frames, in rows of the common grid."""
    return 100 + 0.1 * col


def field(lat, lon):
    """Smooth synthetic ionosphere (radians)."""
    return 2.0 * np.sin(30.0 * (lon - WEST)) + 1.0 * (lat - 34.0)


def make_frame(rows, offset=0.0, shift=(0.0, 0.0), valid=None,
               reliable=None):
    """
    Ionosphere and reliability-mask datasets for one frame, laid out like
    the output of ARIAtools.util.stitch.get_GUNW_array.

    valid(row, col) gives the pixels with data (NaN elsewhere, as for
    nodata and the NISAR edge mask), reliable(row, col) the pixels whose
    connected component is not 0. Both use common-grid coordinates.
    """
    row = np.arange(*rows) + shift[0]
    col = np.arange(NCOLS) + shift[1]
    lat = NORTH - (row + 0.5) * STEP
    lon = WEST + (col + 0.5) * STEP
    lon2d, lat2d = np.meshgrid(lon, lat)
    data = (field(lat2d, lon2d) + offset).astype(np.float32)
    shape = data.shape
    if valid is not None:
        data[~np.broadcast_to(valid(row[:, None], col[None, :]), shape)] = \
            np.nan
    mask = np.ones(shape, dtype=bool)
    if reliable is not None:
        mask &= np.broadcast_to(reliable(row[:, None], col[None, :]), shape)
    coords = {'y': lat, 'x': lon}
    iono = xr.Dataset({'ionosphere': (('y', 'x'), data)}, coords=coords)
    mask = xr.Dataset({'mask': (('y', 'x'), mask)}, coords=coords)
    snwe = [NORTH - (rows[1] + shift[0]) * STEP,
            NORTH - (rows[0] + shift[0]) * STEP,
            WEST + shift[1] * STEP,
            WEST + (NCOLS + shift[1]) * STEP]
    return iono, mask, snwe


def north_of_seam(row, col):
    return row < seam_row(col) - GAP


def south_of_seam(row, col):
    return row >= seam_row(col) + GAP


def abutting_frames(how='valid'):
    """
    Frames with no pixel in common: beyond the seam and in a band along it,
    pixels have no data (how='valid', as for NISAR frames) or are
    unreliable (how='reliable').
    """
    north = make_frame(NORTH_ROWS, **{how: north_of_seam})
    south = make_frame(SOUTH_ROWS, offset=OFFSET, shift=SHIFT,
                       **{how: south_of_seam})
    return north, south


class TestFrameOffset:
    """ionosphere._get_median_offsets2frames"""

    @staticmethod
    def offset(north, south, **kwargs):
        return ionosphere._get_median_offsets2frames(
            [north[0], south[0]], [north[1], south[1]], 0, 1, **kwargs)

    def test_offset_from_common_pixels(self):
        """Frames that overlap: median difference over common pixels."""
        north = make_frame(NORTH_ROWS)
        south = make_frame(SOUTH_ROWS, offset=OFFSET, shift=SHIFT)
        assert self.offset(north, south) == pytest.approx(-OFFSET, abs=0.05)

    @pytest.mark.parametrize('how', ['valid', 'reliable'])
    def test_offset_across_seam(self, how):
        """No common pixels (NISAR): estimate the offset across the seam."""
        north, south = abutting_frames(how)
        diff = self.offset(north, south)
        assert np.isfinite(diff)
        assert diff == pytest.approx(-OFFSET, abs=0.1)

    def test_no_valid_pixels_in_overlap(self, caplog):
        """No valid pixel of one frame in the overlap: no offset, warning."""
        north = make_frame(NORTH_ROWS)
        south = make_frame(SOUTH_ROWS, offset=OFFSET, shift=SHIFT,
                           valid=lambda row, col: row >= 150)
        with caplog.at_level(logging.WARNING):
            assert self.offset(north, south) == 0.0
        assert 'without an offset' in caplog.text

    def test_frames_too_far_apart(self, caplog):
        """Gap wider than max_gap: no offset, warning."""
        north, south = abutting_frames()
        with caplog.at_level(logging.WARNING):
            assert self.offset(north, south, max_gap=5) == 0.0
        assert 'pixels apart' in caplog.text


class _NoNodata:
    """Stands in for the GDAL dataset of a connectedComponents layer."""

    def GetRasterBand(self, band):
        return self

    def GetNoDataValue(self):
        return None


def test_stitch_keeps_both_frames(monkeypatch):
    """
    Stitching two abutting NISAR frames keeps both of them, removes their
    offset and returns float32, like a single frame.
    """
    north, south = abutting_frames()
    name = ('/data/NISAR_L2_PR_GUNW_031_144_A_{frame}_032_2000_SH_'
            '20260928T042011_20260928T042046_20261010T042011_'
            '20261010T042046_P05023_N_F_J_001.h5')
    layer = ('NETCDF:"%s":/science/LSAR/GUNW/grids/frequencyA/'
             'unwrappedInterferogram/HH/ionospherePhaseScreen')
    files = {name.format(frame='028'): north, name.format(frame='027'): south}

    def frame_of(path):
        return next(v for k, v in files.items() if k in path)

    def get_attr(path, **kwargs):
        snwe = frame_of(path)[2]
        return {'NODATA': np.nan, 'SNWE': snwe,
                'LAT_SPACING': -STEP, 'LON_SPACING': STEP}

    def get_array(filename=None, varname=None, **kwargs):
        iono, mask, _ = frame_of(filename)
        if varname == 'ionosphere':
            return iono
        # connected component 1 where there is data, nodata (NaN) elsewhere
        conncomp = xr.where(np.isfinite(iono['ionosphere']), 1.0, np.nan)
        return xr.Dataset({'connectedComponents': conncomp})

    monkeypatch.setattr(ARIAtools.util.stitch, 'get_GUNW_attr', get_attr)
    monkeypatch.setattr(ARIAtools.util.stitch, 'get_GUNW_array', get_array)
    monkeypatch.setattr(ARIAtools.util.stitch,
                        'get_binary_nisar_mask_from_path', lambda path: None)
    monkeypatch.setattr(osgeo.gdal, 'Open', lambda path: _NoNodata())

    stitched, snwe, _ = ionosphere.stitch_ionosphere_frames(
        [layer % path for path in files], xres=STEP, yres=STEP,
        proj='EPSG:4326', direction_N_S=True, iono_filter=False,
        is_nisar_file=True)

    nrows, ncols = stitched.shape
    lat = snwe[1] - (np.arange(nrows) + 0.5) * STEP
    lon = snwe[2] + (np.arange(ncols) + 0.5) * STEP
    row = (NORTH - lat[:, None]) / STEP - 0.5 + 0 * lon[None, :]
    col = (lon[None, :] - WEST) / STEP - 0.5 + 0 * lat[:, None]

    # both frames are kept: the reliable pixels south of the seam are valid
    south_part = south_of_seam(row, col) & (row < SOUTH_ROWS[1] - 1)
    assert np.isfinite(stitched[south_part]).mean() > 0.99

    # and the southern frame's offset has been removed
    lon2d, lat2d = np.meshgrid(lon, lat)
    error = stitched - field(lat2d, lon2d)
    assert np.nanmax(np.abs(error[south_part])) < 0.15
    north_part = north_of_seam(row, col) & (row >= 1)
    assert np.nanmax(np.abs(error[north_part])) < 1e-4

    # same data type as a single frame
    assert stitched.dtype == np.float32
