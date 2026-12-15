# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Author: Marin Govorcin
# Copyright 2023, by the California Institute of Technology. ALL RIGHTS
# RESERVED. United States Government Sponsorship acknowledged.
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
import logging
import os
import pathlib
import typing
from typing import Optional

import ARIAtools.util.stitch
import numpy as np
import osgeo
import scipy.ndimage
import xarray as xr

GUNW_LAYERS = {
    "unwrappedPhase": 'NETCDF:"%s":/science/grids/data/unwrappedPhase',
    "coherence": 'NETCDF:"%s":/science/grids/data/coherence',
    "connectedComponents": 'NETCDF:"%s":/science/grids/data/connectedComponents',
    "ionosphere": 'NETCDF:"%s":/science/grids/corrections/derived/ionosphere/ionosphere',
}

NISAR_GUNW_LAYERS = {
    "unwrappedPhase": 'NETCDF:"%s":/science/LSAR/GUNW/grids/frequencyA/'
    "unwrappedInterferogram/%s/unwrappedPhase",
    "coherence": 'NETCDF:"%s":/science/LSAR/GUNW/grids/frequencyA/'
    "unwrappedInterferogram/%s/coherenceMagnitude",
    "connectedComponents": 'NETCDF:"%s":/science/LSAR/GUNW/grids/frequencyA/'
    "unwrappedInterferogram/%s/connectedComponents",
    "ionosphere": 'NETCDF:"%s":/science/LSAR/GUNW/grids/frequencyA/'
    "unwrappedInterferogram/%s/ionospherePhaseScreen",
}


LOGGER = logging.getLogger(__name__)


def fit_surface(data, order=2):
    dshape = data.shape
    length, width = dshape[-2:]
    mask_in = np.ones((length, width), dtype=np.float32)
    mask = (mask_in != 0).flatten()

    # for 2d only
    data = data.reshape(-1, 1)

    mask *= ~np.isnan(data.flatten())
    mask *= data.flatten() != 0.0

    # design matrix
    xx, yy = np.meshgrid(np.arange(0, width), np.arange(0, length))
    xx = np.array(xx, dtype=np.float32).reshape(-1, 1)
    yy = np.array(yy, dtype=np.float32).reshape(-1, 1)
    ones = np.ones(xx.shape, dtype=np.float32)

    # Bilinear
    if order == 1.5:
        G = np.hstack((yy, xx, yy * xx, ones))
    elif order == 2:
        # Quadratic
        G = np.hstack((yy**2, xx**2, yy * xx, yy, xx, ones))

    # estimate ramp
    X = np.dot(np.linalg.pinv(G[mask, :], rcond=1e-15), data[mask, :])
    surface = np.dot(G, X)
    surface = np.array(surface, dtype=data.dtype)

    return surface.reshape(dshape)


def _get_overlay(xr_ds1, xr_ds2):
    S = max(xr_ds1.y.min().values, xr_ds2.y.min().values)
    N = min(xr_ds1.y.max().values, xr_ds2.y.max().values)
    W = max(xr_ds1.x.min().values, xr_ds2.x.min().values)
    E = min(xr_ds1.x.max().values, xr_ds2.x.max().values)
    return S, N, W, E


def _as_bool(mask):
    """Mask values as booleans; NaN and values below 0.5 are False."""
    return np.nan_to_num(np.asarray(mask, dtype=np.float32), nan=0.0) > 0.5


def _get_median_offsets2frames(xr_data_list, xr_mask_list, ix1, ix2,
                               seam_width=30, max_gap=500):
    """
    Offset to add to frame ix2 so that it matches frame ix1.

    Where the two frames have valid pixels in common, the offset is the
    median difference over those pixels. NISAR frames abut rather than
    overlap, and the edge mask removes a band of pixels on both sides of
    the seam, so two frames can have no valid pixel in common. The offset
    is then estimated across the seam: each valid pixel of frame ix2 that
    lies within seam_width pixels of the gap is paired with the nearest
    valid pixel of frame ix1, and the median of the differences is used.

    Returns 0.0, with a warning, if the frames have no valid pixels within
    max_gap pixels of each other.
    """
    S, N, W, E = _get_overlay(xr_data_list[ix1], xr_data_list[ix2])

    def _crop(ix):
        key = list(xr_data_list[ix].data_vars.keys())[0]
        data = xr_data_list[ix][key].sel(y=slice(N, S), x=slice(W, E))
        mask = xr_mask_list[ix].mask.sel(y=slice(N, S), x=slice(W, E))
        return data, mask

    data1, mask1 = _crop(ix1)
    data2, mask2 = _crop(ix2)
    if data1.size == 0 or data2.size == 0:
        LOGGER.warning('Ionosphere frames do not overlap: stitching them '
                       'without an offset')
        return 0.0

    # The frame grids can be shifted by a fraction of a pixel: resample
    # frame ix2 and both masks to the grid of frame ix1 (nearest pixel)
    xcoord = xr_data_list[ix1].x.values
    ycoord = xr_data_list[ix1].y.values
    tolerance = 0.51 * max(abs(float(xcoord[1] - xcoord[0])),
                           abs(float(ycoord[1] - ycoord[0])))
    regrid = dict(method='nearest', tolerance=tolerance)
    data2 = data2.reindex_like(data1, **regrid)
    mask1 = mask1.reindex_like(data1, fill_value=False, **regrid)
    mask2 = mask2.reindex_like(data1, fill_value=False, **regrid)

    arr1 = data1.values
    arr2 = data2.values
    valid1 = np.isfinite(arr1) & _as_bool(mask1.values)
    valid2 = np.isfinite(arr2) & _as_bool(mask2.values)

    common = valid1 & valid2
    if common.any():
        return float(np.median(arr1[common] - arr2[common]))

    if not valid1.any() or not valid2.any():
        LOGGER.warning('No valid ionosphere pixels where the frames '
                       'overlap: stitching them without an offset')
        return 0.0

    # No pixel is valid in both frames: estimate the offset across the seam
    dist, (iy, ix) = scipy.ndimage.distance_transform_edt(
        ~valid1, return_indices=True)
    gap = float(dist[valid2].min())
    if gap > max_gap:
        LOGGER.warning('Ionosphere frames are %.0f pixels apart: stitching '
                       'them without an offset', gap)
        return 0.0
    near = valid2 & (dist <= gap + seam_width)
    offset = float(np.median(arr1[iy[near], ix[near]] - arr2[near]))
    LOGGER.info('Ionosphere frames have no valid pixels in common: offset '
                '%.3f estimated across a %.0f-pixel gap from %d pixels',
                offset, gap, near.sum())
    return offset


def stitch_ionosphere_frames(
    input_iono_files: typing.List[str],
    proj: typing.Optional[str] = "EPSG:4326",
    xres: Optional[float] = None,
    yres: Optional[float] = None,
    direction_N_S: typing.Optional[bool] = True,
    iono_filter: typing.Optional[bool] = True,
    is_nisar_file: typing.Optional[bool] = True,
):

    # Initalize variables for raster attributes
    iono_attr_list = []  # ionosphere raster metadata
    iono_xr_list = []
    mask_xr_list = []

    # Get polarization
    if is_nisar_file:
        pol_dict = {}
        pol_dict["SV"] = "VV"
        pol_dict["SH"] = "HH"
        pol_dict["HHNA"] = "HH"
        strp_fname = input_iono_files[0].split('"')[1]
        basename = os.path.basename(strp_fname)
        file_pol = pol_dict[basename.split("_")[10]]

    # Loop through files
    for iono_file in input_iono_files:
        filename = iono_file.split('"')[1]
        iono_attr_list.append(
            ARIAtools.util.stitch.get_GUNW_attr(
                iono_file, xres=xres, yres=yres, proj=proj
            )
        )

        # 1. Fetch NISAR mask if applicable
        nisar_mask = None
        if is_nisar_file:
            nisar_mask = (
                ARIAtools.util.stitch.get_binary_nisar_mask_from_path(
                    iono_file
                )
            )
            conn_file = NISAR_GUNW_LAYERS["connectedComponents"] % (
                filename, file_pol
            )
        else:
            conn_file = GUNW_LAYERS["connectedComponents"] % filename

        # 2. Load Ionosphere (Mask applied natively during load)
        iono_xr = ARIAtools.util.stitch.get_GUNW_array(
            filename=iono_file,
            proj=proj,
            xres=xres,
            yres=yres,
            nodata=iono_attr_list[-1]["NODATA"],
            as_xarray=True,
            varname="ionosphere",
            mask=nisar_mask,
        ).squeeze()

        # 3. Retrieve nodata value for connectedComponents
        conn_np = osgeo.gdal.Open(conn_file)
        conn_nodata = conn_np.GetRasterBand(1).GetNoDataValue()
        conn_np = None

        # 4. Load connectedComponents (Mask applied natively during load)
        mask_xr = ARIAtools.util.stitch.get_GUNW_array(
            filename=conn_file,
            proj=proj,
            xres=xres,
            yres=yres,
            nodata=conn_nodata,
            as_xarray=True,
            varname="connectedComponents",
            mask=nisar_mask,
        ).squeeze()

        # 5. Create final mask isolating reliable areas (!= 0, -1)
        mask = ~np.isin(mask_xr.connectedComponents.data, [0, -1])
        mask_xr["connectedComponents"].values = mask
        mask_xr = mask_xr.rename_vars({"connectedComponents": "mask"})

        # Interpolate to iono grid
        mask_xr = mask_xr.interp_like(iono_xr)

        iono_xr_list.append(iono_xr)
        mask_xr_list.append(mask_xr)

    # Remove intermediate variables
    iono_xr = None
    mask_xr = None
    mask = None

    # Get SNWE and LATLON_SPACING
    SNWE = np.vstack([d["SNWE"] for d in iono_attr_list])
    LATLON = np.vstack([[d["LAT_SPACING"], d["LON_SPACING"]] for d in iono_attr_list])

    # get sorted indices for frame bounds, from South to North
    sorted_ix = np.argsort(SNWE[:, 0], axis=0)

    if direction_N_S:
        sorted_ix = sorted_ix[::-1]

    # Step 1: adjusted frames using the median offset in the overlap region
    #         by using only reliable areas (connctedComponents != 0)
    for ix1, ix2 in zip(sorted_ix[:-1], sorted_ix[1:]):
        diff = _get_median_offsets2frames(iono_xr_list, mask_xr_list, ix1, ix2)
        if not np.isfinite(diff):
            # adding NaN would erase the whole frame
            LOGGER.warning('Could not estimate the ionosphere offset '
                           'between frames: stitching them without one')
            diff = 0.0
        get_key = list(iono_xr_list[ix2].data_vars.keys())[0]
        iono_xr_list[ix2][get_key] += diff

    # Step 2: Merged ionosphere and mask datasets
    data_list = [d[list(d.data_vars.keys())[0]].data for d in iono_xr_list]
    mask_list = [d.mask.data for d in mask_xr_list]

    if len(data_list) == 1:
        # Bypass combine_data_to_single for single frames
        combined_iono = (data_list[0], SNWE[0].tolist(), LATLON[0].tolist())
        combined_mask = (mask_list[0], SNWE[0].tolist(), LATLON[0].tolist())
    else:
        combined_iono = ARIAtools.util.stitch.combine_data_to_single(
            data_list,
            SNWE.tolist(),
            LATLON.tolist(),
            method="mean",
            latlon_step=LATLON[0, :].tolist(),
        )

        combined_mask = ARIAtools.util.stitch.combine_data_to_single(
            mask_list,
            SNWE.tolist(),
            LATLON.tolist(),
            method="min",
            latlon_step=LATLON[0, :].tolist(),
        )

    # Step 3: Fit quadratic surface
    combined_iono_arr = combined_iono[0].copy()
    # Mask combined_iono before surface fitting
    mask = ~np.nan_to_num(combined_mask[0], 0).astype(np.bool_)
    combined_iono_arr[mask] = np.nan
    if (
        (iono_filter and is_nisar_file)
        or not is_nisar_file
    ):
        # Get surface
        surface = fit_surface(combined_iono_arr)
        surface = np.ma.masked_array(surface, mask=np.isnan(combined_iono[0]))
        combined_iono_arr = surface.filled(fill_value=0.0)
        del surface

    # combine_data_to_single returns float64: keep stitched and
    # single-frame outputs in float32
    combined_iono_arr = combined_iono_arr.astype(np.float32)

    return combined_iono_arr, combined_iono[1], combined_iono[2]


# MAIN


def export_ionosphere(
    input_iono_files: typing.List[str],
    arrres: typing.List[float],
    epsg: typing.Optional[str] = "EPSG:4326",
    output_iono: typing.Optional[str] = "./ionosphere",
    output_format: typing.Optional[str] = "ISCE",
    bounds: typing.Optional[tuple] = None,
    clip_json: typing.Optional[str] = None,
    mask_file: typing.Optional[str] = None,
    iono_filter: typing.Optional[bool] = False,
    is_nisar_file: typing.Optional[bool] = False,
    verbose: typing.Optional[bool] = False,
    overwrite: typing.Optional[bool] = True,
) -> None:

    if output_format == "VRT":
        output_format = "ENVI"

    # Outputs
    output_iono = pathlib.Path(output_iono).absolute()
    if not output_iono.parent.exists():
        output_iono.parent.mkdir()

    # create temp files
    temp_iono_out = output_iono.parent / ("temp_" + output_iono.name)

    # Process single frames and stitched frames identically
    # to ensure consistent quadratic surface fitting and masking.
    (combined_iono, snwe, latlon_spacing) = stitch_ionosphere_frames(
        input_iono_files,
        xres=arrres[0],
        yres=arrres[1],
        proj=epsg,
        direction_N_S=True,
        iono_filter=iono_filter,
        is_nisar_file=is_nisar_file,
    )

    # Invert phase to match date2_date1 convention
    if is_nisar_file:
        combined_iono = combined_iono * -1

    ARIAtools.util.stitch.write_GUNW_array(
        temp_iono_out,
        combined_iono,
        snwe,
        format=output_format,
        epsg=epsg,
        verbose=verbose,
        update_mode=overwrite,
        add_vrt=True,
        nodata=0.0,
    )

    # Crop
    if verbose:
        LOGGER.info(f"Cropping to {bounds}")

    if overwrite:
        if verbose:
            LOGGER.info(f"Removing {output_iono}")
        output_iono.unlink(missing_ok=True)

    # Crop via intermediate GTiff
    tmp_tif = str(output_iono) + ".tmp.tif"
    if os.path.exists(tmp_tif):
        os.remove(tmp_tif)

    ds = osgeo.gdal.Warp(
        tmp_tif,
        str(temp_iono_out.with_suffix(".vrt")),
        format="GTiff",
        cutlineDSName=clip_json,
        xRes=arrres[0],
        yRes=arrres[1],
        targetAlignedPixels=True,
        dstSRS=epsg,
        outputBounds=bounds,
        multithread=False,
        options=['-overwrite']
    )
    ds = None

    # Clean destination output before Translate
    for suffix in [None, ".vrt", ".xml", ".hdr", ".aux.xml"]:
        target = output_iono if suffix is None else output_iono.with_suffix(suffix)
        if target.exists():
            target.unlink()

    osgeo.gdal.Translate(str(output_iono), tmp_tif, format=output_format)
    if os.path.exists(tmp_tif):
        os.remove(tmp_tif)

    # Fill NoData using nearest neighbor interpolation
    if not is_nisar_file:
        ds = osgeo.gdal.Open(str(output_iono), osgeo.gdal.GA_Update)
        band = ds.GetRasterBand(1)
        osgeo.gdal.FillNodata(
            targetBand=band, maskBand=None, maxSearchDist=100,
            smoothingIterations=0
        )
        band = None
        ds = None

    # Update VRT
    if verbose:
        LOGGER.info(f'Writing {output_iono}, {output_iono.with_suffix(".vrt")}')
    vrt_opts = osgeo.gdal.TranslateOptions(format='VRT', noData=0.0)
    osgeo.gdal.Translate(
        str(output_iono.with_suffix('.vrt')), str(output_iono), options=vrt_opts
    )

    # Remove temp files
    for suffix in [None, ".vrt", ".xml", ".hdr", ".aux.xml"]:
        target = temp_iono_out if suffix is None else temp_iono_out.with_suffix(suffix)
        if target.exists():
            target.unlink()

    # Mask
    if mask_file is not None:
        if isinstance(mask_file, str):
            mask = osgeo.gdal.Open(mask_file)
        else:
            # for osgeo.gdal instance, from prep_mask
            mask = mask_file

        mask_array = mask.ReadAsArray()
        array = ARIAtools.util.stitch.get_GUNW_array(
            str(output_iono.with_suffix(".vrt")), proj=epsg
        )
        update_array = mask_array * array

        update_file = osgeo.gdal.Open(str(output_iono), osgeo.gdal.GA_Update)
        update_file = update_file.GetRasterBand(1).WriteArray(update_array)
        update_file = None
