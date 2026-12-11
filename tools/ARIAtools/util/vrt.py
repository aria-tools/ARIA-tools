# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Author: Simran Sangha & David Bekaert
# Copyright (c) 2023, by the California Institute of Technology. ALL RIGHTS
# RESERVED. United States Government Sponsorship acknowledged.
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
import os
import glob
import scipy
import copy
import numpy as np
import logging
import decimal
import osgeo
import warnings

import ARIAtools.constants

LOGGER = logging.getLogger(__name__)

osgeo.gdal.UseExceptions()
# Suppress warnings
osgeo.gdal.PushErrorHandler('CPLQuietErrorHandler')

# Save file with gdal


def renderVRT(
        fname, data_lyr, geotrans=None, drivername='ENVI',
        gdal_fmt='float32', proj=None, nodata=None, verbose=False):
    """Exports raster and renders corresponding VRT file."""
    GDAL_MAP = {
        'byte': 1, 'int16': 3, 'int32': 5, 'float32': 6, 'float64': 7,
        'cfloat32': 10, 'cfloat64': 11}

    gdalfile = osgeo.gdal.GetDriverByName(drivername).Create(
        fname, data_lyr.shape[1], data_lyr.shape[0], 1, GDAL_MAP[gdal_fmt])

    gdalfile.GetRasterBand(1).WriteArray(data_lyr)

    # If user wishes to update geotrans.
    if geotrans:
        gdalfile.SetGeoTransform(geotrans)

    # If user wishes to update projection.
    if proj:
        gdalfile.SetProjection(proj)

    translate_options_dict = {'format': 'VRT'}
    # If user wishes to set nodata val.
    if nodata is not None:
        gdalfile.GetRasterBand(1).SetNoDataValue(nodata)
        translate_options_dict['noData'] = nodata

    # Finalize VRT
    translate_options = osgeo.gdal.TranslateOptions(**translate_options_dict)
    vrt_ds = osgeo.gdal.Translate(
        fname + '.vrt', gdalfile, options=translate_options
    )
    
    # --- CLOSE EVERYTHING ---
    vrt_ds = None    # Close the translated VRT object
    gdalfile = None  # Close the source ENVI/raster object
    
    return


# Resample raster
def resampleRaster(
        fname, multilooking, bounds, prods_TOTbbox, rankedResampling=False,
        outputFormat='ENVI', num_threads='2'):
    """Resample rasters and update corresponding VRTs."""
    # Get datasource name (inputname)
    if os.path.exists(fname.split('.vrt')[0]):
        inputname = fname
    else:
        fname += '.vrt'
        # Explicitly close
        ds = osgeo.gdal.Open(fname, osgeo.gdal.GA_ReadOnly)
        inputname = ds.GetFileList()[-1]
        ds = None

    # Access original shape
    with osgeo.gdal.config_options({"GDAL_NUM_THREADS": num_threads}):
        warp_options = osgeo.gdal.WarpOptions(
            format="MEM", cutlineDSName=prods_TOTbbox, outputBounds=bounds,
            multithread=False)
        ds = osgeo.gdal.Warp('', fname, options=warp_options)
        # Get output res
        arrres = [abs(ds.GetGeoTransform()[1]) * multilooking,
                  abs(ds.GetGeoTransform()[-1]) * multilooking]
        ds = None

    # Get geotrans/proj
    with osgeo.gdal.config_options({"GDAL_NUM_THREADS": num_threads}):
        warp_options = osgeo.gdal.WarpOptions(
            format="MEM", cutlineDSName=prods_TOTbbox, outputBounds=bounds,
            xRes=arrres[0], yRes=arrres[1], targetAlignedPixels=True,
            resampleAlg='near', multithread=False)
        ds = osgeo.gdal.Warp('', fname, options=warp_options)
        geotrans = ds.GetGeoTransform()
        proj = ds.GetProjection()
        ds = None

    # Use pixel function to downsample connected components/unw files
    # based off of frequency of connected components in each window
    if fname.split('/')[-2] == 'connectedComponents' \
            or fname.split('/')[-2] == 'unwrappedPhase':

        # Resample unw phase based off of mode of connected components
        fnameunw = os.path.join(
            '/'.join(fname.split('/')[:-2]), 'unwrappedPhase',
            ''.join(fname.split('/')[-1]).split('.vrt')[0])

        fnameconcomp = os.path.join(
            '/'.join(fname.split('/')[:-2]), 'connectedComponents',
            ''.join(fname.split('/')[-1]).split('.vrt')[0])

        if rankedResampling:
            # open connected components/unw files
            ds_concomp = osgeo.gdal.Open(fnameconcomp)
            ds_concomp_nodata = ds_concomp.GetRasterBand(1).GetNoDataValue()
            ds_concomp = ds_concomp.ReadAsArray()
            ds_concomp = np.ma.masked_where(
                ds_concomp == ds_concomp_nodata, ds_concomp)
            np.ma.set_fill_value(ds_concomp, ds_concomp_nodata)

            ds_unw = osgeo.gdal.Open(fnameunw)
            ds_unw_nodata = ds_unw.GetRasterBand(1).GetNoDataValue()
            ds_unw = ds_unw.ReadAsArray()
            ds_unw = np.ma.masked_where(
                ds_unw == ds_unw_nodata, ds_unw)
            np.ma.set_fill_value(ds_unw, ds_unw_nodata)

            unwmap = []
            for row in range(multilooking, (ds_unw.shape[0]) + multilooking,
                             multilooking):
                unwmap_row = []
                for column in range(multilooking,
                                    (ds_unw.shape[1]) + multilooking,
                                    multilooking):
                    # get subset values
                    subset_concomp = ds_concomp[
                        row - multilooking:row, column - multilooking:column]
                    subset_unw = ds_unw[
                        row - multilooking:row, column - multilooking:column]
                    concomp_mode = scipy.stats.mode(
                        subset_concomp.flatten()).mode[0]

                    # average only phase values coinciding with concomp mode
                    subset_concomp = np.where(
                        subset_concomp != concomp_mode, 0, 1)
                    subset_unw = subset_unw * subset_concomp

                    # assign downsampled pixel values
                    unwmap_row.append(subset_unw.mean())
                unwmap.append(unwmap_row)

            # finalize unw array
            unwmap = np.array(unwmap)

            # finalize unw array shape
            indx0 = int(decimal.Decimal(
                ds_unw.shape[0] / multilooking).quantize(
                    0, decimal.ROUND_HALF_UP))
            indx1 = int(decimal.Decimal(
                ds_unw.shape[1] / multilooking).quantize(
                    0, decimal.ROUND_HALF_UP))
            unwmap = unwmap[0:indx0, 0:indx1]
            unwmap = np.ma.masked_invalid(unwmap)
            np.ma.set_fill_value(unwmap, ds_unw_nodata)

            # Clear variable
            ds_unw = None

            # unwphase
            renderVRT(
                fnameunw, unwmap.filled(), geotrans=geotrans,
                drivername=outputFormat, gdal_fmt='float32', proj=proj,
                nodata=ds_unw_nodata)

            # temp workaround for gdal bug
            try:
                # Assign and close
                ds_check = osgeo.gdal.Open(fnameunw, osgeo.gdal.GA_ReadOnly)
                ds_check = None

            except RuntimeError:
                for f in glob.glob(fnameunw + "*"):
                    os.remove(f)

                unwmap[0, 0] = unwmap[0, 0] - 1e-6
                renderVRT(
                    fnameunw, unwmap.filled(), geotrans=geotrans,
                    drivername=outputFormat, gdal_fmt='float32', proj=proj,
                    nodata=ds_unw_nodata)

            # Resample connected components
            with osgeo.gdal.config_options({"GDAL_NUM_THREADS": num_threads}):
                warp_options = osgeo.gdal.WarpOptions(
                    format=outputFormat, cutlineDSName=prods_TOTbbox,
                    outputBounds=bounds, xRes=arrres[0], yRes=arrres[1],
                    targetAlignedPixels=True, resampleAlg='mode',
                    multithread=False,
                    options=['-overwrite'])
                osgeo.gdal.Warp(
                    fnameconcomp, fnameconcomp, options=warp_options)

                # update VRT
                vrt_options = osgeo.gdal.BuildVRTOptions(
                    options=['-overwrite'])
                osgeo.gdal.BuildVRT(
                    fnameconcomp + '.vrt', fnameconcomp, options=vrt_options)

        # Default: resample unw phase with gdal average algorithm
        else:
            ds = osgeo.gdal.Open(fnameunw, osgeo.gdal.GA_ReadOnly)
            ds_unw_nodata = ds.GetRasterBand(1).GetNoDataValue()
            ds = None

            # Resample unwphase
            with osgeo.gdal.config_options({"GDAL_NUM_THREADS": num_threads}):
                warp_options = osgeo.gdal.WarpOptions(
                    format=outputFormat, cutlineDSName=prods_TOTbbox,
                    outputBounds=bounds, xRes=arrres[0], yRes=arrres[1],
                    targetAlignedPixels=True, resampleAlg='average',
                    multithread=False,
                    options=['-overwrite'])
                osgeo.gdal.Warp(fnameunw, fnameunw, options=warp_options)

            # update VRT
            vrt_options = osgeo.gdal.BuildVRTOptions(options=['-overwrite'])
            osgeo.gdal.BuildVRT(
                fnameunw + '.vrt', fnameunw, options=vrt_options)

            # temp workaround for gdal bug
            try:
                # Assign and close
                ds_check = osgeo.gdal.Open(fnameunw, osgeo.gdal.GA_ReadOnly)
                ds_check = None

            except RuntimeError:
                unwmap = np.fromfile(fnameunw, dtype=np.float32).reshape(
                    ds.GetRasterBand(1).ReadAsArray().shape)

                for f in glob.glob(fnameunw + "*"):
                    os.remove(f)

                unwmap[0, 0] = unwmap[0, 0] - 1e-6
                renderVRT(
                    fnameunw, unwmap, geotrans=geotrans,
                    drivername=outputFormat, gdal_fmt='float32', proj=proj,
                    nodata=ds_unw_nodata)

            # Resample connected components
            with osgeo.gdal.config_options({"GDAL_NUM_THREADS": num_threads}):
                warp_options = osgeo.gdal.WarpOptions(
                    format=outputFormat, cutlineDSName=prods_TOTbbox,
                    outputBounds=bounds, xRes=arrres[0], yRes=arrres[1],
                    targetAlignedPixels=True, resampleAlg='near',
                    multithread=False, options=['-overwrite'])
                osgeo.gdal.Warp(
                    fnameconcomp, fnameconcomp, options=warp_options)

            # update VRT
            vrt_options = osgeo.gdal.BuildVRTOptions(options=['-overwrite'])
            osgeo.gdal.BuildVRT(
                fnameconcomp + '.vrt', fnameconcomp, options=vrt_options)

    # Resample all other files with lanczos
    else:
        # Resample raster
        with osgeo.gdal.config_options({"GDAL_NUM_THREADS": num_threads}):
            warp_options = osgeo.gdal.WarpOptions(
                format=outputFormat, cutlineDSName=prods_TOTbbox,
                outputBounds=bounds, xRes=arrres[0], yRes=arrres[1],
                targetAlignedPixels=True, resampleAlg='lanczos',
                multithread=False, options=['-overwrite'])
            osgeo.gdal.Warp(fname, inputname, options=warp_options)

    if outputFormat != 'VRT':
        # update VRT
        vrt_options = osgeo.gdal.BuildVRTOptions(options=['-overwrite'])
        osgeo.gdal.BuildVRT(fname + '.vrt', fname, options=vrt_options)
    return


# Average rasters
def rasterAverage(
        outname, product_dict, bounds, prods_TOTbbox, arrres,
        outputFormat='ENVI', thresh=None, proj='EPSG:4326'):
    """Generate average of rasters.
    
    Parameters
    ----------
    proj : str
        Target projection EPSG code (default 'EPSG:4326' for lat/lon).
        Required to handle NISAR data which is in UTM projection.
    """
    # Make average raster
    # Delete existing average raster file
    for i in glob.glob(outname + '*'):
        os.remove(i)

    # Initialize sum and count arrays
    sum_arr = None
    count_arr = None
    ref_geotrans = None
    ref_proj = None
    ref_nodata = None

    # Iterate through all layers
    for i in enumerate(product_dict):
        # Handle case where product_dict entries are lists (e.g., ['path'])
        # For multi-frame products, build VRT mosaic first
        if isinstance(i[1], list):
            if len(i[1]) > 1:
                # Multi-frame: build VRT mosaic to stitch frames
                file_path = osgeo.gdal.BuildVRT('', i[1])
            else:
                file_path = i[1][0]
        else:
            file_path = i[1]
        
        # Warp to target projection (important for NISAR which is in UTM)
        warp_options = osgeo.gdal.WarpOptions(
            format="MEM", cutlineDSName=prods_TOTbbox, outputBounds=bounds,
            xRes=arrres[0], yRes=arrres[1], targetAlignedPixels=True,
            dstSRS=proj, multithread=False)
            
        # Warp and read data
        ds_warp = osgeo.gdal.Warp('', file_path, options=warp_options)
        if ds_warp is None:
            LOGGER.warning('Failed to warp %s', file_path)
            continue
            
        nodata_value = ds_warp.GetRasterBand(1).GetNoDataValue()
        warp_arr = ds_warp.ReadAsArray()
        
        # Store reference metadata from warped result (in target projection)
        if ref_geotrans is None:
            ref_geotrans = ds_warp.GetGeoTransform()
            ref_proj = ds_warp.GetProjection()
            ref_nodata = nodata_value
        
        ds_warp = None

        # Create valid data mask - handle NaN nodata (nan==nan is False)
        if nodata_value is not None and np.isnan(nodata_value):
            valid_mask = ~np.isnan(warp_arr)
        else:
            valid_mask = warp_arr != nodata_value
        
        # Replace invalid values with 0 for summing
        data_for_sum = np.where(valid_mask, warp_arr, 0)

        # Initialize or accumulate
        if sum_arr is None:
            sum_arr = data_for_sum.astype(np.float64)
            count_arr = valid_mask.astype(np.int32)
        else:
            sum_arr += data_for_sum
            count_arr += valid_mask.astype(np.int32)

    # Compute mean where we have valid data
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        # Avoid division by zero
        arr_mean = np.where(count_arr > 0, sum_arr / count_arr, np.nan)
    
    arr_mean = arr_mean.astype(np.float32)

    # Mask using specified raster threshold
    if thresh:
        arr_mean = np.where(arr_mean < float(thresh), 0, 1)

    # Save result
    renderVRT(
        outname, arr_mean, geotrans=ref_geotrans,
        drivername=outputFormat, gdal_fmt='float32',
        proj=ref_proj, nodata=ref_nodata)

    return arr_mean


# Perform initial layer, product, and correction sanity checks
def layerCheck(
        products, layers, nc_version, tropo_models,
        extract_or_ts):
    """Check if any conflicts between netcdf versions and expected layers."""
    # track if product stack is NISAR GUNW or not
    is_nisar_file = False
    track_fileext = products[0]['unwrappedPhase'][0]
    if len(track_fileext.split('.h5')) > 1:
        is_nisar_file = True

    # Ignore productBoundingBoxes & pair-names, they are not raster layers
    IGNORE_LAYERS = [
        'productBoundingBox', 'productBoundingBoxFrames', 'pair_name']

    # TODO Comment on tropo layers???
    RAIDER_TROPO_LAYERS = ['troposphereWet', 'troposphereHydrostatic']

    # Check all available layers in stack
    products = [list(i.keys()) for i in products]
    products = [
        [sub for sub in i if sub not in IGNORE_LAYERS] for i in products]
    all_valid_layers = list(set.union(*map(set, products)))
    all_valid_layers = list(set(all_valid_layers))

    # track tropo model names
    model_names = [i.split('_')[-1] for i in all_valid_layers if '_' in i]
    model_names = list(set(model_names))
    all_valid_layers = [i.split('_')[0] for i in all_valid_layers]
    tropo_total = False

    # If valid argument for tropo models passed, parse to list
    if isinstance(tropo_models, str):
        if tropo_models.lower() == 'all':
            LOGGER.info('All available tropo models are to be extracted')
            tropo_models = copy.deepcopy(
                ARIAtools.constants.ARIA_TROPO_INTERNAL)
        else:
            tropo_models = list(tropo_models.split(','))
            tropo_models = [i.replace(' ', '') for i in tropo_models]
        model_names = list(
            set.intersection(*map(set, [model_names, tropo_models])))

        if not is_nisar_file:
            for i in tropo_models:
                if i not in model_names:
                    LOGGER.warning('%s tropo model not found in product', i)
                else:
                    LOGGER.info('Generating tropo model %s', i)

    else:
        model_names = []

    # If specified, extract all layers
    if layers:
        if layers.lower() == 'all':
            LOGGER.info('All layers are to be extracted, pass all keys.')
            layers = copy.deepcopy(all_valid_layers)
            if set(RAIDER_TROPO_LAYERS).issubset(all_valid_layers):
                tropo_total = True

        # If valid argument for input layers passed, parse to list
        if isinstance(layers, str):
            layers = list(layers.split(','))
            layers = [i.replace(' ', '') for i in layers]
        if 'troposphereTotal' in layers and \
                set(RAIDER_TROPO_LAYERS).issubset(all_valid_layers) and \
                (model_names != [] or is_nisar_file):
            tropo_total = True

    # differentiate between extract and TS pipeline
    # extract pipeline
    if extract_or_ts == 'extract':
        if not layers:
            LOGGER.info(
                'No layers specified; only creating bounding box shapes')
            return [], [], []

        else:
            layers = [i.replace(' ', '') for i in layers]

    # TS pipeline
    if extract_or_ts == 'tssetup':
        if layers:
            # remove layers already generated in default TS workflow
            layers = [i for i in layers if i not in
                      ARIAtools.constants.ARIA_STANDARD_LAYERS]

        else:
            layers = []

    # pass intersection of valid layers and track invalid requests
    layer_reject = list(
        set.symmetric_difference(*map(set, [all_valid_layers, layers])))

    layer_reject = list(
        set.intersection(*map(set, [layer_reject, RAIDER_TROPO_LAYERS])))

    # only report layers which user requested
    layer_reject = list(
        set.intersection(*map(set, [layer_reject, layers])))
    layers = list(set.intersection(*map(set, [layers, all_valid_layers])))

    if layer_reject != []:
        LOGGER.warning(
            f'User-requested layers {layer_reject} cannot be extracted as '
            'they are not common to all products. Consider fixing input '
            f'"-nc_version {nc_version}" constraint to filter older product '
            'variants')

    # if specified, determine if computation of
    # total tropospheric is possible
    if tropo_total:
        if not set(RAIDER_TROPO_LAYERS).issubset(all_valid_layers):
            LOGGER.warning(
                'User-requested computation of raider-derived total '
                'troposphere "-l troposphereTotal" is not possible as tropo '
                'component layers are not common to all products.')
            tropo_total = False

        if model_names == [] and not is_nisar_file:
            LOGGER.warning(
                'Extraction of raider-derived troposphere layers is not '
                'possible as specified tropo model name(s) '
                f'"-tm {tropo_models}" is not valid.')
            tropo_total = False

    return layers, tropo_total, model_names


def get_basic_attrs(fname):
    """Access product dimensions and nodata values."""
    data_set = osgeo.gdal.Open(fname)
    width = data_set.RasterXSize
    height = data_set.RasterYSize
    geo_trans = data_set.GetGeoTransform()
    proj = data_set.GetProjection()

    band = data_set.GetRasterBand(1)
    no_data = band.GetNoDataValue()

    if no_data is None:
        float_types = (
            osgeo.gdal.GDT_Float32,
            osgeo.gdal.GDT_Float64,
            osgeo.gdal.GDT_CFloat32,
            osgeo.gdal.GDT_CFloat64,
        )
        no_data = np.nan if band.DataType in float_types else 0

    band = None
    data_set = None
    return width, height, geo_trans, proj, no_data


def dim_check(ref_arr, prod_arr):
    """Check dimensions between successive products"""
    # Access respective dimensions and geotrans from inputs
    ref_wid = ref_arr[0]
    ref_hgt = ref_arr[1]
    ref_geotrans = ref_arr[2]
    prev_outname = ref_arr[3]
    prod_wid = prod_arr[0]
    prod_hgt = prod_arr[1]
    prod_geotrans = prod_arr[2]
    outname = prod_arr[3]

    if (ref_wid != prod_wid) or (ref_hgt != prod_hgt):
        raise Exception(
            f'Inconsistent product dims between products {prev_outname} and '
            f'{outname}: check respective width ({ref_wid}, {prod_wid}) '
            f'and height ({ref_hgt}, {prod_hgt}) and geotrans '
            f'({ref_geotrans}, {prod_geotrans})')
    return


# Helper to check heights safely
def get_hgt_meta(fname, field):
    ds = osgeo.gdal.Open(fname)
    val = ds.GetMetadataItem(field)
    ds = None # Close immediately

    return val


def debias_s1_metadata_frames(
        metadata_arr, out_dir, ifg, proj, hgt_field,
        offset_threshold=1.0, min_overlap_pixels=50):
    """De-bias S1 geometry frames when large inter-frame offsets occur."""
    if len(metadata_arr) <= 1:
        return metadata_arr, []

    frame_grids = []
    for idx, src_subds in enumerate(metadata_arr):
        ds_probe = osgeo.gdal.Open(src_subds, osgeo.gdal.GA_ReadOnly)
        if ds_probe is None:
            return metadata_arr, []
        src_nodata = ds_probe.GetRasterBand(1).GetNoDataValue()
        src_proj = ds_probe.GetProjection() or proj
        ds_probe = None

        warp_opts = osgeo.gdal.WarpOptions(
            format='MEM',
            dstSRS=src_proj,
            dstNodata=np.nan,
            multithread=False,
        )
        ds_mem = osgeo.gdal.Warp('', src_subds, options=warp_opts)
        if ds_mem is None:
            return metadata_arr, []
        arr = ds_mem.ReadAsArray().astype(np.float64)
        gt = ds_mem.GetGeoTransform()
        w = ds_mem.RasterXSize
        h = ds_mem.RasterYSize
        ds_mem = None

        if arr.ndim == 2:
            arr = arr[np.newaxis, ...]
        arr[~np.isfinite(arr)] = np.nan
        if src_nodata is not None and np.isfinite(src_nodata):
            arr[np.isclose(arr, float(src_nodata))] = np.nan
        arr[np.isclose(arr, 0.0)] = np.nan

        frame_grids.append({
            'index': idx,
            'source': src_subds,
            'arr': arr,
            'gt': gt,
            'proj': src_proj,
            'width': w,
            'height': h,
            'offset': 0.0,
        })

    def _south_lat(item):
        gt_i = item['gt']
        y_edge = gt_i[3] + gt_i[5] * item['height']
        return min(gt_i[3], y_edge)

    ordered = sorted(frame_grids, key=_south_lat)
    any_adjusted = False

    for prev_item, curr_item in zip(ordered[:-1], ordered[1:]):
        p_gt = prev_item['gt']
        c_gt = curr_item['gt']
        if (p_gt[1] <= 0 or p_gt[5] >= 0 or c_gt[1] <= 0 or c_gt[5] >= 0
                or not np.isclose(p_gt[1], c_gt[1], rtol=1e-4, atol=1e-7)
                or not np.isclose(p_gt[5], c_gt[5], rtol=1e-4, atol=1e-7)):
            continue

        dx = p_gt[1]
        dy = p_gt[5]
        p_w, p_s = p_gt[0], p_gt[3] + p_gt[5] * prev_item['height']
        p_e, p_n = p_gt[0] + p_gt[1] * prev_item['width'], p_gt[3]

        c_w, c_s = c_gt[0], c_gt[3] + c_gt[5] * curr_item['height']
        c_e, c_n = c_gt[0] + c_gt[1] * curr_item['width'], c_gt[3]

        ov_w = max(p_w, c_w)
        ov_e = min(p_e, c_e)
        ov_s = max(p_s, c_s)
        ov_n = min(p_n, c_n)

        if ov_e <= ov_w or ov_n <= ov_s:
            continue

        p_x0 = max(0, int(np.floor((ov_w - p_w) / dx)))
        p_x1 = min(prev_item['width'], int(np.ceil((ov_e - p_w) / dx)))
        p_y0 = max(0, int(np.floor((p_n - ov_n) / abs(dy))))
        p_y1 = min(prev_item['height'], int(np.ceil((p_n - ov_s) / abs(dy))))

        c_x0 = max(0, int(np.floor((ov_w - c_w) / dx)))
        c_x1 = min(curr_item['width'], int(np.ceil((ov_e - c_w) / dx)))
        c_y0 = max(0, int(np.floor((c_n - ov_n) / abs(dy))))
        c_y1 = min(curr_item['height'], int(np.ceil((c_n - ov_s) / abs(dy))))

        ny_ov = min(p_y1 - p_y0, c_y1 - c_y0)
        nx_ov = min(p_x1 - p_x0, c_x1 - c_x0)
        if ny_ov <= 0 or nx_ov <= 0:
            continue

        prev_b1 = prev_item['arr'][0, p_y0:p_y0 + ny_ov, p_x0:p_x0 + nx_ov]
        curr_b1 = curr_item['arr'][0, c_y0:c_y0 + ny_ov, c_x0:c_x0 + nx_ov]
        valid = np.isfinite(prev_b1) & np.isfinite(curr_b1)

        if int(np.sum(valid)) >= min_overlap_pixels:
            delta = float(np.nanmean(prev_b1[valid] - curr_b1[valid]))
            if abs(delta) >= offset_threshold:
                curr_item['offset'] = delta
                curr_item['arr'] = curr_item['arr'] + delta
                any_adjusted = True
                LOGGER.warning(
                    'Large metadata offset detected (%.4f deg >= %.4f deg); '
                    'de-biasing frame %d for %s',
                    delta,
                    offset_threshold,
                    curr_item['index'],
                    ifg,
                )

    if not any_adjusted:
        return metadata_arr, []

    adj_sources = []
    temp_paths = []
    gtiff_drv = osgeo.gdal.GetDriverByName('GTiff')
    hgt_meta = (
        get_hgt_meta(metadata_arr[0], hgt_field)
        if hgt_field is not None
        else None
    )

    for item in frame_grids:
        if item['offset'] == 0.0:
            adj_sources.append(item['source'])
            continue

        tif_path = os.path.join(
            out_dir, f"temp_{ifg}_debias_f{item['index']:02d}.tif"
        )
        vrt_path = tif_path + '.vrt'
        for path_to_rm in (tif_path, vrt_path):
            if os.path.exists(path_to_rm):
                os.remove(path_to_rm)

        nbands, h, w = item['arr'].shape
        ds_out = gtiff_drv.Create(
            tif_path, w, h, nbands, osgeo.gdal.GDT_Float32
        )
        ds_out.SetGeoTransform(item['gt'])
        ds_out.SetProjection(item['proj'])
        for b_idx in range(nbands):
            band = ds_out.GetRasterBand(b_idx + 1)
            band.WriteArray(item['arr'][b_idx].astype(np.float32))
            band.SetNoDataValue(np.nan)
            band.FlushCache()
        ds_out = None

        ds_vrt = osgeo.gdal.BuildVRT(vrt_path, [tif_path], srcNodata=np.nan)
        if ds_vrt is not None:
            if hgt_field is not None and hgt_meta:
                ds_vrt.SetMetadataItem(hgt_field, hgt_meta)
            ds_vrt.FlushCache()
        ds_vrt = None

        adj_sources.append(vrt_path)
        temp_paths.extend([tif_path, vrt_path])

    return adj_sources, temp_paths
