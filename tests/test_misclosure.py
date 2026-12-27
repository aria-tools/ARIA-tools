"""Tests for ariaMisclosure.py and ARIAtools.stack, on a small synthetic stack.

Usage:
  pytest tests/test_misclosure.py -v
"""

import os
import subprocess
import sys
import types

import matplotlib.pyplot as plt
import numpy as np
import osgeo.gdal
import osgeo.osr
import pytest

import ARIAtools.stack

plt.switch_backend('Agg')

NX, NY = 12, 10
GEOTRANS = (10., 0.01, 0., 50., 0., -0.01)
EPOCHS = ['20200101', '20200113', '20200125', '20200206', '20200218']
REF = (2, 2)
SCRIPT = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), '..', 'tools', 'bin',
    'ariaMisclosure.py')


def signal():
    """Misclosure added to the longest pair of each triplet."""
    return np.tile(np.arange(NX, dtype='float32') * 0.1, (NY, 1))


def write_layer(workdir, layer, stack_name, images):
    """Write one file per pair, and the stack VRT as ariaTSsetup.py does."""
    srs = osgeo.osr.SpatialReference()
    srs.ImportFromEPSG(4326)
    (workdir / layer).mkdir()
    (workdir / 'stack').mkdir(exist_ok=True)

    bands = ''
    for band, (pair, image) in enumerate(sorted(images.items()), start=1):
        fname = str(workdir / layer / pair)
        ds = osgeo.gdal.GetDriverByName('ENVI').Create(
            fname, NX, NY, 1, osgeo.gdal.GDT_Float32)
        ds.SetProjection(srs.ExportToWkt())
        ds.SetGeoTransform(GEOTRANS)
        ds.GetRasterBand(1).WriteArray(image)
        ds = None
        ds = osgeo.gdal.Translate(fname + '.vrt', fname, format='VRT')
        ds = None
        source = f'../{layer}/{pair}.vrt'
        bands += f'''<VRTRasterBand dataType="Float32" band="{band}">
            <NoDataValue>0.0</NoDataValue>
            <SimpleSource>
            <SourceFilename relativeToVRT="1">{source}</SourceFilename>
            <SourceBand>1</SourceBand>
            </SimpleSource></VRTRasterBand>'''

    stack_file = workdir / 'stack' / (stack_name + '.vrt')
    stack_file.write_text(
        f'<VRTDataset rasterXSize="{NX}" rasterYSize="{NY}">'
        f'<SRS>EPSG:4326</SRS>'
        f'<GeoTransform>{",".join(map(str, GEOTRANS))}</GeoTransform>'
        f'{bands}</VRTDataset>')
    return str(stack_file)


@pytest.fixture
def stack_file(tmp_path):
    """Five epochs, with pairs of 12 and 24 days: three triplets."""
    rng = np.random.default_rng(0)
    phase = [rng.normal(size=(NY, NX)).astype('float32') for _ in EPOCHS]
    unw, coh = {}, {}
    for i in range(len(EPOCHS)):
        for j in range(i + 1, min(i + 3, len(EPOCHS))):
            image = phase[j] - phase[i]
            if j - i == 2:
                image = image - signal()
            # no-data border
            image[[0, -1], :] = 0
            image[:, [0, -1]] = 0
            pair = f'{EPOCHS[j]}_{EPOCHS[i]}'
            unw[pair] = image
            coh[pair] = np.full((NY, NX), 0.9, dtype='float32')
    write_layer(tmp_path, 'coherence', 'cohStack', coh)
    yield write_layer(tmp_path, 'unwrappedPhase', 'unwrapStack', unw)
    plt.close('all')


@pytest.fixture
def stack(stack_file, tmp_path):
    """Stack with the misclosure computed."""
    data = ARIAtools.stack.Stack(stack_file, workdir=str(tmp_path / 'out'))
    data.createTriplets()
    data.computeMisclosure(refXY=REF, refLoLa=[None, None])
    return data


@pytest.mark.parametrize('options', [
    [],
    ['-refX', '2', '-refY', '2', '--queryX', '5', '--queryY', '5',
     '--plot-pairs', '--plot-triplets', '--plot-time-intervals'],
])
def test_command(stack_file, tmp_path, options):
    """The command runs and writes its maps, with and without a query point."""
    workdir = tmp_path / 'out'
    env = dict(os.environ, MPLBACKEND='Agg')
    result = subprocess.run(
        [sys.executable, SCRIPT, '-f', stack_file, '-w', str(workdir)]
        + options, env=env, capture_output=True, text=True)

    assert result.returncode == 0, result.stderr
    assert sorted(os.listdir(workdir / 'MisclosureFigs')) == [
        'CumulativeAbsoluteMisclosure.tif', 'CumulativeMisclosure.tif',
        'MisclosureValues_fig1.png']


def test_misclosure_values(stack):
    """The misclosure is the signal added to the longest pairs."""
    expected = signal() - signal()[REF[1], REF[0]]
    inside = (slice(None), slice(1, -1), slice(1, -1))

    assert stack.netMscStack.shape == (3, NY, NX)
    np.testing.assert_allclose(
        stack.netMscStack[inside],
        np.broadcast_to(expected, (3, NY, NX))[inside], atol=1e-5)
    np.testing.assert_allclose(
        stack.cumAbsMisclosure[1:-1, 1:-1],
        3 * np.abs(expected)[1:-1, 1:-1], atol=1e-5)


@pytest.mark.parametrize('start, end, expected', [
    ('20140615', None, EPOCHS),
    ('20200113', None, EPOCHS[1:]),
    ('20140615', '20200206', EPOCHS[:4]),
    ('20200113', '20200206', EPOCHS[1:4]),
])
def test_date_limits(stack_file, tmp_path, start, end, expected):
    """Both the start and the end date limit the triplets."""
    data = ARIAtools.stack.Stack(
        stack_file, workdir=str(tmp_path / 'out'), startDate=start,
        endDate=end)
    data.createTriplets()

    epochs = [epoch.strftime('%Y%m%d') for epoch in data.tripletEpochs]
    assert epochs == expected
    assert data.nTriplets == len(expected) - 2


def test_click_on_map(stack):
    """Clicking a map plots the time history of that pixel."""
    stack.plotCumMisclosure(queryXY=[None, None], queryLoLa=[None, None])
    assert not stack.netMscSeriesAx.lines

    stack.__misclosureAnalysis__(types.SimpleNamespace(xdata=5.2, ydata=4.9))

    np.testing.assert_allclose(
        stack.netMscSeriesAx.lines[0].get_ydata(),
        stack.netMscStack[:, 5, 5])
