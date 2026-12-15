"""Tests for the ARIA-tools package version (issue #534).

setup.py used to take the version from ``git describe`` and fell back to
"v0" without git history, so builds from a source archive, such as the
conda-forge package, reported version 0. The version now comes from
setuptools_scm. These tests build wheels from copies of the source tree
that have no git history and check the version in the wheel.

The wheels are built without build isolation (no download), so the test
environment needs pip, setuptools>=64 and setuptools_scm>=8.

Usage:
  pytest tests/test_version.py -v
"""

import io
import os
import pathlib
import shutil
import subprocess
import sys
import tarfile
import zipfile

import pytest

pytest.importorskip('setuptools_scm')

REPO = pathlib.Path(__file__).resolve().parents[1]


def wheel_version(src, tmp_path, pretend=None):
    """Build a wheel from src and return the version in its metadata."""
    env = {key: value for key, value in os.environ.items()
           if not key.startswith('SETUPTOOLS_SCM_PRETEND_VERSION')}
    if pretend is not None:
        env['SETUPTOOLS_SCM_PRETEND_VERSION'] = pretend
    out = tmp_path / 'wheel'
    build = subprocess.run(
        [sys.executable, '-m', 'pip', 'wheel', '--no-deps',
         '--no-build-isolation', '--wheel-dir', str(out), str(src)],
        env=env, capture_output=True, text=True)
    assert build.returncode == 0, build.stdout + build.stderr
    wheel = next(out.glob('*.whl'))
    with zipfile.ZipFile(wheel) as zf:
        metadata = next(name for name in zf.namelist()
                        if name.endswith('.dist-info/METADATA'))
        for line in zf.read(metadata).decode().splitlines():
            if line.startswith('Version:'):
                return line.split(':', 1)[1].strip()


def git(*args):
    return subprocess.run(['git', '-C', str(REPO), *args], check=True,
                          capture_output=True).stdout


def test_version_from_pretend_variable(tmp_path):
    """
    Source tree without git history, with SETUPTOOLS_SCM_PRETEND_VERSION
    set as in the conda-forge recipe: the package gets that version, not 0.
    """
    src = tmp_path / 'src'
    src.mkdir()
    for name in ('setup.py', 'pyproject.toml'):
        shutil.copy(REPO / name, src / name)
    shutil.copytree(REPO / 'tools', src / 'tools',
                    ignore=shutil.ignore_patterns('__pycache__', '*.egg-info'))
    assert wheel_version(src, tmp_path, pretend='9.8.7') == '9.8.7'


def test_version_from_source_archive(tmp_path):
    """
    Source archive of the current commit, made the way GitHub makes them:
    the version comes from .git_archival.txt and matches git describe.
    """
    try:
        describe = git('describe', '--tags', '--long',
                       '--match', '*[0-9]*').decode().strip()
    except (OSError, subprocess.CalledProcessError):
        pytest.skip('needs a git checkout with its tags')
    tag, distance, node = describe.rsplit('-', 2)

    src = tmp_path / 'src'
    with tarfile.open(fileobj=io.BytesIO(git('archive', 'HEAD'))) as tf:
        options = {'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}
        tf.extractall(src, **options)
    archival = (src / '.git_archival.txt').read_text()
    assert '$Format:%H$' not in archival, \
        '.git_archival.txt was not filled in: check .gitattributes'
    if '%(describe' in archival:
        pytest.skip('git is too old to fill in describe-name')

    version = wheel_version(src, tmp_path)
    public, _, local = version.partition('+')
    if distance == '0':
        assert public == tag.lstrip('v')
    else:
        assert public.endswith(f'.dev{distance}')
        assert node in local
