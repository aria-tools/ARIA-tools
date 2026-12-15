#!/usr/bin/env python3
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Author: David Bekaert & Piyush Agram
# Copyright (c) 2023, by the California Institute of Technology. ALL RIGHTS
# RESERVED. United States Government Sponsorship acknowledged.
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

from setuptools import find_packages, setup

# The version is not set here: setuptools_scm derives it from the git tag
# (see [tool.setuptools_scm] in pyproject.toml).

setup(name='ARIAtools',
      description='Installing ARIA-tools',
      packages=find_packages(where='tools'),
      package_dir={'': 'tools'},
      scripts=['tools/bin/ariaPlot.py', 'tools/bin/ariaDownload.py',
               'tools/bin/ariaExtract.py', 'tools/bin/ariaTSsetup.py',
               'tools/bin/ariaAOIassist.py', 'tools/bin/ariaMisclosure.py',
               'tools/bin/ariaOrderASF.py', 'tools/bin/export_product.py'])
