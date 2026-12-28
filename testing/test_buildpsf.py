"""Exercise the two-pass PSF catalogs with the project's Source Extractor files."""

import os
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
from astropy.io import fits

import buildpsf


@unittest.skipUnless(shutil.which('sex'), 'requires Source Extractor')
class CatalogTest(unittest.TestCase):
    def test_interleaved_images(self):
        config = Path(buildpsf.__file__).resolve().parent / 'astromatic'
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(folder.name)

        y, x = np.indices((384, 384))
        data = np.random.default_rng(42).normal(100, 1, x.shape)
        for name, center in [('first.coadd.fits', 100), ('second.coadd.fits', 280)]:
            data += 1250 * np.exp(-((x - center)**2 + (y - center)**2) / 8)
            fits.writeto(name, data.astype('f4'))

        first = buildpsf.psf_parent_image('first.coadd.fits', sepath=str(config))
        second = buildpsf.psf_parent_image('second.coadd.fits', sepath=str(config),
                                           saturate=37000)
        first.runse()
        second.runse()
        # Another worker can finish both passes before the first reads its table.
        first.read_se_table()
        second.read_se_table()
        self.assertEqual(len(first.secat), 1)
        self.assertEqual(len(second.secat), 2)
        for shared in ('test_cat.fits', 'check.fits', 'background.fits', 'segmentation.fits'):
            self.assertFalse(Path(shared).exists(), shared)
