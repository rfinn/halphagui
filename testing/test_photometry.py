"""Regression tests for NaNs in elliptical aperture photometry."""

import unittest
from io import BytesIO

import numpy as np
from astropy.io import fits

from photwrapper import ellipse


def fits_image(data):
    if data is None:
        return None
    stream = BytesIO()
    header = fits.Header({'CUNIT1': 'deg', 'CUNIT2': 'deg', 'GAIN': 1.0})
    fits.writeto(stream, data, header)
    stream.seek(0)
    return stream


class TestAperturePhotometry(unittest.TestCase):
    def measure(self, image, image2=None, mask=None):
        phot = ellipse(fits_image(image), fits_image(image2), mask=fits_image(mask))
        phot.xcenter = phot.ycenter = 10
        phot.theta = 0.3
        phot.eps = 0.2
        phot.sky_noise = 1.0
        phot.measure_phot()
        self.assertGreater(len(phot.flux1), 0)
        return phot

    def test_nan_without_mask(self):
        image = np.ones((21, 21))
        image[10, 10] = np.nan
        phot = self.measure(image)
        reference = self.measure(np.nan_to_num(image))
        np.testing.assert_allclose(phot.flux1, reference.flux1)
        self.assertTrue(np.all(np.isfinite(phot.flux1_err)))

    def test_nan_only_in_second_image_without_mask(self):
        image = np.ones((21, 21))
        image2 = 2 * image
        image2[10, 10] = np.nan
        phot = self.measure(image, image2)
        reference = self.measure(np.nan_to_num(image2))
        np.testing.assert_allclose(phot.flux1, reference.flux1 / 2)
        np.testing.assert_allclose(phot.flux2, reference.flux1)

    def test_paired_images_share_exclusions_and_preserve_input_mask(self):
        image = np.ones((21, 21))
        image2 = 2 * image
        image[10, 9] = np.nan
        image2[10, 11] = np.nan
        mask = np.zeros_like(image, dtype=np.uint8)
        mask[10, 10] = 1

        phot = self.measure(image, image2, mask)
        expected_mask = mask.copy()
        expected_mask[10, 9:12] = 1
        reference = self.measure(np.ones_like(image), mask=expected_mask)
        np.testing.assert_allclose(phot.flux1, reference.flux1)
        np.testing.assert_allclose(phot.flux2, 2 * reference.flux1)
        np.testing.assert_array_equal(phot.boolmask, mask)
