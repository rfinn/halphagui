"""Run with python -m unittest discover -s testing."""
import unittest
from unittest.mock import Mock, patch

# Importing the GUI normally asks the Gaia server for status messages.
with patch('http.client.HTTPSConnection.connect', side_effect=OSError):
    from halphamain import hacontroller, haview


class GalaxyView(haview, hacontroller):
    auto = virgo = False
    nsa2 = {'NSAID': ['A', 'B']}

    def get_galaxy_cutout(self):
        name = self.nsa2['NSAID'][self.igal]
        self.cutout_name_r = name + '-R.fits'
        self.mask_image_name = name + '-R-mask.fits'


class MaskPanelTest(unittest.TestCase):
    def setUp(self):
        gui = self.gui = GalaxyView()
        gui.ui = Mock()
        gui.rcutout_label = Mock()
        gui.rcutout, gui.hacutout, gui.maskcutout = Mock(), Mock(), Mock()
        gui.display_cutouts = Mock()
        gui.igal = 0
        gui.get_galaxy_cutout()
        gui.mask_image_exists = True
        gui.ui.wgalid.currentIndex.return_value = 1

    @patch('halphamain.os.path.exists', return_value=True)
    def test_switch_waits_for_current_mask_even_if_file_exists(self, exists):
        gui = self.gui
        gui.select_galaxy(1)
        gui.maskcutout.fitsimage.clear.assert_called_once_with()
        gui.maskcutout.canvas.delete_all_objects.assert_called_once_with()
        self.assertFalse(gui.mask_image_exists)

        gui.display_mask('A-R-mask.fits')  # The previous editor is still open.
        gui.maskcutout.load_file.assert_not_called()
        gui.display_mask('B-R-mask.fits')
        gui.maskcutout.load_file.assert_called_once_with('B-R-mask.fits')
        self.assertTrue(gui.mask_image_exists)

    def test_reselecting_current_galaxy_keeps_mask(self):
        self.gui.ui.wgalid.currentIndex.return_value = 0
        self.gui.select_galaxy(0)
        self.gui.maskcutout.fitsimage.clear.assert_not_called()
        self.assertTrue(self.gui.mask_image_exists)

    def test_arrow_keys_clear_mask_even_when_index_has_already_changed(self):
        gui = self.gui
        gui.ra = [10, 20]
        for key, index in [('down', 1), ('up', 0)]:
            with self.subTest(key=key):
                gui.mask_image_exists = True
                gui.maskcutout.reset_mock()
                gui.ui.wgalid.currentIndex.return_value = index
                gui.key_press_func(key)
                gui.maskcutout.fitsimage.clear.assert_called_once_with()
                self.assertFalse(gui.mask_image_exists)
