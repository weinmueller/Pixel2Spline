"""Tests of the Python module pixel2spline (plan 013). Run by CTest with P2S_PYTHON on."""
import os
import unittest
import xml.etree.ElementTree as ET

import pixel2spline

DATA = os.environ.get("P2S_DATA_DIR", os.path.join(os.path.dirname(__file__), "..", "..", "data"))


def image(name):
    with open(os.path.join(DATA, name + ".png"), "rb") as f:
        return f.read()


class ModuleTests(unittest.TestCase):
    def test_classify(self):
        expected = {"open_curve": "open_curve", "drawn_open": "open_curve", "drawn_closed": "closed_curve",
                    "quad_filled": "region", "annulus": "region"}
        for name, shape in expected.items():
            with self.subTest(name=name):
                info = pixel2spline.classify(image(name))
                self.assertEqual(info["shape"], shape)
                self.assertGreater(info["black"], 0)
        info = pixel2spline.classify(image("quad_filled"))
        self.assertEqual((info["width"], info["height"]), (400, 300))

    def test_fit_curve(self):
        result = pixel2spline.fit_curve(image("open_curve"))
        self.assertFalse(result["closed"])
        self.assertTrue(result["converged"])
        self.assertLessEqual(result["max_error"], 1.0)
        root = ET.fromstring(result["xml"])
        geometries = root.findall("Geometry")
        self.assertEqual(len(geometries), 1)
        self.assertEqual(geometries[0].get("type"), "BSpline")
        self.assertEqual(result["control_points"], len(geometries[0].find("coefs").text.split()) // 2)

    def test_fit_curve_options(self):
        loose = pixel2spline.fit_curve(image("open_curve"), tol=3.0)
        tight = pixel2spline.fit_curve(image("open_curve"), tol=0.5)
        self.assertLess(loose["control_points"], tight["control_points"])
        normalized = pixel2spline.fit_curve(image("open_curve"), normalize=True)
        coefs = [float(v) for v in ET.fromstring(normalized["xml"]).find("Geometry/coefs").text.split()]
        self.assertLessEqual(max(abs(v) for v in coefs), 1.5)

    def test_build_patch(self):
        result = pixel2spline.build_patch(image("quad_filled"))
        self.assertEqual(result["patches"], 1)
        self.assertEqual(result["region"], "filled")
        self.assertGreater(result["min_det_j"], 0)
        root = ET.fromstring(result["xml"])
        self.assertIsNotNone(root.find("MultiPatch/patches"))
        self.assertEqual(len(root.findall("Geometry")), result["patches"])
        ring = pixel2spline.build_patch(image("annulus"))
        self.assertEqual(ring["holes"], 1)
        outline = pixel2spline.build_patch(image("drawn_closed"))
        self.assertEqual(outline["region"], "outline")

    def test_bad_input_raises_value_error(self):
        with self.assertRaises(ValueError):
            pixel2spline.classify(b"not an image")
        with self.assertRaises(ValueError):
            pixel2spline.fit_curve(image("quad_filled"))  # branching skeleton, no single curve
        with self.assertRaises(ValueError):
            pixel2spline.build_patch(image("quad_filled"), pairing="nonsense")

    def test_keyword_only_options(self):
        with self.assertRaises(TypeError):
            pixel2spline.fit_curve(image("open_curve"), 128)


if __name__ == "__main__":
    unittest.main()
