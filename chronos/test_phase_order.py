import unittest

from phase_order import Event, Status, affine_proper_clock, order


def observed(k, a, b, model="test-family", clock="observer-A"):
    return Event(model, clock, k, Status.BOUNDED, (a, b), "analytic test fixture")


class PhaseOrderTest(unittest.TestCase):
    def test_brackets_satisfy_order_and_signed_margin(self):
        a = observed("ctc_onset", 1., 2.)
        result = order(a, observed("physical_break", 3., 4.))
        self.assertEqual(result.classification, "ctc_first")
        self.assertEqual(result.margin, (1., 3.))
        result = order(a, observed("physical_break", 0., .5))
        self.assertEqual(result.classification, "other_first")
        self.assertEqual(result.margin, (-2., -.5))
        self.assertEqual(order(a, observed("physical_break", 1.5, 4.)).classification, "overlap_unresolved")

    def test_exact_coincidence_is_not_rounded(self):
        a = observed("ctc_onset", 1., 1.)
        self.assertEqual(order(a, observed("physical_break", 1., 1.)).classification, "coincident_exact")
        self.assertEqual(order(a, observed("physical_break", 1. + 1e-14, 1.05)).classification, "ctc_first")

    def test_censoring_and_counterfactual_guard(self):
        c = observed("ctc_onset", 1., 1.)
        b = observed("physical_break", 2., 2.)
        q = observed("validity_limit", 1.9, 2.05)
        self.assertIsNone(order(c, b, q).margin)
        self.assertEqual(order(c, b, q).classification, "validity_cutoff_or_overlap")
        self.assertEqual(order(c, observed("physical_break", 2., 2., model="other")).classification,
                         "different_model_or_clock")
        self.assertEqual(order(c, observed("physical_break", 2., 2., clock="other")).classification,
                         "different_model_or_clock")

    def test_known_exclusion_not_synonymous_with_not_seen(self):
        b = Event("toy", "A", "physical_break", Status.UNKNOWN)
        c = Event("toy", "A", "ctc_onset", Status.NOT_SEEN)
        d = Event("toy", "A", "ctc_onset", Status.EXCLUDED_IN_DOMAIN, evidence="temporal function")
        self.assertIsNone(order(c, b).margin)
        self.assertNotEqual(order(c, b).classification, order(d, b).classification)

    def test_independent_lapse_conversion_and_origin_shift(self):
        # The identical observer sees coordinate x or y=3*x+8.
        x1, x2 = 2., 4.
        y1, y2 = 3*x1+8, 3*x2+8
        proper_x = affine_proper_clock(.5, x2) - affine_proper_clock(.5, x1)
        proper_y = affine_proper_clock(.5/3, y2, -4/3) - affine_proper_clock(.5/3, y1, -4/3)
        self.assertNotEqual(x2-x1, y2-y1)
        self.assertAlmostEqual(proper_x, proper_y)

    def test_invalid_metadata_rejected(self):
        with self.assertRaises(ValueError):
            observed("ctc_onset", 2., 1.)
        with self.assertRaises(ValueError):
            Event("toy", "A", "ctc_onset", Status.NOT_SEEN, (1., 1.))
        with self.assertRaises(ValueError):
            Event("toy", "A", "ctc_onset", Status.EXCLUDED_IN_DOMAIN)


if __name__ == "__main__":
    unittest.main()
