"""Check coverage, boundary signs and corruption detection without writing files."""
import csv
from pathlib import Path
import unittest
from check_shear_height import check, positive, one, x, y


class HeightTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[2]/'Geometry'/'octa_shear_height.csv'
        with path.open(encoding='ascii',newline='') as src:
            cls.rows = list(csv.reader(src))[1:]

    def test_reference(self):
        self.assertEqual(check(self.rows),{'leaves':442,'signs':1252})

    def test_missing_class(self):
        with self.assertRaises(AssertionError):
            check(self.rows[1:])

    def test_missing_chart(self):
        with self.assertRaises(AssertionError):
            check([r for r in self.rows if r[1]!='B'])

    def test_duplicate(self):
        with self.assertRaises(AssertionError):
            check(self.rows+self.rows[:1])

    def test_hole(self):
        with self.assertRaises(AssertionError):
            check(self.rows[:-1])

    def test_wrong_side(self):
        with self.assertRaises(AssertionError):
            check([self.rows[0][:3]+['11','0']]+self.rows[1:])

    def test_wrong_exclusion(self):
        with self.assertRaises(AssertionError):
            check([self.rows[0][:3]+['out','0']]+self.rows[1:])

    def test_removed_boundary_argument(self):
        with self.assertRaises(AssertionError):
            check([r[:4]+['0'] for r in self.rows])

    def test_open_and_closed_edges(self):
        self.assertTrue(positive(x*(one-x)*(one-y),'','S'))
        self.assertFalse(positive(y,'','S'))
        self.assertFalse(positive(0*x,'','S'))
        self.assertFalse(positive(one-y,'','A'))
        self.assertTrue(positive(one-y,'','B'))
        self.assertFalse(positive(one-2*x,'0','S'))
        self.assertTrue(positive(one-2*x,'00','S'))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    unittest.main()
