"""Known-signal and corruption tests for the demonstration validator."""
import unittest
from validate_demos import configuration, unpaired, check_electronic, check_pump

GOOD_E = ['O    charge=+0e  1s2 2s2 2p4              outer-shell=6 unpaired=2']


class Configurations(unittest.TestCase):
    def test_known_configurations(self):
        self.assertEqual(configuration(8), [(1, 's', 2), (2, 's', 2), (2, 'p', 4)])
        self.assertEqual(unpaired(configuration(7)), 3)
        self.assertEqual(unpaired(configuration(18)), 0)

    def test_corrupted_line_fails(self):
        lines = GOOD_E * 11
        self.assertEqual(check_electronic(lines), 11)
        with self.assertRaises(ValueError):
            check_electronic(lines[:-1] + ['O    charge=+0e  1s2 2s2 2p4              outer-shell=6 unpaired=4'])


class Pump(unittest.TestCase):
    def table(self):
        rows = ['cycle,Na_inside,Na_outside,K_inside,K_outside,ATP,ADP,phosphate']
        for c in range(21):
            rows.append(f'{c},{300 - 3 * c},{700 + 3 * c},{800 + 2 * c},{200 - 2 * c},{20 - c},{c},{c}')
        rows.append('Stopped: ATP depleted; no further ions transported.')
        rows.append('Fixed illustrative volumes (1e-18 m3 each): E_Na=30.807 mV; E_K=-44.319 mV')
        return rows

    def test_valid_and_corrupted_tables(self):
        self.assertEqual(check_pump(self.table()), 21)
        bad = self.table()
        bad[5] = '4,288,712,808,192,16,4,3'
        with self.assertRaises(ValueError):
            check_pump(bad)


if __name__ == '__main__':
    unittest.main()
