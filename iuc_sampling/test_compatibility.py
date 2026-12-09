"""Offline regression checks for the older Python API used on HPC."""
import datetime
import importlib.util
import types
import unittest
from pathlib import Path
from unittest.mock import patch

spec = importlib.util.spec_from_file_location(
    'pw_iuc_sampling', Path(__file__).with_name('pw_iuc_sampling.py'))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


class CompatibilityTests(unittest.TestCase):
    def test_collection_dates_with_pre37_date_api(self):
        real_date = datetime.date

        class LegacyDate:
            # Python 3.6 exposes the date constructor but no fromisoformat.
            def __new__(cls, *args):
                return real_date(*args)

        with patch.object(audit, 'dt', types.SimpleNamespace(date=LegacyDate)):
            for value, expected in [('2017', '2017'), ('2017-10', '2017'),
                                    ('2020-02-29', '2020'), ('2020-02-30', ''),
                                    ('2019-02-29', ''), ('2020-13', ''),
                                    ('2017-2019', ''), (None, '')]:
                with self.subTest(value=value):
                    self.assertEqual(audit.sampling_year(value), expected)


if __name__ == '__main__':
    unittest.main()
