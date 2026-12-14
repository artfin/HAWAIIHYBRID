#!/usr/bin/env python3
"""Exercise the SLURM shell loop with a launcher that consumes standard input."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

script_path = os.environ.get('NMZ_CAMPAIGN_SCRIPT')
SCRIPT = Path(script_path).resolve() if script_path else None


@unittest.skipUnless(SCRIPT, 'Set NMZ_CAMPAIGN_SCRIPT to test an external SLURM runner')
class CampaignRunnerTests(unittest.TestCase):
    def run_campaign(self, fail_config=''):
        with tempfile.TemporaryDirectory(prefix='nmz-campaign-') as tmp:
            root = Path(tmp)
            (root / 'cluster/nmz').mkdir(parents=True)
            (root / 'logs').mkdir()
            (root / 'bin').mkdir()
            (root / 'cluster/nmz/cluster_env.sh').write_text('')
            (root / 'cluster/nmz/Makefile.config').write_text('')
            (root / 'manifest').write_text('one 11 one.conf one-processing.conf\ntwo 22 two.conf two-processing.conf\n')
            scripts = {
                'make': '#!/bin/bash\nexit 0\n',
                'sha256sum': '#!/bin/bash\nprintf "stub hash\\n"\n',
                'mpirun': '''#!/bin/bash
consumed=$(cat)
printf '%s|%s|%s\\n' "$4" "$HAWAII_SEED" "$consumed" >> "$TRACE_FILE"
[[ "$4" != "${FAIL_CONFIG:-}" ]] || exit 7
''',
            }
            for name, text in scripts.items():
                p = root / 'bin' / name
                p.write_text(text)
                p.chmod(0o755)
            env = dict(os.environ, PATH=str(root / 'bin') + ':' + os.environ['PATH'],
                       SLURM_SUBMIT_DIR=str(root), SLURM_JOB_ID='test', SLURM_NTASKS='128',
                       TRACE_FILE=str(root / 'trace'), FAIL_CONFIG=fail_config)
            result = subprocess.run(['bash', str(SCRIPT), 'manifest'], env=env, text=True, capture_output=True)
            trace = (root / 'trace').read_text().splitlines()
            return result, trace

    def test_stdin_consuming_launcher_preserves_all_manifest_rows(self):
        result, trace = self.run_campaign()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(trace, ['one.conf|11|', 'one-processing.conf|11|', 'two.conf|22|', 'two-processing.conf|22|'])
        self.assertEqual(result.stdout.count('COMPLETE '), 2)
        self.assertIn('CAMPAIGN_FINISHED completed=2 expected=2', result.stdout)

    def test_processing_failure_stops_the_campaign(self):
        result, trace = self.run_campaign('one-processing.conf')
        self.assertEqual(result.returncode, 7)
        self.assertEqual(trace, ['one.conf|11|', 'one-processing.conf|11|'])
        self.assertNotIn('CAMPAIGN_FINISHED', result.stdout)

if __name__ == '__main__':
    unittest.main()
