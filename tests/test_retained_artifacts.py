import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / 'scripts/list_retained_artifacts.sh'


class RetainedArtifactTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        self.calls = root / 'calls'
        gh = root / 'gh'
        gh.write_text('''#!/usr/bin/env bash
set -eu
printf '%s\\n' "$*" >> "$CALLS"
if [[ "$1" == api && "$2" == repos/example/project/actions/runs/123 && "$3" == --jq && "$4" == .conclusion ]]; then
    printf '%s\\n' "$CONCLUSION"
elif [[ "$1" == api && "$2" == --paginate && "$3" == repos/example/project/actions/runs/123/artifacts && "$4" == --jq && "$5" == '.artifacts[] | select(.expired == false) | .name' ]]; then
    printf '%s\\n' retained-evidence
else
    exit 3
fi
''')
        gh.chmod(0o700)
        self.env = dict(os.environ, PATH=str(root) + os.pathsep + os.environ['PATH'],
                        GITHUB_REPOSITORY='example/project', CALLS=str(self.calls),
                        CONCLUSION='success')

    def invoke(self, run_id):
        return subprocess.run(['bash', str(SCRIPT), run_id], env=self.env,
                              capture_output=True, text=True, check=False)

    def test_success_lists_only_retained_artifacts(self):
        result = self.invoke('123')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, 'retained-evidence\n')
        self.assertEqual(len(self.calls.read_text().splitlines()), 2)

    def test_failed_source_is_rejected_before_listing(self):
        self.env['CONCLUSION'] = 'failure'
        result = self.invoke('123')
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, '')
        self.assertEqual(len(self.calls.read_text().splitlines()), 1)

    def test_invalid_ids_never_call_api(self):
        for run_id in ('', '0', '-1', '12/3', 'abc'):
            self.assertEqual(self.invoke(run_id).returncode, 2)
        self.assertFalse(self.calls.exists())
