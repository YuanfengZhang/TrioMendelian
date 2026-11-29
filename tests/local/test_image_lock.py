"""Keep the accepted runtime image lock aligned with active configuration."""

from pathlib import Path
import json
import re
import unittest

ROOT: Path = Path(__file__).resolve().parents[2]


class ImageLockTests(unittest.TestCase):
    def test_lock_matches_active_images(self) -> None:
        configured: set[str] = set(
            re.findall(r"container = '([^']+)'", (ROOT / 'conf/containers.config').read_text())
        )
        configured.add('triomendelian:local')
        self.assertIn('triomendelian:local', (ROOT / 'conf/containers.config').read_text())
        locked: set[str] = set()
        decoder = json.JSONDecoder()
        for line in (ROOT / 'docs/images.lock.txt').read_text().splitlines():
            tags, end = decoder.raw_decode(line)
            identity, digests = line[end:].strip().split(' ', 1)
            self.assertRegex(identity, r'^sha256:[0-9a-f]{64}$')
            self.assertIsInstance(json.loads(digests), list)
            matches: set[str] = set(tags) & configured
            self.assertEqual(len(matches), 1, line)
            self.assertFalse(locked & matches)
            locked.update(matches)
        self.assertEqual(locked, configured)

    def test_direct_acceptance_uses_active_tools(self) -> None:
        text: str = (ROOT / 'scripts/test_images.sh').read_text()
        self.assertNotIn('community.wave.seqera.io', text)
        self.assertNotIn('1.1.5-standalone', text)
        self.assertNotIn('fix_pre_header.py', text)
        self.assertNotIn('pre.py ', text)
        self.assertIn('XY_TOOLS_IMAGE', text)
        self.assertIn('docker image inspect', text)
        self.assertNotIn('justinzhang1997/vbt-trioanalysis:20230921', text)
        self.assertIn('ghcr.io/sacgf/jasmine:sha-8d58486', text)


if __name__ == '__main__':
    unittest.main()
