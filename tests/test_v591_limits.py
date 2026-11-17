"""5.9.1: the campaign raises its limit on open files (bench/v4/campaign.py raise_open_file_limit),
so every step it starts inherits a limit well above the usual 1,024, and says so when the hard limit
keeps it low."""
import os
import subprocess
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
V4 = os.path.join(ROOT, "bench", "v4")

PROBE = r"""
import resource, sys
sys.path.insert(0, sys.argv[1])
import campaign
soft, hard = int(sys.argv[2]), int(sys.argv[3])
cur_hard = resource.getrlimit(resource.RLIMIT_NOFILE)[1]
resource.setrlimit(resource.RLIMIT_NOFILE, (soft, hard if hard > 0 else cur_hard))
before, now, note = campaign.raise_open_file_limit(int(sys.argv[4]))
# what a child of this process gets
child = int(__import__("subprocess").run(["sh", "-c", "ulimit -n"], capture_output=True, text=True).stdout)
print(before, now, child, resource.getrlimit(resource.RLIMIT_NOFILE)[1], "NOTE" if note else "-")
"""


def probe(soft, hard, want):
    p = subprocess.run([sys.executable, "-I", "-c", PROBE, V4, str(soft), str(hard), str(want)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    b, n, c, h, note = p.stdout.split()
    return int(b), int(n), int(c), int(h), note == "NOTE"


class OpenFiles(unittest.TestCase):
    def test_raised_to_the_wanted_limit(self):
        import resource
        hard = resource.getrlimit(resource.RLIMIT_NOFILE)[1]
        if hard != resource.RLIM_INFINITY and hard < 8192:
            self.skipTest("hard limit %d" % hard)
        b, n, c, h, note = probe(256, 0, 8192)
        self.assertEqual((b, n, c), (256, 8192, 8192))    # raised, and inherited by a child
        self.assertFalse(note)

    def test_capped_by_the_hard_limit_with_a_note(self):
        b, n, c, h, note = probe(256, 1000, 65536)
        self.assertEqual((b, n, c, h), (256, 1000, 1000, 1000))
        self.assertTrue(note)

    def test_never_lowered(self):
        import resource
        hard = resource.getrlimit(resource.RLIMIT_NOFILE)[1]
        if hard != resource.RLIM_INFINITY and hard < 3000:
            self.skipTest("hard limit %d" % hard)
        b, n, c, h, note = probe(3000, 0, 2048)
        self.assertEqual((b, n), (3000, 3000))
        self.assertTrue(note)                             # 3,000 is still below 4,096


if __name__ == "__main__":
    unittest.main()
