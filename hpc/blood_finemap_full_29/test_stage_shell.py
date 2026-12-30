import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from prepare import MANIFEST, write_tsv


@unittest.skipUnless(shutil.which("flock"), "Linux flock required")
class StageShellTests(unittest.TestCase):
    def test_finemap_runs_before_susie_and_complete_requires_both(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            loc = root / "loci/l0"
            (loc / "finemap").mkdir(parents=True)
            (loc / "susie").mkdir()
            for name in ["summary.tsv", "ld.ld", "ld_prepared.success", "finemap/master"]:
                (loc / name).write_text("ready\n")
            manifest = root / "plan.tsv"
            write_tsv(manifest, [dict(zip(MANIFEST, [0, "trait", "l0", 1, 1, 2000000,
                                                     "rs1", 1000000, 1e-10, 10, 1500]))], MANIFEST)
            fake = root / "fake_finemap"
            fake.write_text('#!/bin/sh\nprintf "rsid prob\\nrs1 1\\n" > "$FAKE_LOC/finemap/output.snp"\n')
            fake.chmod(0o755)
            runner = root / "run.sh"
            code = Path(__file__).with_name("run_locus.sh").read_text()
            code = "\n".join(f'FINEMAP="{fake}"' if line.startswith("FINEMAP=") else line
                             for line in code.splitlines()) + "\n"
            runner.write_text(code)
            env = dict(os.environ, FAKE_LOC=str(loc))
            cmd = ["bash", str(runner), str(manifest), str(root), str(root), "finemap", "0"]
            subprocess.check_call(cmd, env=env)
            self.assertTrue((loc / "finemap/success").exists())
            self.assertFalse((root / "status/l0.complete").exists())
            self.assertFalse((root / "status/l0.failed").exists())
            (loc / "susie/success").write_text("done\n")
            (loc / "susie/pip.tsv").write_text("rsid\tpip\nrs1\t1\n")
            subprocess.check_call(cmd, env=env)
            self.assertTrue((root / "status/l0.complete").exists())


if __name__ == "__main__":
    unittest.main()
