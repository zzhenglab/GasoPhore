"""Run the examples that readers find in the public skill guides."""
from contextlib import redirect_stdout
from importlib.util import find_spec
from io import StringIO
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]
CHEMISTRY = {"isotope-accounting", "linker-chemistry", "molecular-ensembles", "molecular-partition-evidence"}


class SkillGuideTests(unittest.TestCase):
    def test_worked_examples_and_sources(self):
        guides = sorted((ROOT / "skills").glob("*/SKILL.md"))
        self.assertEqual(len(guides), 17)
        for guide in guides:
            with self.subTest(skill=guide.parent.name):
                text = guide.read_text(encoding="utf8")
                self.assertIn("name: " + guide.parent.name + "\n", text)
                for link in re.findall(r"\]\(([^)]+)\)", text):
                    if link.startswith("https://"):
                        continue
                    target = (guide.parent / link).resolve()
                    self.assertTrue(target.is_relative_to(ROOT) and target.is_file(), link)
                blocks = re.findall(r"```python\n(.*?)\n```", text, flags=re.S)
                self.assertGreaterEqual(len(blocks), 1)
                if guide.parent.name in CHEMISTRY and find_spec("rdkit") is None:
                    self.skipTest("Install the chemistry extra to execute this molecular example.")
                for block in blocks:
                    printed = StringIO()
                    with redirect_stdout(printed):
                        exec(compile(block, str(guide), "exec"), {})
                    self.assertTrue(printed.getvalue().strip())


if __name__ == "__main__":
    unittest.main()
