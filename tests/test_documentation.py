"""Check that both reading editions cover the same studies and point to real artifacts."""
from collections import Counter
from pathlib import Path
import re
import unittest


ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT/'docs'
EN = DOCS/'en'
KO = DOCS/'ko'
LINK = re.compile(r'\]\(([^)]+)\)')


def pages(folder):
    return {p.relative_to(folder) for p in folder.rglob('*.md') if p.name!='README.md'}


def read(path):
    return path.read_text(encoding='utf8')


def table_values(text):
    # Cell labels can spell out board counts or translate Korean units of ten thousand.
    return [Counter(re.findall(r'\d+\.\d+',line)) for line in text.splitlines() if line.startswith('|')]


class Documentation(unittest.TestCase):
    def test_paired_indexes_and_original_protocols(self):
        self.assertEqual(pages(EN),pages(KO))
        self.assertEqual({p.name for p in pages(EN) if p.parent==Path('validation')},
                         {p.name for p in (ROOT/'validation').glob('*.md')})
        for rel in pages(EN):
            for folder,other in ((EN,KO),(KO,EN)):
                path = folder/rel
                self.assertIn(']('+path.name+')',read(path.parent/'README.md'))
                links = {(path.parent/name.split('#')[0]).resolve()
                         for name in LINK.findall(read(path)) if not name.startswith('http')}
                self.assertIn(other/rel,links)
                if rel.parent==Path('validation'):
                    self.assertIn(ROOT/rel,links)
                else:
                    self.assertIn(f']({folder.name}/{rel})',read(DOCS/rel))

    def test_equivalent_results_and_commands(self):
        for rel in pages(EN):
            with self.subTest(document=rel):
                english,korean = read(EN/rel),read(KO/rel)
                self.assertNotRegex(english,r'[가-힣]')
                self.assertRegex(korean,r'[가-힣]')
                self.assertEqual(table_values(english),table_values(korean))
                blocks = r'```sh\n(.*?)```'
                self.assertEqual(re.findall(blocks,english,re.S),re.findall(blocks,korean,re.S))

    def test_local_destinations(self):
        files = [*ROOT.glob('*.md'),*DOCS.rglob('*.md'),*(ROOT/'validation').glob('*.md')]
        for path in files:
            for dst in LINK.findall(read(path)):
                if dst.startswith(('http://','https://','mailto:')):
                    continue
                name,_,anchor = dst.partition('#')
                dest = path.parent/name if name else path
                self.assertTrue(dest.exists(),f'{path} -> {dst}')
                if anchor:
                    heads = re.findall(r'^#+ (.+)$',read(dest),re.M)
                    self.assertIn(anchor,[h.lower().replace(' ','-') for h in heads])
