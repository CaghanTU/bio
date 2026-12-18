"""Cross-check the selectable demonstration records against the published source."""
import csv
import gzip
import unittest
from Bio import SeqIO
from src.study import ROOT, choices, inventory
from collections import Counter
from src.live_demo import records


class SourceTests(unittest.TestCase):
    def test_supplementary_material_1(self):
        self.assertEqual(Counter(s['group'] for s in choices()), {'human':11, 'chimpanzee':73, 'gorilla':3})
        self.assertEqual(len({seq for group, seq in records().values()}), 87)
        self.assertEqual(len(inventory()[0]), 209)
        self.assertEqual(sum(row['status']=='matched' for row in inventory()[0]),202)
        trio = ['AP008299.1','HM068570.1','KF914214.1']
        # Check the three default records against Supplementary Material 1.
        self.assertEqual([(s['page'], s['published_id'], s['genome_bp'], s['date']) for s in choices() if s['id'] in trio],
                         [(6, 'AP008299', 16570, '26-JUL-2016'),
                          (1, 'HM068570', 16558, '25-JUL-2016'),
                          (5, 'KF914214', 16409, '01-OCT-2014')])
        self.assertTrue((ROOT/'Jackson2020_SupplementaryMaterial.pdf').read_bytes().startswith(b'%PDF'))
        with (ROOT/'supplement.csv').open(encoding='ascii') as stream:
            entries = list(csv.DictReader(stream))
        self.assertEqual(len(entries),279)
        for s in choices():
            self.assertTrue((ROOT/f"page{s['page']}.png").is_file())
            page = [r for r in entries if int(r['page'])==s['page']]
            self.assertEqual(page[s['page_row']-1]['published_id'], s['published_id'])
            self.assertEqual(s['id'].split('.')[0].replace('_',''), s['published_id'])
            self.assertGreaterEqual(s['row_top'],s['excerpt_top'])
            self.assertLessEqual(s['row_bottom']-s['excerpt_top'],43.21)
            self.assertGreater(s['row_bottom'],s['row_top'])
            self.assertTrue(s['supplement'].endswith('#page='+str(s['page'])))
            self.assertEqual(s['status'], 'matched')
            self.assertEqual(s['length'], s['end']-s['start']+1)

    def test_downloads_and_inputs_match_raw_records(self):
        with (ROOT/'records.csv').open(encoding='utf8', newline='') as f:
            self.assertEqual(list(csv.DictReader(f)),
                             [{k: str(v) for k, v in r.items()} for r in choices()])
        with (ROOT/'COX1.fasta').open(encoding='ascii') as f:
            seqs = {r.id: str(r.seq) for r in SeqIO.parse(f, 'fasta')}
        self.assertEqual(seqs, {k: seq for k, (_, seq) in records().items()})
        with gzip.open(ROOT/'nuccore.gb.gz','rt') as f:
            genomes = SeqIO.to_dict(SeqIO.parse(f, 'genbank'))
        self.assertTrue(set(seqs).issubset(genomes))
        for s in choices():
            self.assertEqual(len(genomes[s['id']]),s['genome_bp'])
            dna = genomes[s['id']].seq[s['start']-1:s['end']]
            self.assertEqual(str(dna),seqs[s['id']])
