"""Checks for the study panel, without requiring a BLAST+ installation."""
import unittest
from unittest.mock import patch

from src.live_demo import choices, compare, parameters


class LiveDemoTests(unittest.TestCase):
    def setUp(self):
        ids = ['AP008299.1', 'HM068570.1', 'KF914214.1']
        catalog = {s['id']: s for s in choices()}
        self.samples = [catalog[key] for key in ids]
        self.settings = dict(a=self.samples[0]['id'], b=next(s['id'] for s in self.samples if s['group']=='chimpanzee'), gap=-2,
                             match=2, mismatch=-1, word=11, evalue=10, window='full')

    def test_trio_initial_sequences(self):
        self.assertEqual([item['id'] for item in self.samples],
                         ['AP008299.1', 'HM068570.1', 'KF914214.1'])
        self.assertEqual([item['length'] for item in self.samples], [1542,1542,1537])

    @patch('src.live_demo.blast_pair', return_value=[])
    def test_change_window_and_allow_custom_scores(self, blast):
        settings = dict(self.settings,window='651',match=2.5,gap=-1.5,mismatch=-3)
        results = compare(settings)
        self.assertEqual(results['global']['query_length'], 651)
        self.assertEqual(results['settings'],settings)
        self.assertEqual(len(blast.call_args.args[0]),651)

    def test_reject_bad_parameters(self):
        for change in [dict(word=3),dict(word=11.5),dict(word=101),dict(gap=0),
                       dict(match=0),dict(mismatch=1),dict(evalue=float('nan')),
                       dict(a=self.settings['b']),dict(a='unknown'),dict(window='0')]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                parameters({**self.settings,**change})

    @patch('src.live_demo.blast_pair', return_value=[])
    def test_pair_and_blast_options(self, run):
        baseline = compare(self.settings)
        changed = compare(dict(self.settings,gap=-4,word=13,evalue=1e-4))
        self.assertEqual(run.call_args.args[2:],(13,1e-4))
        self.assertEqual(baseline['global']['gap_columns'],12)
        self.assertEqual(changed['global']['gap_columns'],0)
        self.assertEqual(changed['local']['mismatches'],131)
        self.assertEqual(changed['hits'],[])
        self.assertNotIn('blastError',changed)

    @patch('src.live_demo.blast_pair', return_value=[])
    def test_views_share_active_region_and_scores(self, blast):
        settings = dict(self.settings, a=self.samples[2]['id'], b=self.samples[0]['id'],
                        window='651', gap=-2.5, match=2.5, mismatch=-3)
        result = compare(settings)
        query, subject = blast.call_args.args[:2]
        self.assertEqual([row['id'] for row in result['inputs']], [settings['a'], settings['b']])
        for sequence, row in zip((query, subject), result['inputs']):
            self.assertEqual(row['length'], 651)
            self.assertEqual(row['counts'], {n:sequence.count(n) for n in 'ATGC'})
        for mode in ('global','local'):
            row = result[mode]
            for role, seq in [('Query', query), ('Subject', subject)]:
                start = row[role.lower()+'_start']
                end = row[role.lower()+'_end']
                self.assertEqual(row[role].replace('-', ''), seq[start-1:end])
            self.assertEqual(row['summary']['total_differences'],row['mismatches']+row['gap_columns'])
            trials = [e for e in result['experiments'] if e['alignment_method']==mode]
            self.assertEqual([e['gap'] for e in trials], [-1,-2,-2.5,-4])
            self.assertEqual(trials[2]['identity_percent'], row['identity_percent'])
            for trial in trials:
                self.assertAlmostEqual(trial['alignment_score'],trial['matches']*2.5
                                       - trial['mismatches']*3 + trial['gap_columns']*trial['gap'])

    @patch('src.live_demo.blast_pair', return_value=[])
    def test_all_three_species_pairs(self, _):
        from itertools import combinations
        for a, b in combinations(self.samples, 2):
            result = compare(dict(self.settings,a=a['id'],b=b['id']))
            self.assertEqual([row['group'] for row in result['inputs']], [a['group'],b['group']])
            self.assertEqual(len(result['experiments']),6)
            self.assertGreater(result['global']['mismatches'],0)

    @patch('src.live_demo.blast_pair', return_value=[])
    def test_experiment_controls_and_no_hits(self, blast):
        from src.live_demo import experiment_sweeps
        settings = dict(self.settings, word=13, evalue=0.03, window='651', gap=-2.5)
        trials = experiment_sweeps(settings)
        self.assertEqual([r['word'] for r in trials['word']], [4,7,11,13,17,28])
        self.assertEqual([r['evalue'] for r in trials['evalue']], [10,1,0.1,0.03,0.001,1e-10])
        self.assertEqual({(r['window'],r['evalue']) for r in trials['word']}, {('651',0.03)})
        self.assertEqual({(r['window'],r['word']) for r in trials['evalue']}, {('651',13)})
        self.assertEqual(blast.call_count, 13)
        self.assertEqual(len({call.args for call in blast.call_args_list}),13)
        for rows in trials.values():
            for row in rows:
                self.assertEqual(row['hsps'],0)
                self.assertIsNone(row['shortest'])
                self.assertIsNone(row['top_identity'])
                self.assertEqual(row['error'],'')

    @patch('src.live_demo.blast_pair', side_effect=ValueError('Unavailable'))
    def test_window_sweep_keeps_alignments_on_blast_failure(self, blast):
        from src.live_demo import experiment_sweeps
        settings = dict(self.settings, b='KF914214.1', match=2.5, mismatch=-2, gap=-3)
        rows = experiment_sweeps(settings)['window']
        self.assertEqual([(r['query_length'], r['subject_length']) for r in rows],
                         [(651,651),(1500,1500),(1542,1537)])
        for row in rows:
            self.assertIsNone(row['hsps'])
            self.assertEqual(row['error'],'Unavailable')
            single = compare(dict(settings,window=row['window']))
            for mode in ('global','local'):
                for key, value in row[mode].items():
                    self.assertEqual(single[mode][key],value)
